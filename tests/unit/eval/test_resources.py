"""Public entry points should be usable without logging in or opening files."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Any
from unittest.mock import Mock

import pytest
import requests

import swanlab
from swanlab.sdk.internal.pkg import console


def test_resources_only_declare_metadata(monkeypatch, tmp_path):
    for operation in ("open", "exists", "stat"):
        monkeypatch.setattr(Path, operation, Mock(side_effect=AssertionError))
    paths = ["hf://datasets/demo", "s3://bucket/train", str(tmp_path / "absent")]
    data = swanlab.Dataset("demo", paths, 1_000_000)
    weight = swanlab.Checkpoint("main", 0, paths)
    assert not data.error and not weight.error
    assert data.size == 1_000_000 and data.paths == weight.paths == paths
    paths.clear()
    assert data.paths and weight.paths
    data.paths.clear()
    assert len(data.paths) == len(weight.paths) == 3
    assert swanlab.Dataset("demo").paths is None
    assert swanlab.Checkpoint("a", 0, []).paths == []
    assert swanlab.Dataset("demo", path=Path("a")).paths == ["a"]
    assert swanlab.Dataset(id="data").id == "data"
    assert swanlab.Dataset(name="demo", id="data").error


@pytest.mark.parametrize(
    "path",
    [
        "",
        " a",
        "a\n",
        ["good", 1],
        ["ok", ""],
        ["x"] * 1001,
        "x" * 4097,
        "https://user:private@host/file",
        "s3://host/key?token=private",
        "a#private",
        "a%3Ftoken=private",
        "oss://bucket/secret_key=private/test",
        "s3://bucket/PRIVATE-KEY=private",
        "hf://datasets/demo/auth_key=private",
        "/model/api.key=private",
        "s3://bucket/aws_secret_access_key=private/test",
        "oss://bucket/AccessKeyId%3Dprivate",
        "oss://bucket/private_key%25253Dprivate",
        "https://user%2F:private@host/file",
        "oss://bucket/access_token=private",
        "weights/model;sig=private",
        ["ok", "model/credential=private"],
    ],
)
def test_invalid_paths_are_rejected_without_leaking_input(path, caplog, eval_warnings):
    dataset = swanlab.Dataset("d", path=path)
    weight = swanlab.Checkpoint("a", 0, path=path)
    assert dataset.error and weight.error
    assert "private" not in dataset.error + weight.error + caplog.text + "".join(eval_warnings)


def test_argument_binding_and_diagnostics(monkeypatch, caplog, eval_warnings):
    sdk: Any = swanlab
    assert sdk.Dataset().error and sdk.Checkpoint(id="x", name="avoid-echo").error
    assert sdk.Checkpoint("m", 1, path="model?token=avoid-echo").error
    assert sdk.Checkpoint("m", True).error
    assert not sdk.link(bad="avoid-echo")
    for _ in range(2):
        with sdk.eval.init(bad="avoid-echo") as failed:
            assert not failed.log_sample() and not failed.log(None)
        assert failed.status == "FAILED" and failed.error and not failed.finish()
        assert "avoid-echo" not in caplog.text + failed.error + "".join(eval_warnings)
    assert "".join(eval_warnings).count("SwanLab init failed") == 1
    monkeypatch.setattr(console, "warning", Mock(side_effect=RuntimeError))
    assert sdk.Dataset("x", "", digest="unknown").error
    assert not sdk.eval.init(mode="local", dataset=swanlab.Dataset("d")).finish()


@pytest.mark.parametrize(
    "options",
    [
        {"metrics": []},
        {"metrics": ["a"] * 2},
        {"metrics": [str(i) for i in range(101)]},
        {"metrics": ["数字" * 22]},
        {"rule": "r"},
        {"rule": "r@a b"},
        {"mode": "train"},
        {"mode": "offline"},
        {"mode": "local"},
        {"mode": "disabled"},
        {"settings": {"eval": {"max_samples": -1}}},
        {"settings": {"eval": {"max_samples": True}}},
        {"name": " "},
        {"dataset": None},
        {"record": "invalid"},
        {"aggregation": "sum"},
        {"step": -1},
        {"step": 0},
    ],
)
def test_invalid_options_return_failed_evaluation(options, monkeypatch):
    send = Mock(side_effect=AssertionError)
    monkeypatch.setattr(requests.Session, "request", send)
    defaults = dict(project="demo", workspace="org", dataset=swanlab.Dataset("d"), metrics=["acc"], rule="r@v1")
    with swanlab.eval.init(**{**defaults, **options}) as ev:
        assert not ev.log_sample({"acc": 0}, sample_id="q")
    assert ev.status == "FAILED" and ev.error

    send.assert_not_called()


def test_settings_eval_limit_survives_repeated_merges(monkeypatch):
    assert swanlab.Settings().eval.max_samples == 1000
    monkeypatch.setenv("SWANLAB_EVAL_MAX_SAMPLES", "7")
    settings = swanlab.Settings()
    assert settings.eval.max_samples == 7
    settings.merge_settings({"eval": {"max_samples": 0}})
    assert settings.eval.max_samples == 0
    settings.merge_settings({"eval": {"max_samples": None}})
    settings.merge_settings({"project": {"name": "test"}})
    assert settings.eval.max_samples is None


def test_link_requires_a_live_online_run_with_server_identity(monkeypatch):
    send = Mock(side_effect=AssertionError)
    monkeypatch.setattr(requests.Session, "request", send)
    ctx = SimpleNamespace(username="org", project="project", project_id="pid", experiment_id="eid")
    run = SimpleNamespace(mode="online", id="display", _core=SimpleNamespace(_run_ctx=ctx), config={"lr": 0.1})
    assert swanlab.eval.run_info(run).run_id == "eid"
    weight = swanlab.Checkpoint("model", 1)
    assert not swanlab.link(run)
    assert not swanlab.link(run, inputs=[weight])
    assert not swanlab.link(run, outputs=[swanlab.Checkpoint(id="unrelated")])
    assert not swanlab.link(run, inputs=[swanlab.Dataset("train", "")], outputs=[weight])
    run.alive = False
    assert not swanlab.link(run, outputs=[weight])
    run.alive = True
    run.mode = "local"
    assert not swanlab.link(run, outputs=[weight])
    run.mode = "online"
    ctx.experiment_id = None
    assert not swanlab.link(run, outputs=[weight])
    assert run.config == {"lr": 0.1} and not weight.run_id and not weight.id
    send.assert_not_called()


@pytest.mark.parametrize(
    "path",
    [
        "oss://bucket/train/date=2026-01-01",
        "hf://datasets/org/tokenizer@main",
        "s3://bucket/key=part-0",
        "weights/private_key_examples",
        "data/secret_key.txt",
        "s3://bucket/revision=abc",
    ],
)
def test_regular_resource_paths_are_unchanged(path):
    assert swanlab.Dataset("d", path=path).paths == [path]
    assert swanlab.Checkpoint("m", step=1, path=path).paths == [path]


@pytest.mark.parametrize("invalid", ["-1", "oops", "1.5", "NaN"])
def test_invalid_eval_limit_does_not_block_training(monkeypatch, caplog, invalid):
    monkeypatch.setenv("SWANLAB_EVAL_MAX_SAMPLES", invalid)
    send = Mock(side_effect=AssertionError)
    monkeypatch.setattr(requests.Session, "request", send)
    with swanlab.init(project="review", mode="disabled") as run:
        run.log({"loss": 1.0})
        with swanlab.eval.init(project="review", workspace="team", dataset=swanlab.Dataset("d")) as ev:
            assert not ev.log_sample({"ok": True}, sample_id="0")
        assert ev.status == "FAILED" and ev.error and "max_samples" in ev.error
        assert invalid not in ev.error
        assert "oops" not in caplog.text
        run.log({"loss": 0.8})
    send.assert_not_called()
