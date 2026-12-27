"""Public entry points should be usable without logging in or opening files."""

from __future__ import annotations

import hashlib
import json
import sys
from types import SimpleNamespace
from typing import Any
from unittest.mock import Mock

import pytest
import requests

import swanlab
from swanlab.sdk import _resources


def test_manifest_uses_canonical_jsonl_and_immutable_rows():
    rows = [
        {"input": [1e-6, -0.0, 1e-7], "id": "q2"},
        {"id": "q1", "input": {"\ue000": None, "💚": "中文"}, "target": True},
    ]
    manifest = '{"id":"q1","input":{"💚":"中文","\ue000":null},"target":true}\n{"id":"q2","input":[0.000001,0,1e-7]}\n'
    a = swanlab.Dataset("demo", "v1", rows=rows)
    b = swanlab.Dataset("other", "v9", rows=reversed(rows))
    assert a.digest == b.digest == hashlib.sha256(manifest.encode()).hexdigest()
    assert a.size == 2 and a.rows[0]["id"] == "q2"
    rows[0]["input"] = 7
    a.rows[0].clear()
    assert a.rows[0]["input"] == [1e-6, 0, 1e-7]
    assert swanlab.Dataset("d", "v1", size=100).digest is None
    assert swanlab.Dataset("d", "v1", size=100, rows=rows).error
    assert swanlab.Dataset("d", "v1", rows=rows, digest="a" * 64).error


@pytest.mark.parametrize(
    "row",
    [
        {"id": "x", "target": 0},
        {"id": "\0", "input": 1},
        {"id": "测" * 22, "input": 1},
        {"id": "", "input": 1},
        {"id": "a", "input": {"nan": float("nan")}},
        {"id": "a", "input": 2**53},
        {"id": "a", "input": 1, "secret": True},
    ],
)
def test_invalid_manifests(row):
    assert swanlab.Dataset("d", "v", rows=[row]).error


def test_argument_binding_and_diagnostics(monkeypatch, caplog):
    sdk: Any = swanlab
    monkeypatch.setattr(_resources, "_last_warning", {})
    assert sdk.Dataset().error and sdk.Checkpoint(id="x", name="avoid-echo").error
    assert sdk.Checkpoint("m", 1, path="model?token=avoid-echo").error
    assert sdk.Checkpoint("m", True).error
    assert not sdk.link(bad="avoid-echo")
    for _ in range(2):
        with sdk.eval.init(bad="avoid-echo") as failed:
            assert not failed.log() and not failed.flush() and not failed.report(None)
        assert failed.status == "FAILED" and failed.error and not failed.finish()
        assert "avoid-echo" not in caplog.text + failed.error
    assert caplog.text.count("SwanLab init failed") == 1
    monkeypatch.setattr(_resources._log, "warning", Mock(side_effect=RuntimeError))
    assert sdk.Dataset("x", "", digest="unknown").error
    with sdk.eval.init(mode="local", metrics=["score"], dataset=swanlab.Dataset("d", "v"), rule="r@v") as ev:
        assert not ev.log() and not ev.flush(force=True) and not ev.finish(force=True)
        assert ev.dropped == 1 and ev.last_warning
        assert not ev.report() and ev.dropped == 2
        assert ev.log("x", scores={"score": True})
    assert ev.finish() and ev.dropped == 2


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
        {"record": "invalid"},
        {"aggregation": "sum"},
        {"step": -1},
    ],
)
def test_invalid_options_return_failed_evaluation(options):
    defaults = dict(mode="local", dataset=swanlab.Dataset("d", "v"), metrics=["acc"], rule="r@v1")
    with swanlab.eval.init(**{**defaults, **options}) as ev:
        assert not ev.log("q", scores={"acc": 0})
    assert ev.status == "FAILED" and ev.error


def test_local_mean_without_side_effects(monkeypatch, tmp_path):
    monkeypatch.setattr(requests.Session, "request", Mock(side_effect=AssertionError))
    rows = [dict(id=name, input="private") for name in ("a", "b")]
    with swanlab.eval.init(
        dataset=swanlab.Dataset("d", "1", rows=rows),
        metrics=["ok", "large"],
        record="scores",
        rule="rule@v1",
        mode="local",
    ) as ev:
        values = {"ok": True, "large": sys.float_info.max}
        assert not ev.log("missing", scores=values)
        assert not ev.log("a", scores={"ok": 1})
        assert not ev.log("a", scores=values, output="extra")
        assert not ev.log("a", scores=dict(values, large=float("inf")))
        assert ev.log("a", scores=values) and ev.flush()
        assert not ev.log("a", scores=values)
        assert ev.log("b", scores=dict(values, ok=False))
    assert ev.finish() and ev.dropped == 5 and ev.last_warning
    assert ev.summary["ok"].value == 0.5 and ev.summary["ok"].correct == ev.summary["ok"].incorrect == 1
    assert ev.summary["large"].value == sys.float_info.max and ev.summary["large"].unjudged == 2
    assert not ev.log("c", scores=values)
    assert ev.eval_id is None and not list(tmp_path.iterdir()) and not swanlab.has_run()


def test_manual_values_are_atomic_and_complete():
    args: dict[str, Any] = dict(
        mode="local",
        dataset=swanlab.Dataset("d", "v"),
        metrics=["a", "b"],
        rule="r@1",
        aggregation="manual",
        record="summary",
    )
    with swanlab.eval.init(**args) as ev:
        assert ev.report({"b": 1})
        assert not ev.report({"b": 0, "a": float("nan")})
        assert not ev.log("q", scores={"a": True, "b": True})
        assert ev.report({"a": swanlab.eval.Aggregate(0, reported=0)})
    assert ev.finish() and list(ev.summary) == ["a", "b"]
    assert ev.summary["b"].value == 1 and ev.summary["a"].reported == 0
    with swanlab.eval.init(**args) as partial:
        assert partial.report({"a": 0})
    assert partial.error and not partial.finish()


def test_link_only_updates_the_training_config_when_the_declaration_changes():
    core = SimpleNamespace(
        _run_ctx=SimpleNamespace(username="org", project="project", project_id="pid", experiment_id="eid")
    )
    run = SimpleNamespace(mode="online", id="display", _core=core, config={"lr": 0.1})
    assert swanlab.eval.run_info(run).run_id == "eid"
    data = swanlab.Dataset("train", "1", digest="f" * 64)
    first = swanlab.Checkpoint("early", 0, path="no-read.bin")
    assert swanlab.link(run, inputs=[data, data]) and swanlab.link(run, outputs=[first])
    before = dict(run.config)
    doc = json.loads(run.config["swanlab_lineage_v1"])
    assert doc["revision"] == 2 and len(doc["inputs"]) == len(doc["outputs"]) == 1
    assert swanlab.link(run, inputs=[data], outputs=[first])
    assert not swanlab.link(run, outputs=[swanlab.Checkpoint("late", 0)])
    assert not swanlab.link(run, inputs=[swanlab.Dataset("train", "1")])
    assert not swanlab.link(run, inputs=[swanlab.Dataset("train", "1", digest="0" * 64)])
    assert first.run_id == "eid" and run.config == before and run.config["lr"] == 0.1
    child = SimpleNamespace(project="project", workspace="org", project_id="pid", experiment_id="child", config={})
    assert swanlab.link(child, inputs=[first]) and not swanlab.link(child, outputs=[first])
    initial = json.loads(child.config["swanlab_lineage_v1"])["inputs"][0]
    assert initial["ownerRunId"] == "eid" and initial["localId"] == doc["outputs"][0]["localId"]
    doc["outputs"][0]["extension"] = "future"
    raw = run.config["swanlab_lineage_v1"] = json.dumps(doc)
    assert not swanlab.link(run, outputs=[swanlab.Checkpoint("late", 3)])
    assert run.config["swanlab_lineage_v1"] == raw


def test_link_retries_config_event_before_binding_checkpoint(tmp_path):
    from swanlab.sdk.internal.run.components.config import Config

    config = Config()
    config.update({"lr": 0.001})
    emit = Mock()
    config._bindctx(tmp_path / "config.yaml", emit, skip_store=True)
    emit.reset_mock()
    emit.side_effect = [OSError("transient"), OSError("still offline"), None]
    run = SimpleNamespace(project="project", workspace="org", project_id="pid", experiment_id="eid", config=config)
    weight = swanlab.Checkpoint("m", 10)
    for _ in range(2):
        assert not swanlab.link(run, outputs=[weight])
        assert weight.run_id is None
    assert swanlab.link(run, outputs=[weight]) and weight.run_id == "eid"
    assert swanlab.link(run, outputs=[weight])
    assert emit.call_count == 3
    first, retry, accepted = [entry.args[0].content for entry in emit.call_args_list]
    assert first == retry == accepted
    assert config["lr"] == 0.001 and json.loads(config["swanlab_lineage_v1"])["revision"] == 1
    assert not list(tmp_path.iterdir())


def test_link_retries_on_a_mapping_without_weak_reference_support():
    class Config(dict):
        __slots__ = ()

        def update(self, *args, **kwargs):
            super().update(*args, **kwargs)
            if self.get("offline"):
                raise OSError("transient")

    config = Config(offline=True)
    run = SimpleNamespace(project="project", workspace="org", project_id="pid", experiment_id="eid", config=config)
    weight = swanlab.Checkpoint("m", 10)
    assert not swanlab.link(run, outputs=[weight])
    assert weight.run_id is None and "swanlab_lineage_v1" not in config
    config["offline"] = False
    assert swanlab.link(run, outputs=[weight]) and weight.run_id == "eid"
    assert json.loads(config["swanlab_lineage_v1"])["revision"] == 1
