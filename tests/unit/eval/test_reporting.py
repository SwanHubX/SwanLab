"""Sample batching, summary metrics and evaluation lifecycle."""

from __future__ import annotations

import inspect
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from typing import Any
from unittest.mock import Mock

import pytest

import swanlab
from swanlab.sdk.internal import runtime_client as training
from swanlab.sdk.internal.pkg import console, fork

from ._service import ACCESS, CONNECTION, DATA, HOST, START


def test_unsupported_sample_argument_does_not_interrupt_reporting(service):
    with swanlab.eval.init(**START) as ev:
        assert "media" not in inspect.signature(ev.log_sample).parameters
        unsupported: dict[str, Any] = {"media": {}}
        assert not ev.log_sample({"ok": False}, sample_id="q", **unsupported)
        assert ev.dropped == 1 and ev.last_warning
        assert ev.log_sample({"ok": True}, sample_id="q", output="42")
    assert ev.finish() and ev.summary["ok"].value == 1


@pytest.mark.parametrize("explicit_flush", [False, True])
def test_log_overwrites_are_independent_of_batch_boundaries(service, explicit_flush):
    with swanlab.eval.init(**START) as ev:
        for pred in [0, 1]:
            assert ev.log_sample({"ok": pred}, sample_id=str(pred), flush=explicit_flush)
            assert ev.log({"ok": pred}, count=1_000_000)
        assert len(service.requests["samples"]) == (2 if explicit_flush else 0)
        assert not service.requests["aggregate"]
    assert ev.finish()
    assert [cell["value"] for p in service.bodies("samples") for cell in p["samples"]] == [0, 1]
    assert service.bodies("aggregate")[0]["metrics"] == [{"metric": "ok", "avgValue": 1.0, "reported": 1_000_000}]


def test_log_rejects_unsafe_counts_without_losing_valid_metrics(service, eval_warnings):
    limit = 2**53 - 1
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as ev:
        assert ev.log({"ok": 1}, count=limit)
        assert not ev.log({"ok": 0}, count=limit + 1)
        assert ev.last_warning == eval_warnings[-1]
        assert not ev.log({"ok": 0, "bad": swanlab.eval.Aggregate(1, valued=limit + 1)})
        assert ev.dropped == 2 and ev.metrics == ("ok",)
        assert ev.log({"empty": 0}, count=0)
    assert ev.finish()
    assert service.bodies("aggregate")[0]["metrics"] == [
        {"metric": "ok", "avgValue": 1.0, "reported": limit},
        {"metric": "empty", "avgValue": 0.0, "reported": 0},
    ]


def test_metric_counts_are_separate_from_dataset_size_and_page_total(service):
    with swanlab.eval.init(**CONNECTION, dataset=swanlab.Dataset("demo", size=100)) as ev:
        assert ev.log_sample({"ok": True}, sample_id="first")
    assert ev.finish() and ev.eval_id
    counts = dict(reported=1, valued=1, correct=1, incorrect=0, failed=0, unjudged=0)
    assert service.bodies("aggregate")[0]["metrics"] == [dict(metric="ok", avgValue=1.0, **counts)]

    with swanlab.eval.Client(**ACCESS) as api:
        record = api.evaluation(ev.eval_id)
        assert vars(record.summary()["ok"]) == dict(value=1.0, **counts)
        assert record.target_samples == 100
        assert record.samples(metric="ok").total == 1


@pytest.mark.parametrize("width", [1, 3, 100])
def test_bound_batches(service, width):
    scores = {f"m{i}": 1 for i in range(width)}
    with swanlab.eval.init(**dict(START, metrics=list(scores))) as ev:
        for i in range(201 // width + 1):
            assert ev.log_sample(scores, sample_id=str(i), output="字" * 1365)
    assert ev.finish()
    assert all(len(req.body) <= 512 * 1024 for req in service.requests["samples"])
    batches = [b["samples"] for b in service.bodies("samples")]
    assert all(1 <= len(b) <= 100 for b in batches)
    assert sum(map(len, batches)) == (201 // width + 1) * width


@pytest.mark.parametrize("exc", [ValueError("private"), KeyboardInterrupt(), SystemExit(2)])
def test_user_exceptions_survive_context_cleanup(service, exc):
    ev = swanlab.eval.init(**START)
    with pytest.raises(type(exc)) as caught:
        with ev:
            raise exc
    assert caught.value is exc
    assert ev.error and "private" not in ev.error and not ev.finish()
    assert service.bodies("status") == [{"status": "FAILED"}]


def test_dynamic_metrics_are_registered_once_in_order_before_publication(service):
    with swanlab.eval.init(**CONNECTION, name="Math · first", dataset=DATA) as ev:
        assert ev.eval_id and ev.dataset_cuid == "data"
        assert not ev.metrics and ev.name == "Math · first"
        assert not ev.log_sample({"bad": float("inf")}, sample_id="0")
        assert not ev.log({"bad": 1, "other": float("nan")})
        assert not service.requests[ev.eval_id]
        service.lose.add(ev.eval_id)
        assert ev.log_sample({"accuracy": True, "loss": 0.6}, sample_id="0", flush=True)
        assert ev.log_sample({"loss": 0.4}, sample_id="1")
        assert ev.log({"f1": 0.88, "accuracy": 0.91}, count=1_000_000)
        assert ev.log({"accuracy": 0.95}, count=1_000_000)
        assert ev.metrics == ("accuracy", "loss", "f1")
        assert not service.requests["aggregate"]
        assert not ev.log({"f1": 0, "new": 1}, count=-1)
        assert ev.log_sample({"accuracy": True}, sample_id="2")
    assert ev.finish() and ev.dropped == 3 and not service.lose
    assert list(ev.summary) == ["accuracy", "loss", "f1"]
    assert ev.summary["accuracy"] == swanlab.eval.Aggregate(0.95, reported=1_000_000)
    assert ev.summary["f1"] == swanlab.eval.Aggregate(0.88, reported=1_000_000)
    assert ev.summary["loss"].value == 0.5 and ev.summary["loss"].reported == 2
    create = service.bodies("evals")[0]
    assert create == dict(name=ev.name, evalId=ev.eval_id, datasetName=DATA.name, datasetPaths=DATA.paths)
    first, retry, second = service.requests[ev.eval_id]
    assert first.body == retry.body and first.url == retry.url
    assert json.loads(first.body) == dict(metrics=["accuracy", "loss"])
    assert json.loads(second.body) == dict(metrics=["f1"])
    assert len(service.requests["status"]) == 1
    with swanlab.eval.Client(**ACCESS) as api:
        record = api.evaluation(ev.eval_id)
        assert record.rule is None and record.metrics == ev.metrics
        assert record.summary() == ev.summary


@pytest.mark.parametrize("limit, expected", [("default", 1000), (0, 0), (2, 2), (None, 1005)])
def test_only_details_are_capped_and_excess_samples_are_streamed(service, limit, expected):
    config: dict[str, Any] = {} if limit == "default" else {"eval": {"max_samples": limit}}
    settings = swanlab.Settings(api_host=HOST, api_key="test-key", **config)
    with swanlab.eval.init(**dict(START, settings=settings, metrics=["ok", "loss"])) as ev:
        for index in range(1005):
            assert ev.log_sample({"ok": index < 3, "loss": index}, sample_id=str(index))
        assert len(ev._ids) == expected
        assert not ev.dropped
    assert ev.finish() and not ev._ids
    assert ev.summary["ok"].value == 3 / 1005
    assert ev.summary["ok"].reported == 1005
    assert ev.summary["loss"].value == 502
    details = [row for body in service.bodies("samples") for row in body["samples"]]
    assert len(details) == 2 * expected
    assert {row["sampleId"] for row in details} == {str(i) for i in range(expected)}


def test_log_by_itself_with_settings_and_global_defaults(service, monkeypatch):
    monkeypatch.setenv("SWANLAB_WORKSPACE", "org")
    monkeypatch.setenv("SWANLAB_API_HOST", HOST)
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    swanlab.merge_settings({"project": {"name": "demo"}, "eval": {"max_samples": 0}})
    with swanlab.eval.init(dataset=DATA) as ev:
        assert ev.log({"b": 0, "a": swanlab.eval.Aggregate(0.1, reported=10)})
        assert not ev.log({"a": 0, "b": float("nan")})
        assert ev.log({"a": 0.9}, count=0)
        assert ev.log_sample({"a": True}, sample_id="0", output="not retained")
        assert not service.requests["aggregate"]
    assert ev.finish() and list(ev.summary) == ["b", "a"]
    assert ev.summary == {"a": swanlab.eval.Aggregate(0.9, reported=0), "b": swanlab.eval.Aggregate(0)}
    assert not service.requests["samples"]
    assert not swanlab.has_run() and not training.exists()


def test_sample_rejections_are_recoverable_and_do_not_corrupt_streaming_means(service):
    with swanlab.eval.init(**dict(START, metrics=["ok", "large"])) as ev:
        values = {"ok": True, "large": sys.float_info.max}
        assert not ev.log_sample(values, sample_id="\0")
        assert not ev.log_sample(values, sample_id="测" * 22)
        assert not ev.log_sample({"undeclared": 1}, sample_id="a")
        assert not ev.log_sample(dict(values, large=float("inf")), sample_id="a")
        assert ev.log_sample(values, sample_id="a", flush=True)
        assert not ev.log_sample(values, sample_id="a")
        assert ev.log_sample(dict(values, ok=False), sample_id="b")
    assert ev.finish() and ev.dropped == 5 and ev.last_warning
    assert ev.summary["ok"].value == 0.5 and ev.summary["ok"].correct == ev.summary["ok"].incorrect == 1
    assert ev.summary["large"].value == sys.float_info.max and ev.summary["large"].unjudged == 2
    assert not ev.log_sample(values, sample_id="c")


def test_empty_or_missing_metric_fails_only_the_evaluation(service):
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as empty:
        assert not empty.log({})
    assert empty.error and not empty.finish()
    with swanlab.eval.init(**dict(START, metrics=["ok", "missing"])) as incomplete:
        assert incomplete.log({"ok": 1})
    assert incomplete.error and not incomplete.finish()
    assert not service.requests["aggregate"]
    assert service.bodies("status") == [dict(status="FAILED")] * 2


def test_metric_registration_failure_never_writes_unregistered_values(service):
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as ev:
        service.offline.add(ev.eval_id)
        assert not ev.log_sample({"ok": True}, sample_id="a", flush=True)
    assert not ev.finish() and ev.error and "private" not in ev.error
    assert not service.requests["samples"] and not service.requests["aggregate"]
    assert service.bodies("status") == [{"status": "FAILED"}]


def test_log_rejects_sample_id_without_overwriting_the_summary(service, eval_warnings):
    with swanlab.eval.init(**START) as evaluation:
        ev: Any = evaluation
        assert ev.log({"ok": 0.75}, count=100)
        assert not ev.log({"ok": False}, sample_id="private-id")
        assert ev.dropped == 1 and ev.last_warning == eval_warnings[-1]
        assert "log_sample()" in ev.last_warning and "private-id" not in ev.last_warning
        assert not service.requests["samples"] and not service.requests["aggregate"]
        assert ev.log_sample({"ok": True}, sample_id="private-id", flush=True)
        assert len(service.requests["samples"]) == 1
    assert ev.finish() and ev.summary == {"ok": swanlab.eval.Aggregate(0.75, reported=100)}


def test_binding_errors_on_running_eval_do_not_interrupt_reporting(service, monkeypatch, eval_warnings):
    failing_console = Mock(side_effect=RuntimeError)
    monkeypatch.setattr(console, "warning", failing_console)
    with swanlab.eval.init(**START) as evaluation:
        ev: Any = evaluation
        assert not ev.log_sample() and not ev.finish(force=True)
        assert ev.dropped == 1 and ev.last_warning
        assert not ev.log() and ev.dropped == 2
        assert ev.log_sample({"ok": True}, sample_id="x")
    assert ev.finish() and ev.dropped == 2
    assert failing_console.call_count == 3


def test_concurrent_metric_discovery_logging_and_finish(service):
    ev = swanlab.eval.init(**CONNECTION, dataset=DATA)

    def log(index):
        return ev.log_sample({"ok": index % 2 == 0, "loss": index}, sample_id=str(index))

    with ThreadPoolExecutor(max_workers=8) as threads:
        assert all(threads.map(log, range(256)))
        assert all(threads.map(lambda _: ev.finish(), range(16)))
    assert ev.eval_id and service.bodies(ev.eval_id) == [{"metrics": ["ok", "loss"]}]
    assert ev.summary["ok"].value == 0.5 and ev.summary["loss"].value == 127.5
    assert len(service.requests["aggregate"]) == len(service.requests["status"]) == 1
    cells = [cell for body in service.bodies("samples") for cell in body["samples"]]
    assert len(cells) == len({(row["sampleId"], row["metric"]) for row in cells}) == 512


def test_forked_context_cannot_publish_or_finish_the_parent_evaluation(service, monkeypatch):
    ev = swanlab.eval.init(**START)
    with monkeypatch.context() as child:
        child.setattr(fork, "is_forked", lambda pid: True)
        with ev:
            assert not ev.log_sample({"ok": True}, sample_id="child")
            assert not ev.log({"ok": False}) and not ev.finish()
    assert not service.requests["status"] and not service.requests["samples"]
    assert ev.log_sample({"ok": True}, sample_id="parent") and ev.finish()
    assert ev.summary["ok"].reported == 1


def test_exact_mean_handles_cancellation_unequal_denominators_and_missing_scores(service):
    values = [sys.float_info.max, 1.0, 1e-300, 0.125, -sys.float_info.max, -0.125]
    with swanlab.eval.init(**START) as ev:
        for i, number in enumerate(values):
            assert ev.log_sample({"ok": number}, sample_id=str(i))
        assert ev.log_sample({"ok": swanlab.eval.Score(None, judged="failed")}, sample_id="missing")
    assert ev.finish()
    saved = ev.summary["ok"]
    assert saved.value == float(sum(map(Fraction, values)) / len(values))
    assert saved.failed == 1 and saved.reported == 7 and saved.valued == 6


def test_escaped_details_and_compact_scores_share_the_same_batch_limit(service):
    metric = "🌟" * 32
    with swanlab.eval.init(**dict(START, metrics=[metric])) as ev:
        for i in range(100):
            value = 1 if i % 2 else swanlab.eval.Score(1, reason="\x00" * 4096)
            assert ev.log_sample({metric: value}, sample_id="🙂" * 15 + str(i))
    assert ev.finish()
    assert len(service.requests["samples"]) > 1
    assert all(len(req.body) <= 512 * 1024 for req in service.requests["samples"])
    assert sum(len(b["samples"]) for b in service.bodies("samples")) == 100
