"""Eval v1.2 SDK 侧的单元测试：队列、聚合上报、样本、状态直连与离线恢复。"""

from __future__ import annotations

import json
from typing import Any

import pytest

from swanlab.sdk.internal.core_python.eval import (
    EvalErrorCode,
    EvalQueue,
    EvalRun,
    EvalServerRejection,
    EvalStateError,
    EvalStateStore,
    RecordingTransport,
    ensure_normalized_version,
    is_valid_eval_id,
    new_eval_id,
    normalize_version,
    validate_sample_id,
)


class TestEvalId:
    def test_new_eval_id_matches_server_shape(self):
        for _ in range(50):
            value = new_eval_id()
            assert is_valid_eval_id(value)
            assert len(value) == 32
            assert value == value.lower()
            assert all(ch in "0123456789abcdef" for ch in value)

    @pytest.mark.parametrize("value", ["", "nothex", "g" * 32, "0" * 31, "0" * 33, "0" * 31 + "A"])
    def test_rejects_bad_shapes(self, value):
        assert not is_valid_eval_id(value)


class TestVersionNormalization:
    def test_normalize_trims_and_collapses(self):
        assert normalize_version("  v2  ") == "v2"
        assert normalize_version("v 2\t\tb") == "v 2 b"

    def test_accepts_already_normalized(self):
        assert ensure_normalized_version("v2") == "v2"
        assert ensure_normalized_version("v2 final") == "v2 final"

    @pytest.mark.parametrize("value", [" v2", "v2 ", "v  2", "\tv2"])
    def test_rejects_unnormalized_and_suggests_value(self, value):
        with pytest.raises(ValueError) as excinfo:
            ensure_normalized_version(value)
        assert "not normalized" in str(excinfo.value)
        assert repr(normalize_version(value)) in str(excinfo.value)


class TestSampleIds:
    def test_accepts_valid(self):
        assert validate_sample_id("q_042") == "q_042"
        assert validate_sample_id("题-42") == "题-42"

    @pytest.mark.parametrize("value", ["", "\x00abc", "a\x7fb"])
    def test_rejects_empty_and_control_chars(self, value):
        with pytest.raises(ValueError):
            validate_sample_id(value)

    def test_rejects_over_64_bytes(self):
        validate_sample_id("a" * 64)
        with pytest.raises(ValueError):
            validate_sample_id("a" * 65)
        with pytest.raises(ValueError):
            validate_sample_id("🐍" * 17)


class TestQueue:
    def test_records_keep_insertion_order(self, tmp_path):
        queue = EvalQueue(tmp_path, "f" * 32)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("aggregate", {"a": 2})
        queue.enqueue("sample", {"a": 3})
        queue.enqueue("finish", {"a": 4})
        assert [r.kind for r in queue.pending()] == ["create", "aggregate", "sample", "finish"]

    def test_unknown_kind_is_rejected(self, tmp_path):
        queue = EvalQueue(tmp_path, "f" * 32)
        with pytest.raises(ValueError, match="unknown record kind"):
            queue.enqueue("summary", {})

    def test_only_acked_records_are_dropped_and_order_is_preserved(self, tmp_path):
        queue = EvalQueue(tmp_path, "0" * 32)
        queue.enqueue("create", {"n": 0})
        queue.enqueue("aggregate", {"n": 1})
        queue.enqueue("sample", {"n": 2})
        sent = list(queue.drain(lambda r: r.payload["n"] < 2))
        assert [r.payload["n"] for r in sent] == [0, 1]
        assert [r.payload["n"] for r in queue.pending()] == [2]

    def test_failed_send_keeps_everything(self, tmp_path):
        queue = EvalQueue(tmp_path, "1" * 32)
        queue.enqueue("create", {})
        list(queue.drain(lambda r: False))
        assert len(queue.pending()) == 1

    def test_survives_restart(self, tmp_path):
        EvalQueue(tmp_path, "2" * 32).enqueue("create", {"x": 1})
        assert EvalQueue(tmp_path, "2" * 32).pending()[0].payload == {"x": 1}


class TestQueueTailRepair:
    def _queue(self, tmp_path):
        return EvalQueue(tmp_path, "5" * 32)

    def test_truncated_last_line_is_ignored(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("sample", {"a": 2})
        raw = queue.path.read_bytes()
        queue.path.write_bytes(raw[:-5])
        assert [r.kind for r in queue.pending()] == ["create"]

    def test_valid_tail_without_newline_is_kept_and_fenced_before_next_enqueue(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("sample", {"a": 2})
        queue.path.write_bytes(queue.path.read_bytes().rstrip(b"\n"))
        assert [r.payload["a"] for r in queue.pending()] == [1, 2]
        queue.enqueue("sample", {"a": 3})
        assert [r.payload["a"] for r in queue.pending()] == [1, 2, 3]

    def test_truncated_tail_is_dropped_before_the_next_enqueue(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("sample", {"a": 2})
        raw = queue.path.read_bytes()
        queue.path.write_bytes(raw[:-5])
        queue.enqueue("sample", {"a": 3})
        assert [r.payload["a"] for r in queue.pending()] == [1, 3]

    def test_truncated_multibyte_utf8_tail_is_tolerated_and_repaired(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("sample", {"output": "中文输出"})
        raw = queue.path.read_bytes()
        cut = raw.rindex("中".encode("utf-8")) + 1
        queue.path.write_bytes(raw[:cut])
        assert [r.kind for r in queue.pending()] == ["create"]
        queue.enqueue("sample", {"a": 2})
        assert [r.payload.get("a") for r in queue.pending()] == [1, 2]

    def test_corrupt_middle_line_still_raises(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", {"a": 1})
        queue.enqueue("sample", {"a": 2})
        lines = queue.path.read_text().splitlines()
        lines[0] = "{not json"
        queue.path.write_text("\n".join(lines) + "\n")
        with pytest.raises(json.JSONDecodeError):
            queue.pending()


class TestQueueStrictJson:
    def test_non_finite_payload_is_rejected_before_writing(self, tmp_path):
        queue = EvalQueue(tmp_path, "6" * 32)
        with pytest.raises(ValueError):
            queue.enqueue("sample", {"value": float("nan")})
        with pytest.raises(ValueError):
            queue.enqueue("sample", {"value": float("inf")})
        assert not queue.path.exists()

    def test_non_finite_constant_in_existing_file_is_reported(self, tmp_path):
        queue = EvalQueue(tmp_path, "6" * 32)
        queue.path.write_text('{"kind":"sample","eval_id":"' + "6" * 32 + '","value":NaN}\n', encoding="utf-8")
        with pytest.raises(ValueError, match="non-finite"):
            queue.pending()


class TestStateStore:
    def test_round_trips_created_status_and_metrics(self, tmp_path):
        path = tmp_path / "state.json"
        store = EvalStateStore(path, "a" * 32)
        assert store.created is False
        assert store.status == "RUNNING"
        assert store.reported_metrics == frozenset()
        store.mark_created()
        store.mark_reported(["accuracy", "f1"])
        store.set_status("FINISHED")
        again = EvalStateStore(path, "a" * 32)
        assert again.created is True
        assert again.reported_metrics == frozenset({"accuracy", "f1"})
        assert again.status == "FINISHED"

    def test_corrupt_state_refuses_to_guess(self, tmp_path):
        path = tmp_path / "state.json"
        path.write_text("{not json")
        with pytest.raises(EvalStateError):
            EvalStateStore(path, "c" * 32)

    def test_state_of_another_eval_is_refused(self, tmp_path):
        path = tmp_path / "state.json"
        EvalStateStore(path, "d" * 32).mark_created()
        with pytest.raises(EvalStateError):
            EvalStateStore(path, "e" * 32)


class TestEvalRun:
    def _run(self, tmp_path: Any, **kwargs: Any) -> EvalRun:
        args: dict[str, Any] = dict(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            manifest_digest="d" * 64,
            project_id="proj_cuid_1",
            state_dir=tmp_path,
        )
        args.update(kwargs)
        if "metrics" in kwargs and "metric" not in kwargs:
            args["metric"] = None
        return EvalRun(**args)

    def test_create_enqueues_and_does_not_send(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        assert transport.calls == []
        assert run.pending == 1
        assert run.state == "RUNNING"

    def test_flush_replays_create_report_sample_finish_in_order(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        run.report(metric="accuracy", avg_value=0.82, reported=500, total=500)
        run.log_sample(sample_id="q_1", value=0.9, judged="correct")
        run.finish()
        assert run.flush() == 4
        assert [name for name, _ in transport.calls] == ["create", "report", "log_sample", "finish"]
        assert run.pending == 0

    def test_report_mapping_list_and_keyword_forms_are_normalized(self, tmp_path):
        run = self._run(tmp_path)
        run.report({"accuracy": {"avg_value": 0.82, "reported": 10}, "f1": 0.77})
        run.report([{"metric": "recall", "avgValue": 0.91, "total": 10}])
        run.report(metric="bleu", avg_value=4, unjudged=0)
        reports = [r for r in run._queue.pending() if r.kind == "aggregate"]
        assert reports[0].payload["metrics"] == [
            {"metric": "accuracy", "avg_value": 0.82, "reported": 10},
            {"metric": "f1", "avg_value": 0.77},
        ]
        assert reports[1].payload["metrics"] == [{"metric": "recall", "avg_value": 0.91, "total": 10}]
        assert reports[2].payload["metrics"] == [{"metric": "bleu", "avg_value": 4.0, "unjudged": 0}]

    def test_report_omits_unset_counts(self, tmp_path):
        run = self._run(tmp_path)
        run.report(metric="accuracy", avg_value=0.5)
        item = [r for r in run._queue.pending() if r.kind == "aggregate"][0].payload["metrics"][0]
        assert item == {"metric": "accuracy", "avg_value": 0.5}
        for name in ("reported", "valued", "total", "correct", "incorrect", "failed", "unjudged"):
            assert name not in item

    @pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf"), 10**400])
    def test_report_rejects_non_finite_avg_value_before_queueing(self, tmp_path, bad):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="finite"):
            run.report(metric="accuracy", avg_value=bad)  # type: ignore[arg-type]
        assert [r.kind for r in run._queue.pending()] == ["create"]

    @pytest.mark.parametrize("bad", [-1, 1.5, True, "1", 1 << 64])
    def test_report_rejects_invalid_counts_before_queueing(self, tmp_path, bad):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="non-negative int"):
            run.report(metric="accuracy", avg_value=0.5, reported=bad)  # type: ignore[arg-type]
        assert [r.kind for r in run._queue.pending()] == ["create"]

    def test_report_rejects_unknown_fields_duplicates_empty_and_too_many(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="unknown report field"):
            run.report([{"metric": "accuracy", "avg_value": 0.5, "extra": 1}])
        with pytest.raises(ValueError, match="does not match"):
            run.report({"accuracy": {"metric": "f1", "avg_value": 0.5}})
        with pytest.raises(ValueError, match="duplicate metric"):
            run.report([{"metric": "accuracy", "avg_value": 0.5}, {"metric": "accuracy", "avg_value": 0.6}])
        with pytest.raises(ValueError, match="at least one"):
            run.report({})
        with pytest.raises(ValueError, match="1..256"):
            run.report([{"metric": f"m{i}", "avg_value": 1.0} for i in range(257)])

    def test_finish_finished_requires_every_declared_metric(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        run.report(metric="accuracy", avg_value=0.8)
        with pytest.raises(ValueError, match="f1"):
            run.finish()
        assert [r.kind for r in run._queue.pending()] == ["create", "aggregate"]
        assert run.state == "RUNNING"

    def test_finish_failed_does_not_require_aggregate(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        run.finish(status="FAILED")
        assert run.flush() == 2
        assert [name for name, _ in transport.calls] == ["create", "finish"]
        assert transport.calls[-1][1]["status"] == "FAILED"
        assert run.state == "FAILED"

    def test_finish_status_can_be_overwritten_in_any_direction(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        run.report(metric="accuracy", avg_value=0.8)
        run.finish()
        run.finish(status="RUNNING")
        run.finish(status="FAILED")
        assert run.flush() == 5
        assert [payload["status"] for name, payload in transport.calls if name == "finish"] == [
            "FINISHED",
            "RUNNING",
            "FAILED",
        ]
        assert run.state == "FAILED"

    def test_repeating_same_status_is_a_noop(self, tmp_path):
        run = self._run(tmp_path)
        run.finish(status="FAILED")
        run.finish(status="FAILED")
        assert [r.kind for r in run._queue.pending()] == ["create", "finish"]

    def test_retry_after_transport_failure_keeps_records(self, tmp_path):
        class Flaky(RecordingTransport):
            def __init__(self):
                super().__init__()
                self.fail = True

            def report(self, payload):
                if self.fail:
                    self.fail = False
                    raise ConnectionError("offline")
                super().report(payload)

        transport = Flaky()
        run = self._run(tmp_path, transport=transport)
        run.report(metric="accuracy", avg_value=0.5)
        assert run.flush() == 1
        assert [r.kind for r in run._queue.pending()] == ["aggregate"]
        assert run.flush() == 1
        assert run.pending == 0

    def test_same_sample_and_metric_can_be_reported_again_and_last_one_is_later(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        run.log_sample(sample_id="q_1", value=0.2, judged="incorrect", metric="accuracy")
        run.log_sample(sample_id="q_1", value=0.9, judged="correct", metric="accuracy")
        assert [r.kind for r in run._queue.pending()] == ["create", "sample", "sample"]
        run.flush()
        samples = [payload for name, payload in transport.calls if name == "log_sample"]
        assert [s["value"] for s in samples] == [0.2, 0.9]

    def test_report_after_finish_is_allowed_because_status_is_display_only(self, tmp_path):
        run = self._run(tmp_path)
        run.finish(status="FAILED")
        run.report(metric="accuracy", avg_value=0.8)
        assert [r.kind for r in run._queue.pending()] == ["create", "finish", "aggregate"]


class TestResumeAndOfflineRecovery:
    def _run(self, tmp_path: Any, **kwargs: Any) -> EvalRun:
        args: dict[str, Any] = dict(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v02",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            manifest_digest="d" * 64,
            project_id="proj_cuid_1",
            state_dir=tmp_path,
        )
        args.update(kwargs)
        return EvalRun(**args)

    def test_resume_replays_pending_order_without_duplicate_create(self, tmp_path):
        first = self._run(tmp_path)
        first.report(metric="accuracy", avg_value=0.8)
        first.finish()
        second = self._run(tmp_path, eval_id=first.eval_id, transport=RecordingTransport())
        assert [r.kind for r in second._queue.pending()] == ["create", "aggregate", "finish"]
        assert second.flush() == 3
        assert not (tmp_path / "queue" / f"{first.eval_id}.jsonl").exists()
        assert not list((tmp_path / "queue").glob("*.jsonl")) if (tmp_path / "queue").exists() else True

    def test_acked_metrics_and_status_survive_restart(self, tmp_path):
        first = self._run(tmp_path, transport=RecordingTransport())
        first.finish(status="FAILED")
        assert first.flush() == 2
        second = self._run(tmp_path, eval_id=first.eval_id, transport=RecordingTransport())
        assert second.pending == 0
        assert second.state == "FAILED"
        assert second.reported_metrics == frozenset()

        second.report(metric="accuracy", avg_value=0.8)
        second.finish()
        assert second.flush() == 2
        third = self._run(tmp_path, eval_id=first.eval_id, transport=RecordingTransport())
        assert third.reported_metrics == frozenset({"accuracy"})
        assert third.state == "FINISHED"
        # 无需再次 report；已确认的聚合覆盖了声明 metric。
        third.finish(status="RUNNING")
        assert third.pending == 1

    def test_pending_aggregate_counts_toward_finish_after_restart(self, tmp_path):
        first = self._run(tmp_path)
        first.report(metric="accuracy", avg_value=0.8)
        second = self._run(tmp_path, eval_id=first.eval_id)
        second.finish()
        assert second.state == "FINISHED"

    def test_aggregate_dead_rejection_revokes_following_finish(self, tmp_path):
        class Reject(RecordingTransport):
            def report(self, payload):
                raise EvalServerRejection(EvalErrorCode.INVALID_AGGREGATE, message="bad aggregate")

        run = self._run(tmp_path, transport=Reject())
        run.report(metric="accuracy", avg_value=0.8)
        run.finish()
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.INVALID_AGGREGATE
        assert run.state == "RUNNING"
        assert [r.kind for r in run._queue.pending()] == []
        # status 没有发送；修正后必须重新 finish。
        assert all(name != "finish" for name, _ in run._transport.calls)  # type: ignore[attr-defined]

    def test_aggregate_retryable_failure_keeps_finish_queued_but_never_sends_status(self, tmp_path):
        class BusyOnce(RecordingTransport):
            def __init__(self):
                super().__init__()
                self.failed = False

            def report(self, payload):
                if not self.failed:
                    self.failed = True
                    raise EvalServerRejection(EvalErrorCode.EVAL_SCOPE_UNAVAILABLE, message="scope unavailable")
                super().report(payload)

        transport = BusyOnce()
        run = self._run(tmp_path, transport=transport)
        run.report(metric="accuracy", avg_value=0.8)
        run.finish()
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.retryable is True
        assert [name for name, _ in transport.calls] == ["create"]
        assert [r.kind for r in run._queue.pending()] == ["aggregate", "finish"]
        assert run.flush() == 2
        assert [name for name, _ in transport.calls] == ["create", "report", "finish"]

    def test_status_dead_rejection_reverts_local_state(self, tmp_path):
        class RejectStatus(RecordingTransport):
            def finish(self, payload):
                raise EvalServerRejection(EvalErrorCode.EVAL_NOT_FOUND, message="gone")

        run = self._run(tmp_path, transport=RejectStatus())
        run.report(metric="accuracy", avg_value=0.8)
        run.finish()
        with pytest.raises(EvalServerRejection):
            run.flush()
        assert run.state == "RUNNING"
        assert run.pending == 0

    def test_pending_status_is_adopted_on_restart(self, tmp_path):
        first = self._run(tmp_path)
        first.report(metric="accuracy", avg_value=0.8)
        first.finish()
        second = self._run(tmp_path, eval_id=first.eval_id)
        assert second.state == "FINISHED"
        assert second.reported_metrics == frozenset({"accuracy"})


class TestSampleValidation:
    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            manifest_digest="d" * 64,
            project_id="proj",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    @pytest.mark.parametrize(
        ("judged", "value", "match"),
        [
            ("correct", None, "requires a value"),
            ("incorrect", None, "requires a value"),
            (None, None, "report a value"),
            ("failed", 0.5, "must not carry a value"),
        ],
    )
    def test_rejects_bad_sample_shapes(self, tmp_path, judged, value, match):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match=match):
            run.log_sample(sample_id="q_1", value=value, judged=judged)

    def test_accepts_failed_without_value_and_unjudged_with_value(self, tmp_path):
        run = self._run(tmp_path)
        assert run.log_sample(sample_id="q_1", judged="failed") is None
        assert run.log_sample(sample_id="q_2", value=0.6) is None
        assert [r.kind for r in run._queue.pending()] == ["create", "sample", "sample"]

    @pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
    def test_rejects_non_finite_value(self, tmp_path, bad):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="finite"):
            run.log_sample(sample_id="q_1", value=bad, judged="correct")

    def test_output_and_reason_limit_is_utf8_bytes(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="OUTPUT_TOO_LONG"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="x" * 4097)
        with pytest.raises(ValueError, match="UTF-8 bytes"):
            run.log_sample(sample_id="q_2", value=0.5, judged="correct", reason="测" * 1366)
        assert run.log_sample(sample_id="q_3", value=0.5, judged="correct", output="测" * 1365) is None
        assert [r.kind for r in run._queue.pending()] == ["create", "sample"]


class TestMultiMetric:
    def _run(self, tmp_path, **kw):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            state_dir=tmp_path,
            transport=RecordingTransport(),
            **kw,
        )

    def test_declares_set_and_defaults_to_primary(self, tmp_path):
        run = self._run(tmp_path, metrics=["f1", "accuracy"], primary="accuracy")
        assert run.metrics == ("f1", "accuracy")
        assert run.metric == "accuracy"
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        assert [r.payload["metric"] for r in run._queue.pending() if r.kind == "sample"] == ["accuracy"]

    def test_multi_metric_needs_explicit_primary(self, tmp_path):
        with pytest.raises(ValueError, match="primary= is required"):
            self._run(tmp_path, metrics=["accuracy", "f1"])

    def test_primary_must_be_declared(self, tmp_path):
        with pytest.raises(ValueError, match="not among the declared"):
            self._run(tmp_path, metrics=["accuracy", "f1"], primary="recall")

    def test_metric_and_metrics_are_mutually_exclusive(self, tmp_path):
        with pytest.raises(ValueError, match="not both"):
            self._run(tmp_path, metric="accuracy", metrics=["accuracy"], primary="accuracy")

    def test_one_of_them_is_required(self, tmp_path):
        with pytest.raises(ValueError, match="required"):
            self._run(tmp_path)

    def test_duplicate_metrics_are_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="duplicates"):
            self._run(tmp_path, metrics=["accuracy", "accuracy"], primary="accuracy")

    def test_undeclared_sample_metric_is_rejected_but_report_can_carry_extra_metrics(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy"], primary="accuracy")
        with pytest.raises(ValueError, match="was not declared"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="f1")
        run.report({"accuracy": 0.8, "extra_metric": 0.2})
        run.finish()
        assert run.state == "FINISHED"

    def test_finish_finished_requires_aggregate_for_every_declared_metric(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        run.report({"accuracy": 0.8, "f1": 0.7})
        run.finish()
        assert run.state == "FINISHED"


def test_queue_jsonl_contains_expected_fields(tmp_path):
    run = EvalRun(
        run_id="run-1",
        step=1,
        dataset="mnist",
        dataset_version="v2",
        scoring_rule="exact_match@v1",
        metric="accuracy",
        state_dir=tmp_path,
        transport=RecordingTransport(),
    )
    run.log_sample(sample_id="q_1", value=0.7, judged="correct")
    lines = (tmp_path / "queue" / f"{run.eval_id}.jsonl").read_text().strip().splitlines()
    payloads = [json.loads(line) for line in lines]
    assert [p["kind"] for p in payloads] == ["create", "sample"]
    assert set(payloads[1]) == {
        "id",
        "kind",
        "eval_id",
        "sample_id",
        "metric",
        "value",
        "judged",
        "output",
        "reason",
        "project_id",
        "dataset_version_id",
    }
