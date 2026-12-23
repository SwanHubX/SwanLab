"""Eval v1.1 SDK 侧的单元测试：校验、离线队列、修订号与恢复语义。

传输层用 RecordingTransport，不产生网络请求；HTTP 地址/负载与错误体翻译在
``test_http_transport.py``。本版写契约为 create→Server、samples/finish→House，未发布的
``EvalRun.log()`` 与 summary 队列项已删除。
"""

import json
from typing import Any

import pytest

from swanlab.sdk.internal.core_python.eval import (
    EvalErrorCode,
    EvalQueue,
    EvalRun,
    EvalServerRejection,
    RecordingTransport,
    RevisionCounter,
    RevisionStateError,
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

    @pytest.mark.parametrize(
        "value",
        ["", "nothex", "g" * 32, "0" * 31, "0" * 33, "0" * 31 + "A"],
    )
    def test_rejects_bad_shapes(self, value):
        assert not is_valid_eval_id(value)

    def test_ids_are_unique(self):
        assert len({new_eval_id() for _ in range(200)}) == 200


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

    def test_rejects_empty(self):
        with pytest.raises(ValueError):
            ensure_normalized_version("")
        with pytest.raises(ValueError):
            ensure_normalized_version("   ")

    def test_rejects_non_str(self):
        with pytest.raises(TypeError):
            ensure_normalized_version(2)  # type: ignore[arg-type]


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
        # utf-8: a 4-byte emoji counts as 4 bytes
        with pytest.raises(ValueError):
            validate_sample_id("🐍" * 17)

    def test_rejects_non_str(self):
        with pytest.raises(TypeError):
            validate_sample_id(42)  # type: ignore[arg-type]


class TestRevisionCounter:
    def test_monotonic_within_process(self, tmp_path):
        counter = RevisionCounter(tmp_path / "rev.json", "a" * 32)
        assert [counter.next(), counter.next(), counter.next()] == [1, 2, 3]

    def test_survives_restart_without_reuse(self, tmp_path):
        path = tmp_path / "rev.json"
        first = RevisionCounter(path, "b" * 32)
        first.next()
        first.next()
        restarted = RevisionCounter(path, "b" * 32)
        assert restarted.next() == 3

    def test_corrupt_state_refuses_to_guess(self, tmp_path):
        path = tmp_path / "rev.json"
        path.write_text("{not json")
        with pytest.raises(RevisionStateError):
            RevisionCounter(path, "c" * 32)

    def test_state_of_another_eval_is_refused(self, tmp_path):
        path = tmp_path / "rev.json"
        RevisionCounter(path, "d" * 32).next()
        with pytest.raises(RevisionStateError):
            RevisionCounter(path, "e" * 32)


class TestQueue:
    def test_records_are_ordered_by_revision_and_kind(self, tmp_path):
        queue = EvalQueue(tmp_path, "f" * 32)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 2, {"a": 2})
        queue.enqueue("sample", 1, {"a": 3})
        assert [(r.kind, r.revision) for r in queue.pending()] == [
            ("create", 0),
            ("sample", 1),
            ("sample", 2),
        ]

    def test_summary_is_not_a_queue_kind(self, tmp_path):
        queue = EvalQueue(tmp_path, "f" * 32)
        with pytest.raises(ValueError, match="unknown record kind"):
            queue.enqueue("summary", 1, {})

    def test_only_acked_records_are_dropped(self, tmp_path):
        queue = EvalQueue(tmp_path, "0" * 32)
        queue.enqueue("create", 0, {})
        queue.enqueue("sample", 1, {})
        queue.enqueue("sample", 2, {})
        sent = list(queue.drain(lambda r: r.revision < 2))
        assert [r.revision for r in sent] == [0, 1]
        assert [r.revision for r in queue.pending()] == [2]

    def test_failed_send_keeps_everything(self, tmp_path):
        queue = EvalQueue(tmp_path, "1" * 32)
        queue.enqueue("create", 0, {})
        list(queue.drain(lambda r: False))
        assert len(queue.pending()) == 1

    def test_survives_restart(self, tmp_path):
        EvalQueue(tmp_path, "2" * 32).enqueue("create", 0, {"x": 1})
        assert EvalQueue(tmp_path, "2" * 32).pending()[0].payload == {"x": 1}


class TestEvalRun:
    def _run(self, tmp_path: Any, **kwargs: Any) -> EvalRun:
        args: dict[str, Any] = dict(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
        )
        args.update(kwargs)
        return EvalRun(**args)

    def test_create_enqueues_and_does_not_send(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        assert transport.calls == []
        assert run.pending == 1
        assert run.state == "RUNNING"

    def test_flush_replays_in_order(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport=transport)
        run.log_sample(sample_id="q_042", value=0.9, judged="correct", output="42")
        run.finish()
        assert run.flush() == 3
        assert [name for name, _ in transport.calls] == ["create", "log_sample", "finish"]
        assert run.pending == 0

    def test_retry_after_transport_failure_keeps_records(self, tmp_path):
        class Flaky(RecordingTransport):
            def __init__(self):
                super().__init__()
                self.fail = True

            def log_sample(self, payload):
                if self.fail:
                    self.fail = False
                    raise ConnectionError("offline")
                super().log_sample(payload)

        transport = Flaky()
        run = self._run(tmp_path, transport=transport)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        assert run.flush() == 1  # create only
        assert run.pending == 1  # sample kept
        assert run.flush() == 1
        assert run.pending == 0

    def test_revision_is_monotonic_across_restart(self, tmp_path):
        first = self._run(tmp_path)
        assert first.log_sample(sample_id="q_1", value=0.5, judged="correct") == 1
        first.finish()
        first.flush()
        assert first.reopen_revision() == 2
        assert first.log_sample(sample_id="q_2", value=0.5, judged="incorrect") == 2
        first.finish()
        first.flush()
        same = self._run(tmp_path, eval_id=first.eval_id)
        assert same.last_revision == 2
        assert same.log_sample(sample_id="q_3", value=0.5, judged="correct") == 3

    def test_rejects_unnormalized_dataset_version(self, tmp_path):
        with pytest.raises(ValueError):
            self._run(tmp_path, dataset_version=" v2")

    def test_rejects_bad_eval_id(self, tmp_path):
        with pytest.raises(ValueError):
            self._run(tmp_path, eval_id="cuid_like_value")

    def test_log_method_is_removed(self, tmp_path):
        """摘要由 House 从样本现算；只改本地状态的 log(score=...) 是假契约，已删除。"""
        run = self._run(tmp_path)
        assert not hasattr(run, "log")

    def test_sample_ids_are_unique_within_eval(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        with pytest.raises(ValueError, match="duplicate sample_id"):
            run.log_sample(sample_id="q_1", value=0.5, judged="incorrect")

    def test_cannot_report_after_finish(self, tmp_path):
        run = self._run(tmp_path)
        run.finish()
        with pytest.raises(RuntimeError):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct")

    def test_finish_twice_is_idempotent_but_cannot_change_status(self, tmp_path):
        run = self._run(tmp_path)
        run.finish()
        run.finish()
        with pytest.raises(RuntimeError):
            run.finish(status="FAILED")

    def test_queue_file_is_jsonl(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.7, judged="correct")
        lines = (tmp_path / "queue" / f"{run.eval_id}.jsonl").read_text().strip().splitlines()
        payloads = [json.loads(line) for line in lines]
        assert [p["kind"] for p in payloads] == ["create", "sample"]
        assert payloads[1]["revision"] == 1


class TestRevisionScope:
    """修订 = 一次完整上报的快照；逐题判分挂在当前修订上，由 finish() 封口。

    House 侧要用 revision 区分「同一修订内的真冲突」与「更高修订的合法重评」，所以 SDK 的修订
    语义必须与之对齐：不能每条记录各占一个修订号。
    """

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_samples_share_one_revision_until_finish_closes_it(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.log_sample(sample_id="q_2", value=0.5, judged="incorrect")
        assert run.current_revision == 1
        assert run.revision_open is True
        records = [r for r in run._queue.pending() if r.kind == "sample"]
        assert {r.revision for r in records} == {1}

    def test_finish_completes_the_revision_and_reopen_opens_a_new_one(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        assert run.revision_open is True
        run.finish()
        assert run.revision_open is False
        # finish 之后同一对象不可再写，直到显式 reopen_revision()
        with pytest.raises(RuntimeError, match="already FINISHED"):
            run.log_sample(sample_id="q_2", value=0.5, judged="correct")
        assert run.reopen_revision() == 2
        assert run.state == "RUNNING"
        assert run.log_sample(sample_id="q_1", value=0.6, judged="correct", metric="accuracy") == 2
        assert run.revision_open is True
        run.finish()
        assert run.revision_open is False

    def test_finish_records_carry_the_completion_marker(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        finishes = [r for r in run._queue.pending() if r.kind == "finish"]
        assert finishes[0].payload["complete"] is True

    def test_finish_closes_the_open_revision_instead_of_opening_another(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        revision = run.current_revision
        run.finish()
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == revision
        assert finish.payload["complete"] is True
        assert run.revision_open is False

    def test_revisions_never_regress_across_restart(self, tmp_path):
        first = self._run(tmp_path)
        first.finish()  # revision 1（零样本 FAILED 也占一个修订），已封
        first.flush()
        same = EvalRun(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            eval_id=first.eval_id,
            transport=RecordingTransport(),
        )
        assert same.log_sample(sample_id="q_1", value=0.6, judged="correct") == 2


class TestCompletedRevisionIsClosed:
    """验收项（Cindy 第 5 条，House 会回 409）：已封口修订之后来的样本必须进更高的修订。

    SDK 不能"先发再被拒"——那会把一次 409 变成用户可见的失败。这里用队列内容做不变量断言：
    任何 sample 记录的修订号，都不能是已经带 finish 的修订。
    """

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_no_sample_shares_a_revision_with_a_finished_revision(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()  # 封修订 1
        run.reopen_revision()
        run.log_sample(sample_id="q_2", value=0.5, judged="incorrect")  # 必须落在修订 2
        run.finish()  # 封修订 2

        records = run._queue.pending()
        assert any(r.kind == "sample" for r in records)
        # 不变量：在队列顺序里，任何 sample 都不能排在同修订的 finish 之后。
        finished_seen: set[int] = set()
        for record in records:
            if record.kind == "finish" and record.payload.get("complete"):
                finished_seen.add(record.revision)
            elif record.kind == "sample":
                assert record.revision not in finished_seen, (
                    f"sample enqueued after its revision {record.revision} was finished"
                )

    def test_sample_after_reopen_gets_a_strictly_higher_revision(self, tmp_path):
        run = self._run(tmp_path)
        first = run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        assert run.reopen_revision() == first + 1
        sample_revision = run.log_sample(sample_id="q_2", value=0.5, judged="correct")
        assert sample_revision > first

    def test_resume_with_same_eval_id_continues_at_a_higher_revision(self, tmp_path):
        first = self._run(tmp_path)
        assert first.log_sample(sample_id="q_1", value=0.5, judged="correct") == 1
        first.finish()
        first.flush()
        resumed = EvalRun(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            eval_id=first.eval_id,
            transport=RecordingTransport(),
        )
        assert resumed.state == "RUNNING"
        assert resumed.log_sample(sample_id="q_2", value=0.5, judged="incorrect") == 2


class TestServerRejections:
    """三种 409 的处置完全不同，client 必须能区分而不是一律重试。

    对应 House/路由约定的 `STALE_REVISION` / `REVISION_CLOSED` / `DIGEST_MISMATCH`。
    """

    def _run(self, tmp_path, transport):
        return EvalRun(
            run_id="run-1",
            step=1000,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=transport,
        )

    def test_stale_revision_requires_resync_not_retry(self, tmp_path):
        from swanlab.sdk.internal.core_python.eval import EvalErrorCode, EvalServerRejection

        class Stale(RecordingTransport):
            def create(self, payload):
                raise EvalServerRejection(EvalErrorCode.STALE_REVISION, server_revision=7)

        run = self._run(tmp_path, Stale())
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.STALE_REVISION
        assert run.pending == 1  # 记录保留
        # 重同步后重放同一条就能过
        assert run.resync_revision(7) == 7
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct") == 8

    def test_resync_refuses_to_move_the_watermark_backwards(self, tmp_path):
        run = self._run(tmp_path, RecordingTransport())
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        run.reopen_revision()
        run.log_sample(sample_id="q_2", value=0.5, judged="correct")
        with pytest.raises(ValueError, match="behind the local counter"):
            run.resync_revision(1)

    def test_revision_closed_opens_a_higher_revision(self, tmp_path):
        run = self._run(tmp_path, RecordingTransport())
        first = run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        assert run.revision_open is False
        assert run.reopen_revision() == first + 1

    def test_digest_mismatch_is_terminal(self, tmp_path):
        from swanlab.sdk.internal.core_python.eval import EvalErrorCode, EvalServerRejection

        class Mismatch(RecordingTransport):
            def create(self, payload):
                raise EvalServerRejection(EvalErrorCode.DIGEST_MISMATCH)

        run = self._run(tmp_path, Mismatch())
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.DIGEST_MISMATCH
        assert excinfo.value.retryable is False
        assert run.pending == 1  # 记录仍在，但重试没有意义——由调用方决定是否放弃

    def test_network_error_is_still_retryable_and_quiet(self, tmp_path):
        class Offline(RecordingTransport):
            def create(self, payload):
                raise ConnectionError("offline")

        run = self._run(tmp_path, Offline())
        assert run.flush() == 0  # 网络错误不算失败，记录保留
        assert run.pending == 1


class TestRevisionClosedRecovery:
    """REVISION_CLOSED 之后同一句柄开更高修订：旧修订的待发记录不能重放或挡住新修订。"""

    class _ClosedServer(RecordingTransport):
        def __init__(self, closed_revisions):
            super().__init__()
            self.closed_revisions = set(closed_revisions)

        def log_sample(self, payload):  # noqa: ANN001, D102
            self._record("log_sample", payload)
            if payload.get("revision") in self.closed_revisions:
                raise EvalServerRejection(EvalErrorCode.REVISION_CLOSED)

        def finish(self, payload):  # noqa: ANN001, D102
            self._record("finish", payload)
            if payload.get("revision") in self.closed_revisions:
                raise EvalServerRejection(EvalErrorCode.REVISION_CLOSED)

    @staticmethod
    def _call_revisions(transport):
        return [(name, payload.get("revision")) for name, payload in transport.calls]

    def _run(self, tmp_path, transport, **kw):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=transport,
            **kw,
        )

    def test_reopen_same_handle_flushes_only_the_new_revision(self, tmp_path):
        transport = self._ClosedServer({1})
        run = self._run(tmp_path, transport)
        assert run.log_sample(sample_id="q_late", value=0.5, judged="correct") == 1
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.REVISION_CLOSED
        assert run.pending == 0
        assert run.closed_dropped == 1
        assert run.reopen_revision() == 2
        assert run.log_sample(sample_id="q_late", value=0.7, judged="correct") == 2
        run.finish()
        transport.calls.clear()
        assert run.flush() == 2
        assert self._call_revisions(transport) == [("log_sample", 2), ("finish", 2)]
        assert run.state == "FINISHED"
        assert run.pending == 0
        assert run.closed_dropped == 1

    def test_closed_revision_drops_all_pending_records_of_that_revision(self, tmp_path):
        transport = self._ClosedServer({1})
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q1", value=0.5, judged="correct")
        run.log_sample(sample_id="q2", value=0.5, judged="correct")
        run.finish()
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.REVISION_CLOSED
        assert run.pending == 0
        assert run.closed_dropped == 3
        assert run.reopen_revision() == 2
        assert run.log_sample(sample_id="q1", value=0.6, judged="correct") == 2

    def test_records_queued_after_rejection_are_dropped_on_reopen(self, tmp_path):
        transport = self._ClosedServer({1})
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q1", value=0.5, judged="correct")
        with pytest.raises(EvalServerRejection):
            run.flush()
        run.log_sample(sample_id="q2", value=0.5, judged="correct")
        assert run.pending == 1
        assert run.reopen_revision() == 2
        assert run.pending == 0
        assert run.closed_dropped == 2
        transport.calls.clear()
        run.log_sample(sample_id="q2", value=0.7, judged="correct")
        run.finish()
        assert run.flush() == 2
        assert self._call_revisions(transport) == [("log_sample", 2), ("finish", 2)]

    def test_create_record_is_kept_while_closed_revision_records_are_dropped(self, tmp_path):
        transport = self._ClosedServer({1})
        run = self._run(tmp_path, transport)
        run._revisions.adopt(1)
        run._closed_revisions.add(1)
        run._queue.enqueue(
            "sample",
            1,
            {
                "sample_id": "q_old",
                "metric": "accuracy",
                "value": 1.0,
                "judged": "correct",
                "output": None,
                "reason": None,
                "project_id": None,
                "dataset_version_id": None,
            },
        )
        assert run.reopen_revision() == 2
        assert run.closed_dropped == 1
        assert [r.kind for r in run._queue.pending()] == ["create"]

    def test_rebuilt_handle_does_not_replay_the_closed_revision(self, tmp_path):
        transport = self._ClosedServer({1})
        first = self._run(tmp_path, transport)
        first.log_sample(sample_id="q_late", value=0.5, judged="correct")
        with pytest.raises(EvalServerRejection):
            first.flush()
        assert first.pending == 0
        assert first.closed_dropped == 1

        restarted = self._run(tmp_path, transport, eval_id=first.eval_id)
        assert restarted.pending == 0
        assert restarted.log_sample(sample_id="q_after", value=1.0, judged="correct") == 2
        restarted.finish()
        transport.calls.clear()
        assert restarted.flush() == 2
        assert self._call_revisions(transport) == [("log_sample", 2), ("finish", 2)]
        assert restarted.state == "FINISHED"

    def test_unconfirmed_local_finish_is_still_replayed_after_reopen(self, tmp_path):
        transport = RecordingTransport()
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q1", value=0.5, judged="correct")
        run.finish()
        assert run.reopen_revision() == 2
        run.log_sample(sample_id="q2", value=0.7, judged="correct")
        run.finish()
        assert run.closed_dropped == 0
        assert run.flush() == 5
        assert [name for name, _ in transport.calls] == [
            "create",
            "log_sample",
            "finish",
            "log_sample",
            "finish",
        ]
        assert run.state == "FINISHED"


class TestMetricAndScoringRuleRefs:
    """两个引用字段：`metric` 必须已是规范 Series key，`scoring_rule` 形如 name@version。"""

    def test_metric_accepts_canonical_key(self):
        from swanlab.sdk.internal.core_python.eval.refs import ensure_metric_id

        assert ensure_metric_id("accuracy") == "accuracy"
        assert ensure_metric_id("eval/accuracy") == "eval/accuracy"

    def test_metric_rejects_non_canonical_instead_of_rewriting(self):
        from swanlab.sdk.internal.core_python.eval.refs import ensure_metric_id

        with pytest.raises(ValueError, match="not a canonical Series key"):
            ensure_metric_id(" accuracy ")
        with pytest.raises(ValueError, match="must not be empty"):
            ensure_metric_id("")

    def test_metric_over_128_bytes_rejected(self):
        from swanlab.sdk.internal.core_python.eval.refs import ensure_metric_id

        with pytest.raises(ValueError, match="limit is 128"):
            ensure_metric_id("a" * 129)

    @pytest.mark.parametrize("value", ["exact_match@v1", "llm_judge@2026-12-08"])
    def test_scoring_rule_accepts_name_at_version(self, value):
        from swanlab.sdk.internal.core_python.eval.refs import ensure_scoring_rule_ref

        assert ensure_scoring_rule_ref(value) == value

    @pytest.mark.parametrize("value", ["exact_match", "@v1", "name@", "a b@v1", ""])
    def test_scoring_rule_rejects_bad_shapes(self, value):
        from swanlab.sdk.internal.core_python.eval.refs import ensure_scoring_rule_ref

        with pytest.raises(ValueError):
            ensure_scoring_rule_ref(value)

    def test_declared_total_samples_is_forwarded_to_create(self, tmp_path):
        run = EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            total_samples=100,
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )
        create = [r for r in run._queue.pending() if r.kind == "create"][0]
        assert create.payload["total_samples"] == 100

    def test_no_declared_total_is_omitted_from_create(self, tmp_path):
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
        create = [r for r in run._queue.pending() if r.kind == "create"][0]
        assert create.payload["total_samples"] is None


class TestTruncatedQueueFile:
    """评审接受的隐患：写队列文件时被杀，可能留下半行。

    `_rewrite` 现在在 rename 之前 fsync（与 enqueue 一致）；读取侧再容忍"最后一行被截断"，
    因为那是没写完的记录、从未被 ack，重放时会重新产生。中间行损坏仍然抛错。
    """

    def _queue(self, tmp_path):
        return EvalQueue(tmp_path, "3" * 32)

    def test_truncated_last_line_is_ignored(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 1, {"a": 2})
        path = queue.path
        text = path.read_text()
        path.write_text(text[: -len('{"kind":"sample","eval_id":"' + "3" * 32 + '","revision":1')])  # 半行
        assert [r.revision for r in queue.pending()] == [0]

    def test_last_line_without_newline_but_valid_is_kept(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        path = queue.path
        path.write_text(path.read_text().rstrip("\n"))
        assert [r.revision for r in queue.pending()] == [0]

    def test_corrupt_middle_line_still_raises(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 1, {"a": 2})
        path = queue.path
        lines = path.read_text().splitlines()
        lines[0] = "{not json"
        path.write_text("\n".join(lines) + "\n")
        with pytest.raises(json.JSONDecodeError):
            queue.pending()


class TestQueueTailRepair:
    """崩溃留下的尾行必须在下一次入队前修好，否则新记录会接在残行后面把整个队列变成坏 JSON。"""

    def _queue(self, tmp_path):
        return EvalQueue(tmp_path, "5" * 32)

    def test_truncated_tail_is_dropped_before_the_next_enqueue(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 1, {"a": 2})
        raw = queue.path.read_bytes()
        queue.path.write_bytes(raw[:-5])  # 最后一行被截断，且没有换行
        assert [r.revision for r in queue.pending()] == [0]

        queue.enqueue("sample", 2, {"a": 3})
        assert [(r.kind, r.revision) for r in queue.pending()] == [("create", 0), ("sample", 2)]

    def test_valid_tail_without_newline_is_fenced_before_the_next_enqueue(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 1, {"a": 2})
        queue.path.write_bytes(queue.path.read_bytes().rstrip(b"\n"))
        assert [r.revision for r in queue.pending()] == [0, 1]

        queue.enqueue("sample", 2, {"a": 3})
        assert [r.revision for r in queue.pending()] == [0, 1, 2]

    def test_truncated_multibyte_utf8_tail_is_tolerated_and_repaired(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.enqueue("create", 0, {"a": 1})
        queue.enqueue("sample", 1, {"output": "中文输出"})
        raw = queue.path.read_bytes()
        cut = raw.rindex("中".encode("utf-8")) + 1  # 截在多字节字符中间
        queue.path.write_bytes(raw[:cut])
        assert [r.revision for r in queue.pending()] == [0]

        queue.enqueue("sample", 2, {"a": 2})
        assert [r.revision for r in queue.pending()] == [0, 2]


class TestQueueStrictJson:
    """NaN/Infinity 不是标准 JSON，写进队列后 requests 序列化会抛错、被 flush 当成网络失败吞掉。"""

    def _queue(self, tmp_path):
        return EvalQueue(tmp_path, "6" * 32)

    def test_non_finite_payload_is_rejected_before_writing(self, tmp_path):
        queue = self._queue(tmp_path)
        with pytest.raises(ValueError):
            queue.enqueue("sample", 1, {"value": float("nan")})
        with pytest.raises(ValueError):
            queue.enqueue("sample", 1, {"value": float("inf")})
        assert not queue.path.exists()
        assert queue.pending() == []

    def test_non_finite_constant_in_an_existing_queue_file_is_reported(self, tmp_path):
        queue = self._queue(tmp_path)
        queue.path.write_text(
            '{"kind":"sample","eval_id":"' + "6" * 32 + '","revision":1,"value":NaN}\n', encoding="utf-8"
        )
        with pytest.raises(ValueError, match="non-finite"):
            queue.pending()


class TestSampleShapeRules:
    """两种对称坏形必须在 SDK 侧就被拒绝（Server 侧再拒一次，House 侧统计历史坏形）。"""

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_correct_and_incorrect_require_a_value(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="requires a value"):
            run.log_sample(sample_id="q_1", judged="correct")
        with pytest.raises(ValueError, match="requires a value"):
            run.log_sample(sample_id="q_2", judged="incorrect")

    def test_unjudged_requires_a_value(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="report a value"):
            run.log_sample(sample_id="q_1")

    def test_failed_must_not_carry_a_value(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="must not carry a value"):
            run.log_sample(sample_id="q_1", value=0.42, judged="failed")

    def test_failed_without_value_is_accepted(self, tmp_path):
        run = self._run(tmp_path)
        assert run.log_sample(sample_id="q_1", judged="failed") == 1

    def test_unjudged_with_value_is_accepted(self, tmp_path):
        run = self._run(tmp_path)
        assert run.log_sample(sample_id="q_1", value=0.6) == 1

    def test_rejects_unknown_judged_value(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="judged must be one of"):
            run.log_sample(sample_id="q_1", value=0.5, judged="maybe")

    def test_rejects_non_numeric_value(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(TypeError, match="value must be a number"):
            run.log_sample(sample_id="q_1", value="0.5")  # type: ignore[arg-type]

    @pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
    def test_rejects_non_finite_value_before_queueing(self, tmp_path, bad):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="finite"):
            run.log_sample(sample_id="q_1", value=bad, judged="correct")
        # 只留下初始 create；坏样本没有入队，也没有占用 sample_id
        assert [r.kind for r in run._queue.pending()] == ["create"]
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct") == 1


class TestStaleRevisionRecovery:
    """`STALE_REVISION` 之后重放同一条会原地循环，所以默认丢弃过期记录并计数。"""

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_resync_drops_records_below_the_server_watermark(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")  # revision 1
        run.finish()  # 封修订 1
        run.reopen_revision()  # revision 2
        run.log_sample(sample_id="q_2", value=0.5, judged="correct")
        assert len([r for r in run._queue.pending() if r.kind == "sample"]) == 2

        new_watermark = run.resync_revision(7)

        assert new_watermark == 7
        assert run.stale_dropped == 3  # 两条样本 + 一次 finish 都低于新水位
        # create 保留（它是幂等创建，不是过期数据）；过期的写记录被丢弃
        assert [r.kind for r in run._queue.pending()] == ["create"]

    def test_next_revision_is_above_the_adopted_watermark(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.resync_revision(7)
        assert run.log_sample(sample_id="q_2", value=0.5, judged="correct") == 8

    def test_finish_after_resync_does_not_reuse_the_adopted_revision(self, tmp_path):
        run = self._run(tmp_path)
        run.resync_revision(7)
        run.finish()
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == 8

    def test_can_keep_records_for_diagnosis(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.resync_revision(7, drop_stale=False)
        assert run.stale_dropped == 0
        assert len([r for r in run._queue.pending() if r.kind == "sample"]) == 1

    def test_resync_drops_staged_media_of_stale_samples(self, tmp_path):
        """被 STALE_REVISION 清掉的样本记录也要释放暂存媒体（与 _drop_closed_revisions 一致）。"""
        import struct

        png = (
            b"\x89PNG\r\n\x1a\n"
            + struct.pack(">I", 13)
            + b"IHDR"
            + struct.pack(">IIBBBBB", 32, 16, 8, 2, 0, 0, 0)
            + b"\x00\x00\x00\x00"
        )
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", media={"input": [png]})
        staged = list((tmp_path / "media" / run.eval_id).glob("*"))
        assert len(staged) == 1

        run.resync_revision(2)

        assert list((tmp_path / "media" / run.eval_id).glob("*")) == []
        # 新修订可以重新上报同一题
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct") == 3


class TestFinishRevisionIsNeverBehind:
    """三个写端点共享同一个水位：finish 的 revision 必须 ≥ 已发过的最大值，否则 409。"""

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_finish_is_never_below_the_largest_revision_sent(self, tmp_path):
        """服务端的规则是 `>=`（同号重发 finish 幂等），不是 `>`，所以 finish 复用当前修订是合法的；
        而"样本先于封口"由队列顺序保证（同修订内按写入顺序重放）。"""
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")  # 修订 1
        run.finish()
        records = run._queue.pending()
        finish = [r for r in records if r.kind == "finish"][0]
        assert finish.revision >= max(r.revision for r in records if r.kind != "finish")
        # 同一修订内：样本必须排在封口之前，否则 House 会先封口再收样本
        same_rev = [r for r in records if r.revision == finish.revision]
        assert [r.kind for r in same_rev][-1] == "finish"

    def test_finish_right_after_samples_seals_that_same_revision(self, tmp_path):
        """与 `==` 幂等规则一致：封的是承载数据的那个修订，不是新号。

        另开新号会让"样本在修订 N、封口标记 N+1 已完成"，House 读侧按最新已完成修订取样本就会取空。
        """
        run = self._run(tmp_path)
        data_revision = run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == data_revision


class TestFreeTextLimitRejectsInsteadOfTruncating:
    """超长 output/reason 在调用点拒绝（OUTPUT_TOO_LONG），不静默截断。

    截断版进库后"短了但看着正常"，日后再补完整版会变成同一修订两行；调用方应当自己决定
    缩短、截断还是不含。
    """

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_output_over_the_limit_is_rejected(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="OUTPUT_TOO_LONG"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="x" * 4097)

    def test_reason_over_the_limit_is_rejected(self, tmp_path):
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="OUTPUT_TOO_LONG"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", reason="y" * 4097)

    def test_exactly_at_the_limit_is_accepted(self, tmp_path):
        run = self._run(tmp_path)
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="x" * 4096) == 1

    def test_limit_is_utf8_bytes_like_house(self, tmp_path):
        """House 的 tooLong 按 Go len(string)=UTF-8 字节数限制 4096；SDK 必须在本地同口径拒绝。"""
        run = self._run(tmp_path)
        with pytest.raises(ValueError, match="UTF-8 bytes"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="测" * 4096)
        assert [r.kind for r in run._queue.pending()] == ["create"]  # 没有入队
        # 1365 个汉字 = 4095 字节（恰好在上限内）；1366 个 = 4098 字节（超限）
        assert run.log_sample(sample_id="q_2", value=0.5, judged="correct", output="测" * 1365) == 1
        with pytest.raises(ValueError, match="OUTPUT_TOO_LONG"):
            run.log_sample(sample_id="q_3", value=0.5, judged="correct", reason="测" * 1366)


class TestFinishSealsTheRevisionCarryingTheData:
    """封口必须标记**承载数据的那个修订**，不能另开一个。

    House 的读侧只认"最新已完成修订"，若样本写在修订 1、封口标记修订 2 已完成，
    读侧按 2 去取样本会取到空——summary 永远是 `[]`（2026-12-08 实测定位）。
    """

    def _run(self, tmp_path):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=RecordingTransport(),
        )

    def test_finish_after_samples_marks_the_same_revision(self, tmp_path):
        run = self._run(tmp_path)
        data_revision = run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == data_revision

    def test_finish_after_reopen_marks_the_new_revision(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        run.finish()
        assert run.reopen_revision() == 2
        new_revision = run.log_sample(sample_id="q_1", value=0.6, judged="correct")
        run.finish()
        finishes = [r for r in run._queue.pending() if r.kind == "finish"]
        assert [r.revision for r in finishes] == [1, 2]
        assert finishes[-1].revision == new_revision

    def test_finish_after_open_samples_marks_that_revision(self, tmp_path):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        sample_revision = run.current_revision
        run.finish()
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == sample_revision

    def test_no_revision_used_yet_still_opens_one(self, tmp_path):
        run = self._run(tmp_path)
        run.finish()  # 没有任何上报，也要有一个可封口的修订
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == 1


class TestMultiMetric:
    """一次评估声明多个指标：修订仍是 eval 级，多指标只是同一修订里 metric 不同的行。"""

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

    def test_metrics_list_declares_the_set_and_first_is_default(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        assert run.metrics == ("accuracy", "f1")
        assert run.metric == "accuracy"
        create = [r for r in run._queue.pending() if r.kind == "create"][0]
        assert create.payload["metrics"] == ["accuracy", "f1"]

    def test_log_sample_can_target_any_declared_metric(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy")
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="f1")
        recs = run._queue.pending()
        assert [r.payload["metric"] for r in recs if r.kind == "sample"] == ["accuracy", "f1"]

    def test_undeclared_metric_is_rejected(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy"], primary="accuracy")
        with pytest.raises(ValueError, match="was not declared"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="f1")

    def test_metric_and_metrics_are_mutually_exclusive(self, tmp_path):
        with pytest.raises(ValueError, match="not both"):
            self._run(tmp_path, metric="accuracy", metrics=["accuracy"], primary="accuracy")

    def test_one_of_them_is_required(self, tmp_path):
        with pytest.raises(ValueError, match="required"):
            self._run(tmp_path)

    def test_duplicate_metrics_are_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="duplicates"):
            self._run(tmp_path, metrics=["accuracy", "accuracy"], primary="accuracy")

    def test_revision_stays_eval_level_across_metrics(self, tmp_path):
        """A 定案：两个指标的上报落在同一个修订里，不是各开一个。"""
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        rev_a = run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy")
        rev_b = run.log_sample(sample_id="q_2", value=0.5, judged="correct", metric="f1")
        assert rev_a == rev_b


class TestPrimaryMetricIsExplicit:
    """主指标是显式字段（`primary=`），不是位置约定。

    多指标时必须给、且必须是成员；单指标可省。`log_sample()` 不指定 metric 时记到主指标。
    """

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

    def test_explicit_primary_is_the_default_target(self, tmp_path):
        run = self._run(tmp_path, metrics=["f1", "accuracy"], primary="accuracy")
        assert run.primary == "accuracy"
        assert run.metric == "accuracy"  # 默认上报目标 = 主指标（与数组顺序无关）
        create = [r for r in run._queue.pending() if r.kind == "create"][0]
        assert create.payload["primary_metric"] == "accuracy"

    def test_multi_metric_without_primary_is_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="primary= is required"):
            self._run(tmp_path, metrics=["accuracy", "f1"])

    def test_primary_must_be_declared(self, tmp_path):
        with pytest.raises(ValueError, match="not among the declared"):
            self._run(tmp_path, metrics=["accuracy", "f1"], primary="recall")

    def test_single_metric_needs_no_primary(self, tmp_path):
        run = self._run(tmp_path, metric="accuracy")
        assert run.primary == "accuracy"

    def test_default_report_goes_to_the_primary_not_the_first(self, tmp_path):
        run = self._run(tmp_path, metrics=["f1", "accuracy"], primary="accuracy")
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")  # 不给 metric
        sample = [r for r in run._queue.pending() if r.kind == "sample"][0]
        assert sample.payload["metric"] == "accuracy"  # 主指标，不是数组第一个


class TestSampleIdentityIncludesMetric:
    """同一样本可以对多个指标各上报一次；去重键必须是 (metric, sample_id)。

    服务端的批次去重也是按 (sampleId, metric)：同一批里 (s1, accuracy) 与 (s1, f1)
    是两行合法数据。SDK 若只用 sample_id 去重，会把这种合法上报误判成重复。
    """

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

    def test_same_sample_can_be_reported_for_two_metrics(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy")
        run.log_sample(sample_id="q_1", value=0.7, judged="incorrect", metric="f1")
        samples = [r for r in run._queue.pending() if r.kind == "sample"]
        assert [(r.payload["metric"], r.payload["sample_id"]) for r in samples] == [
            ("accuracy", "q_1"),
            ("f1", "q_1"),
        ]

    def test_same_sample_same_metric_is_still_rejected(self, tmp_path):
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy")
        with pytest.raises(ValueError, match="for metric 'accuracy'"):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy")

    def test_same_sample_can_be_rewritten_in_a_higher_revision(self, tmp_path):
        """House 的修订/继承按格语义：rev 2 重写同一个 (sample, metric) 是合法的新记录。"""
        run = self._run(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct", metric="accuracy") == 1
        run.finish()
        assert run.reopen_revision() == 2
        assert run.log_sample(sample_id="q_1", value=0.9, judged="correct", metric="accuracy") == 2
        samples = [r for r in run._queue.pending() if r.kind == "sample"]
        assert [(r.revision, r.payload["sample_id"], r.payload["value"]) for r in samples] == [
            (1, "q_1", 0.5),
            (2, "q_1", 0.9),
        ]


class TestLegacyQueueBackfill:
    """旧（单指标）队列在续传时的 (metric, sample_id) 回填。

    更早版本写下的逐题记录没有 `metric` 字段——那时一个评测只声明一个指标，指标记在创建信封上。
    续传时若直接跳过这些记录，查重就在本地被悄悄关掉：恢复后重报同一指标、同一样本会再次入队，
    到服务端才撞上同一行键，而那里的报错只会指向批次。
    """

    EVAL_ID = "a" * 32

    def _write_queue(self, tmp_path: Any, records: list[dict[str, Any]]) -> Any:
        path = tmp_path / "queue" / f"{self.EVAL_ID}.jsonl"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("".join(json.dumps(record, ensure_ascii=False) + "\n" for record in records))
        return path

    def _legacy_create(self, metric: str = "accuracy") -> dict[str, Any]:
        return {
            "kind": "create",
            "eval_id": self.EVAL_ID,
            "revision": 0,
            "run_id": "run-1",
            "step": 0,
            "dataset": "mnist",
            "dataset_version": "v2",
            "scoring_rule": "exact_match@v1",
            "metric": metric,
            "checkpoint": None,
            "total_samples": None,
        }

    def _legacy_sample(self, sample_id: str) -> dict[str, Any]:
        return {
            "kind": "sample",
            "eval_id": self.EVAL_ID,
            "revision": 1,
            "sample_id": sample_id,
            "value": 0.5,
            "judged": "correct",
            "output": None,
            "reason": None,
        }

    def _resume(self, tmp_path: Any, **kwargs: Any) -> EvalRun:
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            eval_id=self.EVAL_ID,
            state_dir=tmp_path,
            transport=RecordingTransport(),
            **kwargs,
        )

    def test_metric_is_recovered_from_the_creation_envelope(self, tmp_path):
        self._write_queue(tmp_path, [self._legacy_create("accuracy"), self._legacy_sample("q_1")])
        run = self._resume(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        # 原指标重报仍被拦下：回填把 (accuracy, q_1) 放回了查重集合
        with pytest.raises(ValueError, match=r"duplicate sample_id 'q_1' for metric 'accuracy'"):
            run.log_sample(sample_id="q_1", value=0.2, judged="correct")
        # 另一个合法指标的 q_1 可以入队：那是同一道题的另一次判分
        run.log_sample(sample_id="q_1", value=0.9, judged="correct", metric="f1")

    def test_envelope_gone_falls_back_to_the_single_declared_metric(self, tmp_path):
        # 创建已被确认、信封出队：旧协议只可能声明一个指标，续传声明的单指标就是它
        self._write_queue(tmp_path, [self._legacy_sample("q_1")])
        run = self._resume(tmp_path, metric="accuracy")
        with pytest.raises(ValueError, match="duplicate sample_id"):
            run.log_sample(sample_id="q_1", value=0.2, judged="correct")

    def test_refuses_to_guess_when_the_metric_is_ambiguous(self, tmp_path):
        self._write_queue(tmp_path, [self._legacy_sample("q_1")])
        with pytest.raises(ValueError, match="cannot be recovered"):
            self._resume(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")

    def test_records_carrying_their_own_metric_use_it(self, tmp_path):
        create = self._legacy_create("accuracy")
        create["metrics"] = ["accuracy", "f1"]
        create["primary_metric"] = "accuracy"
        sample = self._legacy_sample("q_1")
        sample["metric"] = "f1"
        self._write_queue(tmp_path, [create, sample])
        run = self._resume(tmp_path, metrics=["accuracy", "f1"], primary="accuracy")
        with pytest.raises(ValueError, match="for metric 'f1'"):
            run.log_sample(sample_id="q_1", value=0.2, judged="correct", metric="f1")
        run.log_sample(sample_id="q_1", value=0.2, judged="correct", metric="accuracy")


class TestRejectedSealDoesNotBlockTheQueue:
    """被"缺指标"拒绝的封口记录必须出队，且补报要回到**同一个**修订。

    两条都是队列形状的事实，不是偏好：
    - 那条 finish 记录内容不变，重放多少次都是同一个 400——留在队首会把它后面的记录
      （正是用来补 f1 的那条）全部挡死；
    - 如果补报开到新修订，新修订只带着 f1，照样封不上；只有回到原修订补报，那个修订才可能完整。
    """

    class _Transport:
        def __init__(self) -> None:
            self.finish_revisions: list[int] = []
            self.samples: list[tuple[int, str]] = []

        def create(self, payload):  # noqa: ANN001, D102
            return None

        def log_sample(self, payload):  # noqa: ANN001, D102
            self.samples.append((payload["revision"], payload["metric"]))

        def finish(self, payload):  # noqa: ANN001, D102
            self.finish_revisions.append(payload["revision"])
            if len(self.finish_revisions) == 1:
                raise EvalServerRejection(EvalErrorCode.METRIC_NOT_REPORTED, missing_metrics=["f1"])

    def _run(self, tmp_path, transport):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metrics=["accuracy", "f1"],
            primary="accuracy",
            state_dir=tmp_path,
            transport=transport,
        )

    def test_rejected_finish_leaves_the_queue_and_the_revision_stays_open(self, tmp_path):
        transport = self._Transport()
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q_1", metric="accuracy", value=0.5, judged="correct")
        run.finish()

        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.METRIC_NOT_REPORTED
        # 拒绝的那条出队，其余已确认的也早已出队
        assert [r.kind for r in run._queue.pending()] == []
        assert run.current_revision == 1
        assert run.revision_open is True  # 补报要落回这个修订
        assert run.state == "RUNNING"  # 服务端没封上，本地状态不能停在 FINISHED

    def test_reported_metric_rejoins_the_same_revision_and_seals_it(self, tmp_path):
        transport = self._Transport()
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q_1", metric="accuracy", value=0.5, judged="correct")
        run.finish()
        with pytest.raises(EvalServerRejection):
            run.flush()

        # 补报 f1：修订号必须仍是 1，不是 2
        assert run.log_sample(sample_id="q_1", metric="f1", value=0.6, judged="correct") == 1
        run.finish()
        assert run.flush() == 2  # 补报的 f1 + 新的 finish
        assert transport.finish_revisions == [1, 1]
        assert transport.samples == [(1, "accuracy"), (1, "f1")]
        assert run.pending == 0

    def test_revision_has_no_samples_reopens_the_same_revision(self, tmp_path):
        class _EmptySeal:
            def __init__(self) -> None:
                self.finish_revisions: list[int] = []
                self.samples: list[tuple[int, str]] = []

            def create(self, payload):  # noqa: ANN001, D102
                return None

            def log_sample(self, payload):  # noqa: ANN001, D102
                self.samples.append((payload["revision"], payload["metric"]))

            def finish(self, payload):  # noqa: ANN001, D102
                self.finish_revisions.append(payload["revision"])
                if len(self.finish_revisions) == 1:
                    raise EvalServerRejection(EvalErrorCode.REVISION_HAS_NO_SAMPLES, latest_sample_revision=0)

        transport = _EmptySeal()
        run = self._run(tmp_path, transport)
        run.finish()  # 零样本封口 → House 400
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.REVISION_HAS_NO_SAMPLES
        assert run.pending == 0
        assert run.state == "RUNNING"
        assert run.revision_open is True
        # 补一个样本必须落回同一个修订 1，再封
        assert run.log_sample(sample_id="q_1", metric="f1", value=0.6, judged="correct") == 1
        run.finish()
        assert run.flush() == 2
        assert transport.finish_revisions == [1, 1]


class TestServerTerminalStateWins:
    """服务端对终态的回答是事实：本地状态要照它校正，迟到拒绝不能反过来改当前修订。"""

    class _Conflict:
        def __init__(self, current_status: str) -> None:
            self.current_status = current_status
            self.requested: list[str] = []

        def create(self, payload):  # noqa: ANN001, D102
            return None

        def log_sample(self, payload):  # noqa: ANN001, D102
            return None

        def finish(self, payload):  # noqa: ANN001, D102
            self.requested.append(payload["status"])
            raise EvalServerRejection(
                EvalErrorCode.TERMINAL_STATE_CONFLICT,
                current_status=self.current_status,
                requested_status=payload["status"],
            )

    class _LateMissingMetric:
        def create(self, payload):  # noqa: ANN001, D102
            return None

        def log_sample(self, payload):  # noqa: ANN001, D102
            return None

        def finish(self, payload):  # noqa: ANN001, D102
            raise EvalServerRejection(EvalErrorCode.METRIC_NOT_REPORTED, missing_metrics=["f1"])

    def _run(self, tmp_path, transport):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metrics=["accuracy", "f1"],
            primary="accuracy",
            state_dir=tmp_path,
            transport=transport,
        )

    def test_conflict_adopts_the_server_status_instead_of_the_local_one(self, tmp_path):
        transport = self._Conflict(current_status="FINISHED")
        run = self._run(tmp_path, transport)
        run.finish(status="FAILED")  # 本地先记成 FAILED
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        # 服务端说这个修订是 FINISHED：本地必须与它一致，而不是继续显示 FAILED
        assert excinfo.value.current_status == "FINISHED"
        assert run.state == "FINISHED"
        assert run.revision_open is False
        assert run.pending == 0  # 这条记录永远不可能成功，出队

    def test_a_late_rejection_from_an_older_revision_does_not_touch_the_current_state(self, tmp_path):
        run = self._run(tmp_path, self._LateMissingMetric())
        # 造一条属于修订 1 的迟到 finish，而本地已经推进到修订 2、并按 2 封好了
        run._queue.enqueue("finish", 1, {"status": "FINISHED", "complete": True})
        run._revisions.adopt(2)
        run._state = "FINISHED"

        with pytest.raises(EvalServerRejection):
            run.flush()

        assert run.state == "FINISHED"  # 旧修订的拒绝说明不了当前修订
        assert run.revision_open is False


class TestUnknownOutcomeKeepsTheRecord:
    """5xx（结果未知）与 400（确定拒绝）对队列的影响必须相反——同一份本地状态、同一个正文。

    这是"重放永远成功"与"重放永远无效"的分水岭：前者要保留记录并保持本地封口状态，后者要清掉
    那条死记录并把修订重开。只看正文分辨不出来，只有 HTTP 状态能分开。
    """

    class _Reject:
        def __init__(self, rejection: EvalServerRejection) -> None:
            self._rejection = rejection

        def create(self, payload):  # noqa: ANN001, D102
            return None

        def log_sample(self, payload):  # noqa: ANN001, D102
            return None

        def finish(self, payload):  # noqa: ANN001, D102
            raise self._rejection

    def _run(self, tmp_path, transport):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metrics=["accuracy", "f1"],
            primary="accuracy",
            state_dir=tmp_path,
            transport=transport,
        )

    def test_unknown_outcome_keeps_the_finish_record_and_the_local_state(self, tmp_path):
        rejection = EvalServerRejection(EvalErrorCode.OUTCOME_UNKNOWN, message="HTTP 502")
        run = self._run(tmp_path, self._Reject(rejection))
        run.finish()
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN
        # 记录必须留着：它可能已经生效，重放同一条才是对的（封口幂等）
        assert [r.kind for r in run._queue.pending()] == ["finish"]
        assert run.state == "FINISHED"  # 本地封口状态不因为"结果未知"而回退
        assert run.revision_open is False

    def test_definite_rejection_drops_the_record_and_reopens_the_revision(self, tmp_path):
        rejection = EvalServerRejection(EvalErrorCode.METRIC_NOT_REPORTED, missing_metrics=["f1"])
        run = self._run(tmp_path, self._Reject(rejection))
        run.finish()
        with pytest.raises(EvalServerRejection):
            run.flush()
        assert run.pending == 0  # 这条永远不可能成功 → 出队
        assert run.state == "RUNNING"
        assert run.revision_open is True

    def test_a_dead_code_on_an_unexpected_record_kind_keeps_the_record(self, tmp_path):
        """METRIC_NOT_REPORTED 只可能来自 finish。出现在样本上说明对协议理解有偏差——
        那时留住记录、让错误暴露，比凭一个不该出现的码删掉数据要好。"""

        class _SampleRejected:
            def create(self, payload):  # noqa: ANN001, D102
                return None

            def log_sample(self, payload):  # noqa: ANN001, D102
                raise EvalServerRejection(EvalErrorCode.METRIC_NOT_REPORTED, missing_metrics=["f1"])

            def finish(self, payload):  # noqa: ANN001, D102
                return None

        run = self._run(tmp_path, _SampleRejected())
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        with pytest.raises(EvalServerRejection):
            run.flush()
        assert [r.kind for r in run._queue.pending()] == ["sample"]

    def test_a_sample_validation_400_drops_only_that_record(self, tmp_path):
        """样本内容被 House 确定拒绝（如未声明指标）时，该记录出队，不让它挡住后面的补报。"""

        class _BadSample:
            def __init__(self):
                self.calls = 0

            def create(self, payload):  # noqa: ANN001, D102
                return None

            def log_sample(self, payload):  # noqa: ANN001, D102
                self.calls += 1
                if payload["metric"] == "f1":
                    raise EvalServerRejection(EvalErrorCode.METRIC_NOT_DECLARED, undeclared_metrics=["f1"])

            def finish(self, payload):  # noqa: ANN001, D102
                return None

        transport = _BadSample()
        run = self._run(tmp_path, transport)
        run.log_sample(sample_id="q_1", metric="accuracy", value=0.5, judged="correct")
        run.log_sample(sample_id="q_2", metric="f1", value=0.5, judged="correct")
        with pytest.raises(EvalServerRejection) as excinfo:
            run.flush()
        assert excinfo.value.code is EvalErrorCode.METRIC_NOT_DECLARED
        # create 与第一条合法样本已确认出队；坏的 f1 记录被丢弃；后面的记录（如果有）保留
        assert [r.kind for r in run._queue.pending()] == []
        assert transport.calls == 2

    def test_a_dead_sample_rejection_frees_its_id_for_a_corrected_retry(self, tmp_path):
        class _RejectOnce:
            def __init__(self):
                self.calls = 0

            def create(self, payload):  # noqa: ANN001, D102
                return None

            def log_sample(self, payload):  # noqa: ANN001, D102
                self.calls += 1
                if payload.get("output") == "bad":
                    raise EvalServerRejection(EvalErrorCode.INVALID_SAMPLE)

            def finish(self, payload):  # noqa: ANN001, D102
                return None

        run = self._run(tmp_path, _RejectOnce())
        run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="bad")
        with pytest.raises(EvalServerRejection):
            run.flush()
        assert run.log_sample(sample_id="q_1", value=0.5, judged="correct", output="good") == 1


class TestQueuedFinishSurvivesRestart:
    """finish 已入队、进程在确认前退出：重启后本地终态必须与那条记录一致。

    否则对象以 RUNNING 对外（还能写入），而服务端可能已经封口；重放成功后状态也得跟着对上。
    """

    def _run(self, tmp_path, transport=None, **kw):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=transport or RecordingTransport(),
            **kw,
        )

    def test_restart_adopts_the_queued_terminal_status(self, tmp_path):
        first = self._run(tmp_path)
        first.log_sample(sample_id="q_1", value=0.5, judged="correct")
        first.finish()
        # 进程在这里退出：finish 还在队列里，服务端没确认
        assert [r.kind for r in first._queue.pending()] == ["create", "sample", "finish"]

        restarted = self._run(tmp_path, eval_id=first.eval_id)
        assert restarted.state == "FINISHED"
        assert restarted.revision_open is False
        with pytest.raises(RuntimeError, match="already FINISHED"):
            restarted.log_sample(sample_id="q_2", value=0.6, judged="correct")

    def test_replaying_the_queued_finish_keeps_the_state_in_sync(self, tmp_path):
        first = self._run(tmp_path)
        first.log_sample(sample_id="q_1", value=0.5, judged="correct")
        first.finish()
        transport = RecordingTransport()
        restarted = self._run(tmp_path, transport=transport, eval_id=first.eval_id)
        assert restarted.flush() == 3
        assert restarted.state == "FINISHED"  # 重放成功 = 服务端确已封口
        assert [name for name, _ in transport.calls] == ["create", "log_sample", "finish"]

    def test_restart_continues_the_open_revision_when_samples_are_still_queued(self, tmp_path):
        """崩溃时只写了样本、没来得及 finish：续传的新样本落回同一修订，再由 finish 封它。"""
        first = self._run(tmp_path)
        assert first.log_sample(sample_id="q_1", value=0.5, judged="correct") == 1
        # 进程退出：create + sample 仍在队列里，没有 finish
        restarted = self._run(tmp_path, eval_id=first.eval_id)
        assert restarted.state == "RUNNING"
        assert restarted.current_revision == 1
        assert restarted.revision_open is True
        assert restarted.log_sample(sample_id="q_2", value=0.5, judged="incorrect") == 1
        restarted.finish()
        finish = [r for r in restarted._queue.pending() if r.kind == "finish"][0]
        assert finish.revision == 1
        assert restarted.flush() == 4

    def test_older_queued_finish_does_not_hide_a_newer_open_revision(self, tmp_path):
        first = self._run(tmp_path)
        assert first.log_sample(sample_id="q_1", value=0.5, judged="correct") == 1
        first.finish()  # finish 还在队列里，尚未 flush
        assert first.reopen_revision() == 2
        assert first.log_sample(sample_id="q_2", value=0.6, judged="correct") == 2
        # 进程退出：队列里有 rev1 的 finish 和 rev2 的 sample
        restarted = self._run(tmp_path, eval_id=first.eval_id)
        assert restarted.state == "RUNNING"
        assert restarted.current_revision == 2
        assert restarted.revision_open is True
        assert restarted.log_sample(sample_id="q_3", value=0.7, judged="correct") == 2

    def test_failed_finish_can_seal_an_eval_with_no_samples(self, tmp_path):
        run = self._run(tmp_path, transport=RecordingTransport())
        run.finish(status="FAILED")
        finish = [r for r in run._queue.pending() if r.kind == "finish"][0]
        assert finish.payload["status"] == "FAILED"
        assert finish.revision == 1
        run.flush()
        assert run.state == "FAILED"


class TestLocalStateCommitsOnlyAfterEnqueue:
    """入队失败时本地状态不能前进：否则一次失败的写入会变成一次假冲突/假终态。"""

    def _run(self, tmp_path, transport=None):
        return EvalRun(
            run_id="run-1",
            step=1,
            dataset="mnist",
            dataset_version="v2",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            state_dir=tmp_path,
            transport=transport or RecordingTransport(),
        )

    def test_failed_sample_enqueue_does_not_register_the_sample(self, tmp_path, monkeypatch):
        run = self._run(tmp_path)
        real_enqueue = type(run._queue).enqueue

        def boom(self, kind, revision, payload):
            if kind == "sample":
                raise OSError("disk full")
            return real_enqueue(self, kind, revision, payload)

        monkeypatch.setattr(type(run._queue), "enqueue", boom)
        with pytest.raises(OSError):
            run.log_sample(sample_id="q_1", value=0.5, judged="correct")

        monkeypatch.setattr(type(run._queue), "enqueue", real_enqueue)
        # 重试不能被误报成重复
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        assert [r.kind for r in run._queue.pending() if r.kind == "sample"] == ["sample"]

    def test_failed_finish_enqueue_leaves_the_eval_running(self, tmp_path, monkeypatch):
        run = self._run(tmp_path)
        run.log_sample(sample_id="q_1", value=0.5, judged="correct")
        real_enqueue = type(run._queue).enqueue

        def boom(self, kind, revision, payload):
            if kind == "finish":
                raise OSError("disk full")
            return real_enqueue(self, kind, revision, payload)

        monkeypatch.setattr(type(run._queue), "enqueue", boom)
        with pytest.raises(OSError):
            run.finish()
        assert run.state == "RUNNING"  # 服务端永远不会知道的终态不能留在本地

        monkeypatch.setattr(type(run._queue), "enqueue", real_enqueue)
        run.finish()
        assert run.state == "FINISHED"
