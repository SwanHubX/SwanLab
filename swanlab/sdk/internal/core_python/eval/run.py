"""`create_eval()` 返回的对象：本地校验 + 离线队列 + 修订号。

这一层是 PRD 第七节 `EvalRun` 的实现骨架。它刻意**不做**网络调用：所有上报先入队，由
`flush()` 交给传输层（路由定稿前用 :class:`RecordingTransport` 联调）。

状态机与校验，都在本地完成：

- 创建即 ``RUNNING``；``finish()`` 之后不可再上报（``log``/``log_sample`` 抛错）；
- 每次 ``log()`` 分配一个修订号，并要求 ``0 <= correct <= total``；
- ``log_sample()`` 要求 sample_id 合法且在本评测内唯一；
- ``dataset_version`` 必须已归一化，未归一化直接拒绝而不是替调用方改写。
"""

from __future__ import annotations

from typing import Any, Optional

from .errors import EvalServerRejection
from .ids import is_valid_eval_id, new_eval_id
from .queue import EvalQueue
from .refs import ensure_metric_id, ensure_scoring_rule_ref
from .revisions import RevisionCounter
from .samples import SampleRegistry
from .transport import EvalTransport, RecordingTransport
from .versioning import ensure_normalized_version

RUNNING = "RUNNING"
FINISHED = "FINISHED"
FAILED = "FAILED"


class EvalRun:
    """一次评测的本地句柄。"""

    def __init__(
        self,
        *,
        run_id: str,
        step: int,
        dataset: str,
        dataset_version: str,
        scoring_rule: str,
        metric: str,
        checkpoint: Optional[str] = None,
        total_samples: Optional[int] = None,
        eval_id: Optional[str] = None,
        state_dir: Any = None,
        transport: Optional[EvalTransport] = None,
    ) -> None:
        if not isinstance(step, int) or step < 0:
            raise ValueError(f"step must be a non-negative int, got {step!r}")
        if not dataset:
            raise ValueError("dataset must not be empty")
        ensure_metric_id(metric)
        ensure_scoring_rule_ref(scoring_rule)
        if total_samples is not None and (not isinstance(total_samples, int) or total_samples < 0):
            raise ValueError(f"total_samples must be a non-negative int, got {total_samples!r}")

        self.eval_id = eval_id or new_eval_id()
        if not is_valid_eval_id(self.eval_id):
            raise ValueError(
                f"eval_id must match ^[0-9a-f]{{32}}$, got {self.eval_id!r}. "
                "Generate it with swanlab.sdk.internal.core_python.eval.ids.new_eval_id()."
            )

        self.dataset_version = ensure_normalized_version(dataset_version)
        self.dataset = dataset
        self.scoring_rule = scoring_rule
        self.metric = metric
        self.run_id = run_id
        self.step = step
        self.checkpoint = checkpoint
        self.total_samples = total_samples

        self._state: str = RUNNING
        self._samples = SampleRegistry()
        # 修订（revision）是"一次完整摘要的快照"，不是"一条记录"。逐题判分挂到当前修订上，
        # 由一次 log() 收尾；这样 House 侧才能区分"同一修订内的真冲突"与"更高修订的合法重评"。
        self._revision_open: bool = False
        self._current_revision: int = 0
        self._transport: EvalTransport = transport or RecordingTransport()

        import pathlib

        base = pathlib.Path(state_dir) if state_dir is not None else pathlib.Path(".swanlab/eval")
        self._queue = EvalQueue(base / "queue", self.eval_id)
        self._revisions = RevisionCounter(base / "revisions" / f"{self.eval_id}.json", self.eval_id)

        # 续传：把队列里已登记的 sample_id 回填进去。否则重启后同一 sample_id 在本地能过，
        # 到 House 却撞上同一 (evalId, sampleId, metric, revision) 的键。
        for _record in self._queue.pending():
            if _record.kind == "sample":
                _sid = _record.payload.get("sample_id")
                if isinstance(_sid, str):
                    self._samples.adopt(_sid)

        # 复用一个既有评测（同一 evalId 再来一次，例如进程重启后续传）时，不再重复入队 create：
        # 创建在服务端本就幂等，但重复入队会让队列里出现两条 create，且掩盖"这是续传"这件事。
        if not self._queue.pending() and self._revisions.last_revision == 0:
            self._queue.enqueue("create", 0, self._create_payload())

    # ---------------------------------------------------------------- payloads

    def _create_payload(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "step": self.step,
            "dataset": self.dataset,
            "dataset_version": self.dataset_version,
            "scoring_rule": self.scoring_rule,
            "metric": self.metric,
            "checkpoint": self.checkpoint,
            "total_samples": self.total_samples,
        }

    # ---------------------------------------------------------------- actions

    def _ensure_running(self, action: str) -> None:
        if self._state != RUNNING:
            raise RuntimeError(f"cannot {action} an evaluation that is already {self._state}")

    def _open_revision(self) -> int:
        """返回当前修订号；没有打开的修订时分配一个新的。"""
        if not self._revision_open:
            self._current_revision = self._revisions.next()
            self._revision_open = True
        return self._current_revision

    def log(self, *, score: float, correct: Optional[int] = None, total: Optional[int] = None) -> int:
        """上报一次完整摘要，返回本次修订号。

        每次都提交**全部已知范围**的摘要（PRD 第七节），因此 ``correct``/``total`` 必须自洽。
        """
        self._ensure_running("log")
        if not isinstance(score, (int, float)) or isinstance(score, bool):
            raise TypeError(f"score must be a number, got {type(score).__name__}")
        if correct is not None and total is not None:
            if correct < 0 or total < 0:
                raise ValueError(f"correct/total must be non-negative, got {correct}/{total}")
            if correct > total:
                raise ValueError(f"correct ({correct}) cannot exceed total ({total})")
        if self.total_samples is not None and total is not None and total > self.total_samples:
            raise ValueError(
                f"total ({total}) exceeds the declared total_samples ({self.total_samples}); "
                "an evaluation cannot cover more samples than its version declared"
            )
        revision = self._open_revision()
        self._queue.enqueue(
            "summary",
            revision,
            {
                "score": score,
                "correct": correct,
                "total": total,
                "state": self._state,
                # 一次 log() 提交的是"全部已知范围的完整摘要"，因此这次提交**结束**该修订：
                # 读侧只在已完成修订里取最新，半份数据不能当比较基准。
                "complete": True,
            },
        )
        self._revision_open = False
        return revision

    def log_sample(
        self,
        *,
        sample_id: str,
        correct: bool,
        output: Optional[str] = None,
        reason: Optional[str] = None,
    ) -> int:
        """上报一条逐题判分，返回它所属的修订号。"""
        self._ensure_running("log_sample")
        self._samples.register(sample_id)
        # 逐题判分不独立成修订：它属于当前修订，直到一次 log() 把它收尾。
        revision = self._open_revision()
        self._queue.enqueue(
            "sample",
            revision,
            {
                "sample_id": sample_id,
                "correct": bool(correct),
                "output": output,
                "reason": reason,
            },
        )
        return revision

    def finish(self, *, status: str = FINISHED) -> None:
        """结束评测。已结束时重复调用是幂等的。"""
        if status not in (FINISHED, FAILED):
            raise ValueError(f"status must be {FINISHED} or {FAILED}, got {status!r}")
        if self._state != RUNNING:
            if self._state == status:
                return
            raise RuntimeError(f"evaluation already finished as {self._state}, cannot become {status}")
        self._state = status
        revision = self._open_revision()
        self._queue.enqueue("finish", revision, {"status": status, "complete": True})
        self._revision_open = False

    # ---------------------------------------------------------------- transport

    def resync_revision(self, server_revision: int) -> int:
        """采纳服务端的修订号（``STALE_REVISION`` 之后的必经一步）。

        本地水位落后时重试同一条只会再被拒一次，所以先把水位推到服务端之上并落盘，再重放。
        返回新的本地修订号。
        """
        if server_revision < self._revisions.last_revision:
            raise ValueError(
                f"server revision {server_revision} is behind the local counter "
                f"{self._revisions.last_revision}; refusing to move the watermark backwards"
            )
        self._revisions.adopt(server_revision)
        self._revision_open = False
        self._current_revision = server_revision
        return self._revisions.last_revision

    def reopen_revision(self) -> int:
        """为该修订已收尾的情形打开一个更高的修订，并返回它的编号。"""
        self._revision_open = False
        return self._open_revision()

    def flush(self) -> int:
        """按序重放队列，返回成功发送的条数。

        发送函数返回 False（例如网络错误）时立即停止，剩余记录原样留在盘上。
        """
        sent = 0

        def send(record) -> bool:  # noqa: ANN001
            nonlocal sent
            method = {
                "create": self._transport.create,
                "summary": self._transport.log_summary,
                "sample": self._transport.log_sample,
                "finish": self._transport.finish,
            }[record.kind]
            try:
                method(record.to_payload())
            except (ConnectionError, TimeoutError, OSError):
                # 只把"网络类失败"当作可重试：记录保留，下次重放同一条。
                return False
            except EvalServerRejection as rejection:
                # 三种拒绝的处置不同：刷新水位 / 换修订 / 直接失败。记录一律保留，由调用方按
                # 处置结果决定何时重放——flush() 自己不去猜该不该改历史。
                raise rejection
            # 其它异常（例如路由尚未实现）是配置/编程错误，必须让调用方看见，
            # 不能被"0 条已发送"悄悄吞掉；此时记录同样保留在盘上。
            sent += 1
            return True

        list(self._queue.drain(send))
        return sent

    @property
    def state(self) -> str:
        return self._state

    @property
    def current_revision(self) -> int:
        return self._current_revision

    @property
    def revision_open(self) -> bool:
        return self._revision_open

    @property
    def last_revision(self) -> int:
        return self._revisions.last_revision

    @property
    def pending(self) -> int:
        return len(self._queue.pending())


__all__ = ["EvalRun", "RUNNING", "FINISHED", "FAILED"]
