"""离线队列：记录先落盘，发送成功后才删除。

评测经常在断网的机器上产生，所以"创建 Eval / 上报逐题 / 结束"都必须能先入队、
再在恢复后按序重放。三条不变量：

1. **先入队，后发送**：进程被杀也不会丢记录；
2. **按修订号顺序发送**：修订号的语义是"更新到第 N 版"，乱序会让服务端的只前进指针表现为
   回退（服务端会拒绝，但那是浪费一次往返）；
3. **只有得到确认才出队**：发送函数返回成功后才删除文件，失败保留原记录，下次重放同一条。

记录以 JSONL 落盘，每行一个 ``{"kind": ..., "eval_id": ..., "revision": ...}``，kind 取
``create``/``sample``/``finish``。摘要由 House 从样本聚合，不再有 summary 记录。
"""

from __future__ import annotations

import json
import os
import pathlib
from typing import Any, Callable, Iterable, Iterator, Optional, Protocol

KINDS = ("create", "sample", "finish")


class Replayable(Protocol):
    """一条可重放的记录。"""

    def to_payload(self) -> dict[str, Any]: ...


class QueueRecord:
    """队列里的一条记录。"""

    __slots__ = ("kind", "eval_id", "revision", "payload")

    def __init__(self, kind: str, eval_id: str, revision: int, payload: dict[str, Any]) -> None:
        if kind not in KINDS:
            raise ValueError(f"unknown record kind {kind!r}; expected one of {KINDS}")
        self.kind = kind
        self.eval_id = eval_id
        self.revision = revision
        self.payload = payload

    def to_payload(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "eval_id": self.eval_id,
            "revision": self.revision,
            **self.payload,
        }

    def __repr__(self) -> str:  # pragma: no cover - debug helper
        return f"QueueRecord({self.kind}, {self.eval_id[:8]}, rev={self.revision})"


class EvalQueue:
    """按 evalId 分文件的离线队列。"""

    def __init__(self, spool_dir: pathlib.Path | str, eval_id: str) -> None:
        self._dir = pathlib.Path(spool_dir)
        self._path = self._dir / f"{eval_id}.jsonl"
        self._eval_id = eval_id

    @property
    def path(self) -> pathlib.Path:
        return self._path

    def enqueue(self, kind: str, revision: int, payload: dict[str, Any]) -> QueueRecord:
        record = QueueRecord(kind, self._eval_id, revision, payload)
        self._dir.mkdir(parents=True, exist_ok=True)
        line = json.dumps(record.to_payload(), ensure_ascii=False, separators=(",", ":"))
        with open(self._path, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        return record

    def pending(self) -> list[QueueRecord]:
        """按写入顺序返回待发送记录。

        容忍**最后一行**被截断（进程在写这一行的中途被杀）：那是没写完的记录，视为不存在，
        其余记录照常返回。中间行损坏则照旧抛错——那说明文件被别的什么东西改过，不能装作没看见。
        """
        if not self._path.exists():
            return []
        text = self._path.read_text(encoding="utf-8")
        complete, _, tail = text.rpartition("\n") if text and not text.endswith("\n") else (text, "", "")
        lines = complete.splitlines()
        records: list[QueueRecord] = []
        for raw in lines:
            if not raw.strip():
                continue
            data = json.loads(raw)
            records.append(
                QueueRecord(
                    data["kind"],
                    data["eval_id"],
                    data["revision"],
                    {k: v for k, v in data.items() if k not in ("kind", "eval_id", "revision")},
                )
            )
        if tail.strip():
            # 未写完的最后一行：解析不了就丢弃（它从未被 ack，重放时会重新产生），
            # 但能解析就说明只是缺了换行符，照样算一条。
            try:
                data = json.loads(tail)
            except json.JSONDecodeError:
                data = None
            if data is not None:
                records.append(
                    QueueRecord(
                        data["kind"],
                        data["eval_id"],
                        data["revision"],
                        {k: v for k, v in data.items() if k not in ("kind", "eval_id", "revision")},
                    )
                )
        # 只按修订号做**稳定**排序：同一修订内必须保持写入顺序——样本先写、封口 finish 后写，
        # 若在修订内再按 kind 排一次，finish 可能跑到样本前面，"修订已封口"就不再是后缀事实。
        records.sort(key=lambda r: r.revision)
        return records

    def persist(self, record: QueueRecord) -> None:
        """把一次原地更新（例如上传成功后写入媒体 key）落回队列文件。

        重放中的 ``record`` 与磁盘上的同一条按业务唯一键匹配；只替换这一条，其余记录
        保持原样。预签名 URL / 表单字段永远不写进来，只写服务端返回的对象 key。
        """
        pending = self.pending()
        for index, current in enumerate(pending):
            if current.kind != record.kind or current.eval_id != record.eval_id or current.revision != record.revision:
                continue
            if record.kind == "sample":
                if current.payload.get("sample_id") != record.payload.get("sample_id") or current.payload.get(
                    "metric"
                ) != record.payload.get("metric"):
                    continue
            pending[index] = record
            self._rewrite(pending)
            return
        raise RuntimeError(
            f"queued {record.kind} record for eval {record.eval_id} revision {record.revision} disappeared before update"
        )

    def drain(
        self,
        send: Callable[[QueueRecord], bool],
        *,
        drop_dead: Optional[Callable[[QueueRecord, Exception], bool]] = None,
    ) -> Iterator[QueueRecord]:
        """按顺序重放；``send`` 返回 True 才丢弃该条，返回 False 立即停止并保留现场。

        ``drop_dead`` 判定"这条记录本身永远不会成功"：命中时**这一条出队**、其后的记录保留，
        异常照旧抛给调用方。没有这个出口，一条被服务端确定性拒绝的记录会永久占住队首，把它
        后面的记录（包括用来补数据的那条）全部挡住——重放顺序就是它的形状。
        """
        remaining = self.pending()
        sent: list[QueueRecord] = []
        dead = 0
        try:
            for record in remaining:
                try:
                    ok = send(record)
                except Exception as exc:  # noqa: BLE001 - 只做"是否该出队"的判断，不吞异常
                    if drop_dead is not None and drop_dead(record, exc):
                        dead = 1
                    raise
                if not ok:
                    break
                sent.append(record)
        finally:
            # 无论正常结束、被 send 返回 False 打断，还是 send 抛出（如 EvalServerRejection），
            # 都必须把"还没成功的记录"落回盘上：已成功发送的要从队列移除，否则会被反复重发。
            left = list(remaining[len(sent) + dead :])
            self._rewrite(left)
        return iter(sent)

    def _rewrite(self, records: Iterable[QueueRecord]) -> None:
        if not records:
            self._path.unlink(missing_ok=True)
            return
        tmp = self._path.with_suffix(".jsonl.tmp")
        with open(tmp, "w", encoding="utf-8") as handle:
            for record in records:
                handle.write(json.dumps(record.to_payload(), ensure_ascii=False, separators=(",", ":")) + "\n")
            # 与 enqueue 保持一致：replace 之后再刷盘是不可靠的，必须在 rename 之前把内容落到磁盘，
            # 否则崩溃后可能看到一个已改名但内容不全的文件（评审记录的 accepted finding）。
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, self._path)


__all__ = ["EvalQueue", "QueueRecord", "KINDS"]
