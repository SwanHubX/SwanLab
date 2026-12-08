"""离线队列：记录先落盘，发送成功后才删除。

评测经常在断网的机器上产生，所以"创建 Eval / 上报摘要 / 上报逐题 / 结束"都必须能先入队、
再在恢复后按序重放。三条不变量：

1. **先入队，后发送**：进程被杀也不会丢记录；
2. **按修订号顺序发送**：修订号的语义是"更新到第 N 版"，乱序会让服务端的只前进指针表现为
   回退（服务端会拒绝，但那是浪费一次往返）；
3. **只有得到确认才出队**：发送函数返回成功后才删除文件，失败保留原记录，下次重放同一条。

记录以 JSONL 落盘，每行一个 ``{"kind": ..., "eval_id": ..., "revision": ...}``，kind 取
``create``/``summary``/``sample``/``finish``。
"""

from __future__ import annotations

import json
import pathlib
from typing import Any, Callable, Iterable, Iterator, Protocol

KINDS = ("create", "summary", "sample", "finish")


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
            import os

            os.fsync(handle.fileno())
        return record

    def pending(self) -> list[QueueRecord]:
        """按写入顺序返回待发送记录。"""
        if not self._path.exists():
            return []
        records: list[QueueRecord] = []
        for raw in self._path.read_text(encoding="utf-8").splitlines():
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
        # 只按修订号做**稳定**排序：同一修订内必须保持写入顺序——样本先写、收尾它的摘要后写，
        # 若在修订内再按 kind 排一次，summary 会跑到 sample 前面，"修订已完成"就不再是后缀事实。
        records.sort(key=lambda r: r.revision)
        return records

    def drain(self, send: Callable[[QueueRecord], bool]) -> Iterator[QueueRecord]:
        """按顺序重放；``send`` 返回 True 才丢弃该条，返回 False 立即停止并保留现场。"""
        remaining = self.pending()
        sent: list[QueueRecord] = []
        for record in remaining:
            if not send(record):
                break
            sent.append(record)
        left = [r for r in remaining[len(sent) :]]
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
        import os

        os.replace(tmp, self._path)


__all__ = ["EvalQueue", "QueueRecord", "KINDS"]
