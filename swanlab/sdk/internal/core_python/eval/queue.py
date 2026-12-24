"""离线队列：记录先落盘，发送成功后才删除。

评测经常在断网的机器上产生，所以创建、聚合上报、逐题样本和展示状态都先入队，再在恢复后
按写入顺序重放。三条不变量：

1. **先入队，后发送**：进程被杀也不会丢记录；
2. **严格按入队顺序发送**：尤其是 ``report`` 在 ``finish(FINISHED)`` 前入队时，聚合与状态
   的先后顺序就是本地兑现“先上报聚合再结束”的方式；队列不再按其它字段重排；
3. **只有得到确认才出队**：发送函数返回成功后才删除记录，瞬时失败保留原记录，下次重放
   同一条。

记录以 JSONL 落盘，每行一个 ``{"kind": ..., "eval_id": ..., ...payload}``，kind 取
``create`` / ``aggregate`` / ``sample`` / ``finish``。崩溃恢复沿用既有的尾行修复：截断的
尾行视为不存在；完整但缺换行的尾行照常算一条，下一次追加前补换行。
"""

from __future__ import annotations

import json
import os
import pathlib
import uuid
from typing import Any, Callable, Iterable, Iterator, Optional, Protocol

KINDS = ("create", "aggregate", "sample", "finish")

#: 解析尾行时"这一行不完整/不可信"的异常集合：截断的 UTF-8、截断的 JSON、缺键或类型不对。
#: 中间行遇到这些异常照旧抛出——那说明文件被别的东西改过，不能装作没看见。
_TAIL_ERRORS = (UnicodeDecodeError, ValueError, KeyError, TypeError)


def _reject_json_constant(token: str) -> Any:
    """拒绝 JSON 里的 ``NaN``/``Infinity``/``-Infinity``：标准 JSON 不含它们，House 也不接受。"""
    raise ValueError(f"queue record contains non-finite number {token!r}; NaN/Infinity cannot be queued")


def _decode_record(raw: bytes) -> "QueueRecord":
    """把一行（不含换行符）解码成记录；任何坏行原样抛错，由调用方决定怎么处置。"""
    data = json.loads(raw.decode("utf-8"), parse_constant=_reject_json_constant)
    if not isinstance(data, dict):
        raise ValueError(f"queue record must be a JSON object, got {type(data).__name__}")
    record_id = data.get("id")
    if not isinstance(record_id, str) or not record_id:
        raise KeyError("id")
    return QueueRecord(
        data["kind"],
        data["eval_id"],
        {k: v for k, v in data.items() if k not in ("id", "kind", "eval_id")},
        record_id=record_id,
    )


class Replayable(Protocol):
    """一条可重放的记录。"""

    def to_payload(self) -> dict[str, Any]: ...


class QueueRecord:
    """队列里的一条记录。"""

    __slots__ = ("kind", "eval_id", "payload", "record_id")

    def __init__(self, kind: str, eval_id: str, payload: dict[str, Any], *, record_id: Optional[str] = None) -> None:
        if kind not in KINDS:
            raise ValueError(f"unknown record kind {kind!r}; expected one of {KINDS}")
        self.kind = kind
        self.eval_id = eval_id
        self.payload = payload
        self.record_id = record_id or uuid.uuid4().hex

    def to_payload(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "eval_id": self.eval_id,
            **self.payload,
        }

    def __repr__(self) -> str:  # pragma: no cover - debug helper
        return f"QueueRecord({self.kind}, {self.eval_id[:8]})"


class EvalQueue:
    """按 evalId 分文件的离线队列。"""

    def __init__(self, spool_dir: pathlib.Path | str, eval_id: str) -> None:
        self._dir = pathlib.Path(spool_dir)
        self._path = self._dir / f"{eval_id}.jsonl"
        self._eval_id = eval_id

    @property
    def path(self) -> pathlib.Path:
        return self._path

    @staticmethod
    def _dump(record: QueueRecord) -> str:
        """严格 JSON：非有限数值直接报错，绝不把 ``NaN``/``Infinity`` 写进队列。"""
        stored = {"id": record.record_id, **record.to_payload()}
        return json.dumps(stored, ensure_ascii=False, separators=(",", ":"), allow_nan=False)

    def enqueue(self, kind: str, payload: dict[str, Any]) -> QueueRecord:
        record = QueueRecord(kind, self._eval_id, payload)
        # 先序列化再动文件：payload 不合法（例如含 NaN）时不会留下半条记录。
        line = self._dump(record)
        self._dir.mkdir(parents=True, exist_ok=True)
        # 上一次进程可能死在写尾行的中途：追加前先修复，否则新记录会接在残行后面。
        self._repair_tail()
        with open(self._path, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        return record

    def _repair_tail(self) -> None:
        """修复崩溃留下的尾行：截断的残行截掉，完整但缺换行的补一个换行。"""
        try:
            handle = open(self._path, "r+b")
        except FileNotFoundError:
            return
        with handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            if size == 0:
                return
            handle.seek(size - 1)
            if handle.read(1) == b"\n":
                return
            chunk = 65536
            pos = size
            tail_start = 0
            while pos > 0:
                read_from = max(0, pos - chunk)
                handle.seek(read_from)
                block = handle.read(pos - read_from)
                index = block.rfind(b"\n")
                if index >= 0:
                    tail_start = read_from + index + 1
                    break
                pos = read_from
            handle.seek(tail_start)
            tail = handle.read()
            try:
                _decode_record(tail)
            except _TAIL_ERRORS:
                # 残行：从未写完的地方截断（它从未被 ack，重放时会重新产生）。
                handle.truncate(tail_start)
            else:
                # 完整记录只是少了换行：补上，免得下一条记录和它粘成一行。
                handle.seek(0, os.SEEK_END)
                handle.write(b"\n")
            handle.flush()
            os.fsync(handle.fileno())

    def pending(self) -> list[QueueRecord]:
        """按写入顺序返回待发送记录，不重排。

        容忍**最后一行**被截断（进程在写这一行的中途被杀，甚至截在多字节 UTF-8 字符中间）：
        那是没写完的记录，视为不存在，其余记录照常返回。完整但缺换行的尾行照样算一条。
        中间行损坏则照旧抛错——那说明文件被别的什么东西改过，不能装作没看见。
        """
        if not self._path.exists():
            return []
        data = self._path.read_bytes()
        if not data:
            return []
        if data.endswith(b"\n"):
            lines, tail = data[:-1].split(b"\n"), b""
        else:
            index = data.rfind(b"\n")
            lines, tail = (data[:index].split(b"\n"), data[index + 1 :]) if index >= 0 else ([], data)
        records: list[QueueRecord] = []
        for raw in lines:
            if not raw.strip():
                continue
            records.append(_decode_record(raw))
        if tail.strip():
            try:
                records.append(_decode_record(tail))
            except _TAIL_ERRORS:
                pass
        return records

    def persist(self, record: QueueRecord) -> None:
        """把一次原地更新（例如上传成功后写入媒体 key）落回队列文件。

        同一条记录按 :attr:`QueueRecord.record_id` 匹配；不能用 ``(sample_id, metric)``，
        因为 v1.2 允许同一格重报，队列里可以同时存在多条同键样本，误替换会丢失待发记录。
        预签名 URL / 表单字段永远不写进来，只写服务端返回的对象 key。
        """
        pending = self.pending()
        for index, current in enumerate(pending):
            if current.record_id != record.record_id:
                continue
            pending[index] = record
            self._rewrite(pending)
            return
        raise RuntimeError(
            f"queued {record.kind} record {record.record_id} for eval {record.eval_id} disappeared before update"
        )

    def drain(
        self,
        send: Callable[[QueueRecord], bool],
        *,
        drop_dead: Optional[Callable[[QueueRecord, Exception], bool]] = None,
    ) -> Iterator[QueueRecord]:
        """按入队顺序重放；``send`` 返回 True 才丢弃该条，返回 False 立即停止并保留现场。

        ``drop_dead`` 判定"这条记录本身永远不会成功"：命中时**这一条出队**、其后的记录保留，
        异常照旧抛给调用方。调用方必须先处理该拒绝对后续记录的影响（例如不再发送依赖它的
        ``finish``），队列这里不替它猜业务关系。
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
            left = list(remaining[len(sent) + dead :])
            self._rewrite(left)
        return iter(sent)

    def _rewrite(self, records: Iterable[QueueRecord]) -> None:
        materialized = list(records)
        if not materialized:
            self._path.unlink(missing_ok=True)
            return
        tmp = self._path.with_suffix(".jsonl.tmp")
        with open(tmp, "w", encoding="utf-8") as handle:
            for record in materialized:
                handle.write(self._dump(record) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, self._path)


__all__ = ["EvalQueue", "QueueRecord", "KINDS"]
