"""评测的本地确认状态：哪些聚合指标已成功上报，以及最近一次确认的展示状态。

离线队列里尚未确认的记录会被重放；一旦记录成功出队，队列本身就不再有它。``finish(FINISHED)``
仍要在重启后知道“这个已声明的 metric 之前确实成功上报过聚合”，所以把已确认的 metric 集合与
状态写到独立的小 JSON 文件里。这里只存客户端确认结果，不是服务端状态的镜像，也不参与任何
数据读取；它的作用是让离线恢复与 ``finish(FINISHED)`` 的本地前置检查在重启后保持一致。

写入采用临时文件 + ``fsync`` + ``os.replace``；损坏的状态文件会让句柄明确失败，而不是从
一个猜出来的集合继续。
"""

from __future__ import annotations

import json
import os
import pathlib
from typing import Iterable

from .run_status import FAILED, FINISHED, RUNNING

_VALID_STATUSES = (RUNNING, FINISHED, FAILED)


class EvalStateError(RuntimeError):
    """本地确认状态无法读取或损坏——拒绝猜值。"""


class EvalStateStore:
    """按 evalId 持久化已确认的聚合指标与状态。"""

    def __init__(self, state_path: pathlib.Path | str, eval_id: str) -> None:
        self._path = pathlib.Path(state_path)
        self._eval_id = eval_id
        self._created, self._status, self._reported_metrics = self._load()

    def _load(self) -> tuple[bool, str, set[str]]:
        if not self._path.exists():
            return False, RUNNING, set()
        try:
            data = json.loads(self._path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise EvalStateError(
                f"cannot read eval state at {self._path}: {exc}. Refusing to guess which aggregates were accepted."
            ) from exc
        if not isinstance(data, dict) or data.get("eval_id") != self._eval_id:
            raise EvalStateError(f"eval state at {self._path} does not belong to eval {self._eval_id}")
        created = data.get("created")
        status = data.get("status")
        reported = data.get("reported_metrics")
        if not isinstance(created, bool):
            raise EvalStateError(f"eval state at {self._path} has an invalid created flag: {created!r}")
        if status not in _VALID_STATUSES:
            raise EvalStateError(f"eval state at {self._path} has an invalid status: {status!r}")
        if not isinstance(reported, list) or any(not isinstance(item, str) or not item for item in reported):
            raise EvalStateError(f"eval state at {self._path} has invalid reported_metrics: {reported!r}")
        return created, status, set(reported)

    def _save(self) -> None:
        payload = json.dumps(
            {
                "eval_id": self._eval_id,
                "created": self._created,
                "status": self._status,
                "reported_metrics": sorted(self._reported_metrics),
            },
            ensure_ascii=False,
            separators=(",", ":"),
        )
        self._path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self._path.with_suffix(self._path.suffix + ".tmp")
        with open(tmp, "w", encoding="utf-8") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, self._path)

    @property
    def created(self) -> bool:
        return self._created

    @property
    def status(self) -> str:
        return self._status

    @property
    def reported_metrics(self) -> frozenset[str]:
        return frozenset(self._reported_metrics)

    def mark_created(self) -> None:
        if self._created:
            return
        self._created = True
        self._save()

    def mark_reported(self, metrics: Iterable[str]) -> None:
        names = {metric for metric in metrics if isinstance(metric, str) and metric}
        if names <= self._reported_metrics:
            return
        self._reported_metrics.update(names)
        self._save()

    def set_status(self, status: str) -> None:
        if status not in _VALID_STATUSES:
            raise ValueError(f"invalid eval status {status!r}")
        if self._status == status:
            return
        self._status = status
        self._save()


__all__ = ["EvalStateStore", "EvalStateError"]
