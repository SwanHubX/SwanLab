"""修订号：同一 evalId 下严格单调、只前进，并在进程重启后仍然成立。

PRD 要求「SDK 按同一 evalId 单调递增编修订号」且「发布指针只前进」。若修订号只存在内存里，
进程重启或离线同步会重发旧号、或跳号，所以必须落盘。这里沿用 score writer（已关闭的 PR
#1856）里 ScoreClock 的结论：**落盘失败不能让进程在黑箱里继续猜**——状态读不出来就拒绝分配，
而不是从一个假定值继续。

文件的形状：``{"eval_id": ..., "last_revision": N}``，写入用临时文件 + ``os.replace`` 保证
崩溃时不会留下半个 JSON。
"""

from __future__ import annotations

import json
import os
import pathlib
from typing import Optional


class RevisionStateError(RuntimeError):
    """修订号状态无法读取或损坏——此时拒绝分配，而不是猜一个值。"""


class RevisionCounter:
    """按 evalId 持久化修订号。

    - ``next()`` 返回下一个可用修订号，并在返回前把它落盘（先落盘再发，失败重放不会跳号）；
    - 重启后从磁盘恢复，绝不复用已发出的号；
    - 状态文件损坏时抛 :class:`RevisionStateError`，由调用方决定是否要让整个评测失败。
    """

    def __init__(self, state_path: pathlib.Path | str, eval_id: str) -> None:
        self._path = pathlib.Path(state_path)
        self._eval_id = eval_id
        self._last: Optional[int] = self._load()

    @property
    def last_revision(self) -> int:
        return self._last or 0

    def _load(self) -> Optional[int]:
        if not self._path.exists():
            return None
        try:
            data = json.loads(self._path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            raise RevisionStateError(
                f"cannot read revision state at {self._path}: {exc}. "
                "Refusing to assign revisions rather than risk reusing one."
            ) from exc
        if not isinstance(data, dict) or data.get("eval_id") != self._eval_id:
            raise RevisionStateError(f"revision state at {self._path} does not belong to eval {self._eval_id}")
        last = data.get("last_revision")
        if not isinstance(last, int) or last < 0:
            raise RevisionStateError(f"revision state at {self._path} has an invalid counter: {last!r}")
        return last

    def _save(self, revision: int) -> None:
        payload = json.dumps({"eval_id": self._eval_id, "last_revision": revision})
        self._path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self._path.with_suffix(self._path.suffix + ".tmp")
        with open(tmp, "w", encoding="utf-8") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, self._path)

    def adopt(self, revision: int) -> None:
        """采纳一个更高的修订号（服务端水位领先时使用），并落盘。

        只允许向前：往回推会让已经发出的号被复用，那正是 ``STALE_REVISION`` 要防的事。
        """
        if revision <= self.last_revision:
            return
        self._save(revision)
        self._last = revision

    def next(self) -> int:
        """分配并持久化下一个修订号。"""
        revision = self.last_revision + 1
        self._save(revision)
        self._last = revision
        return revision


__all__ = ["RevisionCounter", "RevisionStateError"]
