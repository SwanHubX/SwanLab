"""评测上报的传输层接口：create 走 Server，samples / finish 直连 House。

这一层只定义契约，不绑定 HTTP；真正的实现见 :mod:`swanlab.sdk.internal.core_python.eval.http`。
"""

from __future__ import annotations

from typing import Any, Protocol


class EvalTransport(Protocol):
    """一次评测所需的三个动作。"""

    def create(self, payload: dict[str, Any]) -> None:
        """创建（或幂等地返回既有）Eval。"""

    def log_sample(self, payload: dict[str, Any]) -> None:
        """上报一条逐题判分。"""

    def finish(self, payload: dict[str, Any]) -> None:
        """把评测置为终态。"""


class RecordingTransport:
    """把调用记录下来，用于测试与本地联调（不产生网络请求）。"""

    def __init__(self) -> None:
        self.calls: list[tuple[str, dict[str, Any]]] = []

    def _record(self, name: str, payload: dict[str, Any]) -> None:
        self.calls.append((name, payload))

    def create(self, payload: dict[str, Any]) -> None:
        self._record("create", payload)

    def log_sample(self, payload: dict[str, Any]) -> None:
        self._record("log_sample", payload)

    def finish(self, payload: dict[str, Any]) -> None:
        self._record("finish", payload)


__all__ = ["EvalTransport", "RecordingTransport"]
