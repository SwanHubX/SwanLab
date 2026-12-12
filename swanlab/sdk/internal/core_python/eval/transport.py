"""评测上报的传输层接口。

路由尚未定稿（Server 侧是后续卡片），所以这一层只定义契约，不绑定 HTTP。真正的实现接路由时
再填：接口按 PRD 第七节定形，接上时调用方代码不需要改。
"""

from __future__ import annotations

from typing import Any, Protocol


class EvalTransport(Protocol):
    """一次评测所需的四个动作。"""

    def create(self, payload: dict[str, Any]) -> None:
        """创建（或幂等地返回既有）Eval。"""

    def log_summary(self, payload: dict[str, Any]) -> None:
        """上报一次完整摘要（修订号在其中）。"""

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

    def log_summary(self, payload: dict[str, Any]) -> None:
        self._record("log_summary", payload)

    def log_sample(self, payload: dict[str, Any]) -> None:
        self._record("log_sample", payload)

    def finish(self, payload: dict[str, Any]) -> None:
        self._record("finish", payload)


__all__ = ["EvalTransport", "RecordingTransport"]
