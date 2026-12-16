"""评测上报的传输层接口：create 走 Server，samples / finish 直连 House。

这一层只定义契约，不绑定 HTTP；真正的实现见 :mod:`swanlab.sdk.internal.core_python.eval.http`。
"""

from __future__ import annotations

from typing import Any, Protocol


class EvalTransport(Protocol):
    """一次评测所需的动作：创建、上传证据、写样本、封口。"""

    def create(self, payload: dict[str, Any]) -> None:
        """创建（或幂等地返回既有）Eval。"""

    def upload_media(self, payload: dict[str, Any]) -> str:
        """领取预签名 POST policy 并上传一份媒体，返回服务端生成的对象 key。"""
        ...

    def log_sample(self, payload: dict[str, Any]) -> None:
        """上报一条逐题判分。"""

    def finish(self, payload: dict[str, Any]) -> None:
        """把评测置为终态。"""


class RecordingTransport:
    """把调用记录下来，用于测试与本地联调（不产生网络请求）。"""

    def __init__(self) -> None:
        self.calls: list[tuple[str, dict[str, Any]]] = []
        self._uploaded = 0

    def _record(self, name: str, payload: dict[str, Any]) -> None:
        self.calls.append((name, payload))

    def create(self, payload: dict[str, Any]) -> None:
        self._record("create", payload)

    def upload_media(self, payload: dict[str, Any]) -> str:
        self._record("upload_media", payload)
        self._uploaded += 1
        extension = {"image/png": "png", "image/jpeg": "jpg", "image/webp": "webp"}[payload["mime_type"]]
        return f"eval-media/{payload['project_id']}/{payload['eval_id']}/test-{self._uploaded}.{extension}"

    def log_sample(self, payload: dict[str, Any]) -> None:
        self._record("log_sample", payload)

    def finish(self, payload: dict[str, Any]) -> None:
        self._record("finish", payload)


__all__ = ["EvalTransport", "RecordingTransport"]
