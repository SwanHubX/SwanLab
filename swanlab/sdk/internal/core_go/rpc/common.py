"""
@author: Nexisato
@file: common.py
@time: 2026/11/26
@description: core_go RPC 服务封装共用的带状态校验调用辅助。
"""

from typing import Any, Optional, Protocol, Type, TypeVar

from swanlab.sdk.internal.core_go.config import CoreGoError, ReasonCode, Stage
from swanlab.sdk.typings.core_go import RpcChannelType


class StatusResponse(Protocol):
    @property
    def success(self) -> bool: ...

    @property
    def message(self) -> str: ...


_RespT = TypeVar("_RespT", bound=StatusResponse)


def call_checked(
    channel: RpcChannelType,
    path: str,
    request: Any,
    response_type: Type[_RespT],
    *,
    timeout: Optional[float],
    stage: Stage = Stage.RPC,
    reject_reason: ReasonCode,
    default_message: str,
) -> _RespT:
    """执行一次 RPC 调用并校验 response.success；失败时统一转为 CoreGoError。"""
    response = channel.call(path, request, response_type, timeout=timeout, stage=stage)
    if not response.success:
        raise CoreGoError(stage, reject_reason, response.message or default_message)
    return response
