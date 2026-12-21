"""
@author: Nexisato
@file: errors.py
@time: 2026/10/27 15:40
@description: 结构化错误与原因码。

CoreGoError 携带阶段（stage）、原因码（reason）与可选的规范 RPC 状态名/数字码，
让上层能区分启动失败、通道超时、RPC 拒绝与 UNIMPLEMENTED。
内部专用，不复用 swanlab/exceptions.py 中的 HTTP/DataStore 异常。
"""

from enum import Enum
from typing import Any, Dict, Optional

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    CORE_ERROR_KIND_AUTH,
    CORE_ERROR_KIND_OTHER,
    CORE_ERROR_KIND_TRANSIENT,
    CoreErrorKind,
)
from swanlab.sdk.protocol import CoreProtocolError

__all__ = ["CoreGoError", "ReasonCode", "Stage", "classify_start_error", "reason_for_status"]


class Stage(str, Enum):
    """失败发生的阶段，用于快速定位握手链路中的位置。"""

    RUNTIME = "RUNTIME"
    SPAWN = "SPAWN"
    PORT_FILE = "PORT_FILE"
    CHANNEL = "CHANNEL"
    SPINUP = "SPINUP"
    RUN_START = "RUN_START"
    RPC = "RPC"
    TEARDOWN = "TEARDOWN"
    FORK = "FORK"
    LIFECYCLE = "LIFECYCLE"


class ReasonCode(str, Enum):
    """机器可判别的原因码，同一个原因在不同阶段含义一致。"""

    # 启动
    BINARY_NOT_FOUND = "BINARY_NOT_FOUND"
    RUNTIME_UNAVAILABLE = "RUNTIME_UNAVAILABLE"
    SPAWN_FAILED = "SPAWN_FAILED"
    EARLY_EXIT = "EARLY_EXIT"
    ENDPOINT_BUSY = "ENDPOINT_BUSY"
    USAGE_ERROR = "USAGE_ERROR"
    # 发现
    PORT_FILE_TIMEOUT = "PORT_FILE_TIMEOUT"
    PORT_FILE_INVALID = "PORT_FILE_INVALID"
    OWNERSHIP_MISMATCH = "OWNERSHIP_MISMATCH"
    # 连接
    RPC_UNAVAILABLE = "RPC_UNAVAILABLE"
    RPC_LOCAL_ERROR = "RPC_LOCAL_ERROR"
    CHANNEL_TIMEOUT = "CHANNEL_TIMEOUT"
    # RPC
    DEADLINE_EXCEEDED = "DEADLINE_EXCEEDED"
    UNIMPLEMENTED = "UNIMPLEMENTED"
    FAILED_PRECONDITION = "FAILED_PRECONDITION"
    SESSION_NOT_FOUND = "SESSION_NOT_FOUND"
    RESOURCE_EXHAUSTED = "RESOURCE_EXHAUSTED"
    INVALID_ARGUMENT = "INVALID_ARGUMENT"
    REQUEST_TOO_LARGE = "REQUEST_TOO_LARGE"
    RPC_ERROR = "RPC_ERROR"
    # 语义
    PROTOCOL_VIOLATION = "PROTOCOL_VIOLATION"
    RUN_START_REJECTED = "RUN_START_REJECTED"
    RUN_FINISH_REJECTED = "RUN_FINISH_REJECTED"
    # 客户端状态
    NOT_STARTED = "NOT_STARTED"
    ALREADY_STARTED = "ALREADY_STARTED"
    CLOSED = "CLOSED"
    FORK_UNSUPPORTED = "FORK_UNSUPPORTED"


# 规范状态名到原因码的唯一映射，纯字符串映射，不依赖传输实现。
_STATUS_REASON = {
    "UNIMPLEMENTED": ReasonCode.UNIMPLEMENTED,
    "UNAVAILABLE": ReasonCode.RPC_UNAVAILABLE,
    "DEADLINE_EXCEEDED": ReasonCode.DEADLINE_EXCEEDED,
    "FAILED_PRECONDITION": ReasonCode.FAILED_PRECONDITION,
    "NOT_FOUND": ReasonCode.SESSION_NOT_FOUND,
    "RESOURCE_EXHAUSTED": ReasonCode.RESOURCE_EXHAUSTED,
    "INVALID_ARGUMENT": ReasonCode.INVALID_ARGUMENT,
}


def reason_for_status(name: str) -> ReasonCode:
    """把规范 RPC 状态名转换为 ReasonCode；未知或其它状态统一落到 RPC_ERROR。"""
    return _STATUS_REASON.get(str(name).strip().upper(), ReasonCode.RPC_ERROR)


# 只有这些原因允许调用方重试同一批数据；其余都是确定性拒绝。
_RETRYABLE_REASONS = frozenset(
    {
        ReasonCode.RESOURCE_EXHAUSTED,
        ReasonCode.RPC_UNAVAILABLE,
        ReasonCode.DEADLINE_EXCEEDED,
        ReasonCode.CHANNEL_TIMEOUT,
    }
)


class CoreGoError(CoreProtocolError):
    """CoreGo 握手链路的唯一异常类型。

    Attributes:
        stage: 失败阶段。
        reason: 机器可判别的原因码。
        message: 给人看的说明。
        status_name: 规范 RPC 状态名，例如 ``"UNIMPLEMENTED"``。
        status_code: 规范数字码，便于跨语言对照。
        detail: 有界诊断信息，例如 stderr 尾部。
        retryable: 是否允许调用方重试同一批数据；默认按 reason 判定。
    """

    def __init__(
        self,
        stage: Stage,
        reason: ReasonCode,
        message: str,
        *,
        status_name: Optional[str] = None,
        status_code: Optional[int] = None,
        detail: Optional[str] = None,
        cause: Optional[BaseException] = None,
        retryable: Optional[bool] = None,
        session_lost: bool = False,
    ) -> None:
        super().__init__(
            message,
            retryable=reason in _RETRYABLE_REASONS if retryable is None else retryable,
            too_large=reason is ReasonCode.REQUEST_TOO_LARGE,
        )
        self.stage = stage
        self.reason = reason
        self.message = message
        self.status_name = status_name
        self.status_code = status_code
        self.detail = detail
        self.session_lost = session_lost or reason is ReasonCode.SESSION_NOT_FOUND
        if cause is not None:
            self.__cause__ = cause

    def __str__(self) -> str:
        text = f"[{self.stage.value}/{self.reason.value}] {self.message}"
        if self.status_name:
            text += f" (status={self.status_name})"
        return text

    def to_dict(self) -> Dict[str, Any]:
        """返回可 JSON 序列化的快照，供 harness 与日志使用。"""
        return {
            "stage": self.stage.value,
            "reason": self.reason.value,
            "message": self.message,
            "status_name": self.status_name,
            "status_code": self.status_code,
            "detail": self.detail,
            "retryable": self.retryable,
            "too_large": self.too_large,
        }


# 仅对 Stage.RUN_START 的规范状态名判为云端瞬态故障，避免本地阶段故障误降级。
_TRANSIENT_START_STATUS = frozenset({"UNAVAILABLE", "DEADLINE_EXCEEDED"})


def classify_start_error(error: CoreGoError) -> CoreErrorKind:
    """将 CoreGoError 归类为 CoreErrorKind，仅 Stage.RUN_START 按规范状态名细分。"""
    if error.stage is not Stage.RUN_START:
        return CORE_ERROR_KIND_OTHER
    name = (error.status_name or "").strip().upper()
    if name in _TRANSIENT_START_STATUS:
        return CORE_ERROR_KIND_TRANSIENT
    if name == "UNAUTHENTICATED":
        return CORE_ERROR_KIND_AUTH
    return CORE_ERROR_KIND_OTHER
