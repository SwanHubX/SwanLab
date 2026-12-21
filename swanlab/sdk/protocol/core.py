"""
@author: cunyue
@file: core.py
@time: 2026/3/13
@description: SwanLab Core 接口协议，负责对产出的Record做持久化处理和后端交互
"""

from abc import ABC, abstractmethod
from enum import Enum
from typing import Any, Callable, List, Optional

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    CORE_ERROR_KIND_OTHER,
    ConfirmRunFinishResponse,
    CoreErrorKind,
    DeliverRunFinishRequest,
    DeliverRunFinishResponse,
    DeliverRunStartRequest,
    DeliverRunStartResponse,
    GetOperationStatsResponse,
)
from swanlab.proto.swanlab.grpc.core.v1.sync_pb2 import (
    ConfirmSyncFinishResponse,
    DeliverSyncFlushResponse,
    DeliverSyncStartRequest,
    DeliverSyncStartResponse,
)
from swanlab.proto.swanlab.metric.column.v1.column_pb2 import ColumnRecord
from swanlab.proto.swanlab.metric.data.v1.data_pb2 import HistogramRecord, MediaRecord, ScalarRecord
from swanlab.proto.swanlab.save.v1.save_pb2 import SaveRecord
from swanlab.proto.swanlab.terminal.v1.log_pb2 import LogRecord
from swanlab.sdk.internal.pkg import safe
from swanlab.sdk.typings.run import ModeType

__all__ = [
    "CoreEnum",
    "CoreProtocol",
    "CoreProtocolError",
    "CoreSyncProtocol",
    "MAX_MESSAGE_BYTES",
    "NullCoreProtocol",
    "is_terminal_stats_error",
]

# 单条消息的传输上限（4 MiB），必须与 Go 侧 maxRecvMsgSize 保持一致。
# skip_store 模式下媒体字节直接内联在消息里，单条超过它永远发不出去。
MAX_MESSAGE_BYTES = 4 << 20


class CoreEnum(str, Enum):
    CORE_PYTHON = "CorePython"
    CORE = "Core"


class CoreProtocolError(Exception):
    """core 交互错误基类。

    retryable 为 True 表示同一批数据可以重试（限流、网络不可用、超时）；
    为 False 表示确定性拒绝，调用方必须终结该批，不能无限回塞。
    too_large 为 True 表示单次请求超过传输上限：只能拆小或丢弃，重试没有意义。
    """

    def __init__(self, message: str = "", *, retryable: bool, too_large: bool = False) -> None:
        super().__init__(message)
        self.retryable = retryable
        self.too_large = too_large


class CoreProtocol(ABC):
    """
    SwanLab Core 协议
    协议层作为一个"垫片"，抹平前端与后端实现的差异，我们对CoreProtocol的错误处理理念基本与go一致，不raise Error，仅返回处理结果，上层根据返回结果做相应处理

    ``raises_on_upsert_error`` 是实现级开关：默认 False 保持"记录日志后吞掉"的历史语义；
    置为 True 的实现把 upsert 异常交给调用方（consumer）分类重试或终结。
    """

    raises_on_upsert_error: bool = False

    # deliver 失败后是否仍执行 confirm；confirm 负责资源回收的实现保持 True。
    confirm_after_deliver_failure: bool = True

    # 通过 get_operation_stats() 实时上报云端接入与上传暂停状态的实现（如 Go Core）置为 True，供 Run 启动状态监听。
    reports_runtime_stats: bool = False

    # 是否支持由 consumer 显式提供 Idempotency-Key 的批量上报入口。
    supports_idempotency_keys: bool = False

    def __init__(self, mode: ModeType):
        self._mode = mode

    @property
    def last_error(self) -> Optional[CoreProtocolError]:
        """最近一次失败的分类错误；实现可按需覆盖，默认不提供结构化错误。"""
        return None

    def _guard_upsert(self, message: str, call: Callable[[], None]) -> None:
        if self.raises_on_upsert_error:
            call()
            return
        with safe.block(message=message):
            call()

    # ---------------------------------- 实验开始 ----------------------------------

    def deliver_run_start(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        """
        交付运行开始事件，同步事件，等待确认
        约定应该在此处完成Core相关组件的初始化，在这里完成不同模式的初始化函数分发

        启动失败由 Core 实现自行清理已创建的资源，不向调用方暴露清理接口。
        """
        errors: list[BaseException] = []
        resp: Optional[DeliverRunStartResponse] = None
        with safe.block(message="run start error", on_error=errors.append):
            if self._mode == "online":
                resp = self._start_when_online(start_request)
            elif self._mode == "local":
                resp = self._start_when_local(start_request)
            elif self._mode == "offline":
                resp = self._start_when_offline(start_request)
            else:
                resp = self._start_when_disabled(start_request)
        if errors:
            return self._start_failure(errors[0])
        assert resp is not None
        return resp

    @staticmethod
    def _start_failure(exc: BaseException, kind: CoreErrorKind = CORE_ERROR_KIND_OTHER) -> DeliverRunStartResponse:
        return DeliverRunStartResponse(
            success=False,
            message=f"Failed to start run: {exc}",
            error_kind=kind,
        )

    @staticmethod
    def _start_when_disabled(start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return DeliverRunStartResponse(
            success=True, message="I'm a teapot.", run=start_request.start_record, new_experiment=True
        )

    def _start_when_enabled(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        raise NotImplementedError

    def _start_when_local(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return self._start_when_enabled(start_request)

    def _start_when_offline(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return self._start_when_enabled(start_request)

    def _start_when_online(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return self._start_when_enabled(start_request)

    # ---------------------------------- 指标定义 ----------------------------------

    def upsert_batch(self, kind: str, records: List[Any], *, idempotency_key: str) -> None:
        """可选能力：按记录类型提交带 Idempotency-Key 的逻辑批次。"""
        raise NotImplementedError(f"{type(self).__name__} does not support idempotent batches")

    def upsert_columns(self, columns: List[ColumnRecord]) -> None:
        """上报一组 ColumnRecord，定义指标列"""
        self._guard_upsert("upsert columns error", lambda: self._upsert_columns_dispatch(columns))

    def _upsert_columns_dispatch(self, columns: List[ColumnRecord]) -> None:
        if self._mode == "online":
            return self._upsert_columns_when_online(columns)
        elif self._mode == "local":
            return self._upsert_columns_when_local(columns)
        elif self._mode == "offline":
            return self._upsert_columns_when_offline(columns)
        return self._upsert_columns_when_disabled(columns)

    def _upsert_columns_when_disabled(self, columns: List[ColumnRecord]) -> None: ...

    def _upsert_columns_when_enabled(self, columns: List[ColumnRecord]) -> None:
        raise NotImplementedError

    def _upsert_columns_when_local(self, columns: List[ColumnRecord]) -> None:
        return self._upsert_columns_when_enabled(columns)

    def _upsert_columns_when_offline(self, columns: List[ColumnRecord]) -> None:
        return self._upsert_columns_when_enabled(columns)

    def _upsert_columns_when_online(self, columns: List[ColumnRecord]) -> None:
        return self._upsert_columns_when_enabled(columns)

    # ---------------------------------- 标量指标值 ----------------------------------

    def upsert_scalars(self, scalars: List[ScalarRecord]) -> None:
        """上报一组 ScalarRecord，记录标量指标值"""
        self._guard_upsert("upsert data error", lambda: self._upsert_scalars_dispatch(scalars))

    def _upsert_scalars_dispatch(self, scalars: List[ScalarRecord]) -> None:
        if self._mode == "online":
            return self._upsert_scalars_when_online(scalars)
        elif self._mode == "local":
            return self._upsert_scalars_when_local(scalars)
        elif self._mode == "offline":
            return self._upsert_scalars_when_offline(scalars)
        return self._upsert_scalars_when_disabled(scalars)

    def _upsert_scalars_when_disabled(self, scalars: List[ScalarRecord]) -> None: ...

    def _upsert_scalars_when_enabled(self, scalars: List[ScalarRecord]) -> None:
        raise NotImplementedError

    def _upsert_scalars_when_local(self, scalars: List[ScalarRecord]) -> None:
        return self._upsert_scalars_when_enabled(scalars)

    def _upsert_scalars_when_offline(self, scalars: List[ScalarRecord]) -> None:
        return self._upsert_scalars_when_enabled(scalars)

    def _upsert_scalars_when_online(self, scalars: List[ScalarRecord]) -> None:
        return self._upsert_scalars_when_enabled(scalars)

    # ---------------------------------- 媒体指标值 ----------------------------------

    def upsert_media(self, media: List[MediaRecord]) -> None:
        """上报一组 MediaRecord，记录媒体指标值"""
        self._guard_upsert("upsert data error", lambda: self._upsert_media_dispatch(media))

    def _upsert_media_dispatch(self, media: List[MediaRecord]) -> None:
        if self._mode == "online":
            return self._upsert_media_when_online(media)
        elif self._mode == "local":
            return self._upsert_media_when_local(media)
        elif self._mode == "offline":
            return self._upsert_media_when_offline(media)
        return self._upsert_media_when_disabled(media)

    def _upsert_media_when_disabled(self, media: List[MediaRecord]) -> None: ...

    def _upsert_media_when_enabled(self, media: List[MediaRecord]) -> None:
        raise NotImplementedError

    def _upsert_media_when_local(self, media: List[MediaRecord]) -> None:
        return self._upsert_media_when_enabled(media)

    def _upsert_media_when_offline(self, media: List[MediaRecord]) -> None:
        return self._upsert_media_when_enabled(media)

    def _upsert_media_when_online(self, media: List[MediaRecord]) -> None:
        return self._upsert_media_when_enabled(media)

    # ---------------------------------- 直方图指标值 ----------------------------------

    def upsert_histograms(self, histograms: List[HistogramRecord]) -> None:
        """上报一组 HistogramRecord，记录直方图指标值"""
        self._guard_upsert("upsert histograms error", lambda: self._upsert_histograms_dispatch(histograms))

    def _upsert_histograms_dispatch(self, histograms: List[HistogramRecord]) -> None:
        if self._mode == "online":
            return self._upsert_histograms_when_online(histograms)
        elif self._mode == "local":
            return self._upsert_histograms_when_local(histograms)
        elif self._mode == "offline":
            return self._upsert_histograms_when_offline(histograms)
        return self._upsert_histograms_when_disabled(histograms)

    def _upsert_histograms_when_disabled(self, histograms: List[HistogramRecord]) -> None: ...

    def _upsert_histograms_when_enabled(self, histograms: List[HistogramRecord]) -> None:
        raise NotImplementedError

    def _upsert_histograms_when_local(self, histograms: List[HistogramRecord]) -> None:
        return self._upsert_histograms_when_enabled(histograms)

    def _upsert_histograms_when_offline(self, histograms: List[HistogramRecord]) -> None:
        return self._upsert_histograms_when_enabled(histograms)

    def _upsert_histograms_when_online(self, histograms: List[HistogramRecord]) -> None:
        return self._upsert_histograms_when_enabled(histograms)

    # ---------------------------------- 终端输出 ----------------------------------

    def upsert_logs(self, logs: List[LogRecord]) -> None:
        """上报一组 LogRecord，记录用户终端输出"""
        self._guard_upsert("upsert logs error", lambda: self._upsert_logs_dispatch(logs))

    def _upsert_logs_dispatch(self, logs: List[LogRecord]) -> None:
        if self._mode == "online":
            return self._upsert_logs_when_online(logs)
        elif self._mode == "local":
            return self._upsert_logs_when_local(logs)
        elif self._mode == "offline":
            return self._upsert_logs_when_offline(logs)
        return self._upsert_logs_when_disabled(logs)

    def _upsert_logs_when_disabled(self, logs: List[LogRecord]) -> None: ...

    def _upsert_logs_when_enabled(self, logs: List[LogRecord]) -> None:
        raise NotImplementedError

    def _upsert_logs_when_local(self, logs: List[LogRecord]) -> None:
        return self._upsert_logs_when_enabled(logs)

    def _upsert_logs_when_offline(self, logs: List[LogRecord]) -> None:
        return self._upsert_logs_when_enabled(logs)

    def _upsert_logs_when_online(self, logs: List[LogRecord]) -> None:
        return self._upsert_logs_when_enabled(logs)

    # ---------------------------------- 文件保存 ----------------------------------

    def upsert_saves(self, saves: List[SaveRecord]) -> None:
        """上报一组 SaveRecord，记录用户通过 swanlab.save() 保存的文件"""
        self._guard_upsert("upsert saves error", lambda: self._upsert_saves_dispatch(saves))

    def _upsert_saves_dispatch(self, saves: List[SaveRecord]) -> None:
        if self._mode == "online":
            return self._upsert_saves_when_online(saves)
        elif self._mode == "local":
            return self._upsert_saves_when_local(saves)
        elif self._mode == "offline":
            return self._upsert_saves_when_offline(saves)
        return self._upsert_saves_when_disabled(saves)

    def _upsert_saves_when_disabled(self, saves: List[SaveRecord]) -> None: ...

    def _upsert_saves_when_enabled(self, saves: List[SaveRecord]) -> None:
        raise NotImplementedError

    def _upsert_saves_when_local(self, saves: List[SaveRecord]) -> None:
        return self._upsert_saves_when_enabled(saves)

    def _upsert_saves_when_offline(self, saves: List[SaveRecord]) -> None:
        return self._upsert_saves_when_enabled(saves)

    def _upsert_saves_when_online(self, saves: List[SaveRecord]) -> None:
        return self._upsert_saves_when_enabled(saves)

    # ---------------------------------- 通知运行结束 ----------------------------------

    def deliver_run_finish(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        """
        交付运行结束事件，同步事件，等待确认
        约定应该在此处完成Core相关组件的清理，在这里完成不同模式的结束函数分发
        """
        with safe.block(message="run finish error"):
            if self._mode == "online":
                return self._finish_when_online(finish_request)
            elif self._mode == "local":
                return self._finish_when_local(finish_request)
            elif self._mode == "offline":
                return self._finish_when_offline(finish_request)
            return self._finish_when_disabled()
        return DeliverRunFinishResponse(success=False, message="Failed to finish run")

    @staticmethod
    def _finish_when_disabled() -> DeliverRunFinishResponse:
        return DeliverRunFinishResponse(success=True, message="I'm a teapot.")

    def _finish_when_enabled(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        raise NotImplementedError

    def _finish_when_local(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        return self._finish_when_enabled(finish_request)

    def _finish_when_offline(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        return self._finish_when_enabled(finish_request)

    def _finish_when_online(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        return self._finish_when_enabled(finish_request)

    # ---------------------------------- 进度查询 ----------------------------------

    def get_operation_stats(self) -> GetOperationStatsResponse:
        """返回 Core 当前运行状态和上传进度快照，与 proto GetOperationStats RPC 一一对应
        目前设计上仅online模式支持
        """
        if self._mode != "online":
            return GetOperationStatsResponse(success=True, message="I'm a teapot.")
        with safe.block(message="get operation stats error"):
            return self._get_operation_when_online()
        return GetOperationStatsResponse(success=False, message="Failed to get operation stats with unknown error")

    @abstractmethod
    def _get_operation_when_online(self) -> GetOperationStatsResponse: ...

    def confirm_run_finish(self) -> ConfirmRunFinishResponse:
        """确认运行结束：等待上传排空、停止后台组件并上报最终 finish 状态。"""
        if self._mode == "disabled":
            return ConfirmRunFinishResponse(success=True, message="I'm a teapot.")
        with safe.block(message="confirm run finish error"):
            return self._confirm_finish_when_enabled()
        return ConfirmRunFinishResponse(success=False, message="Failed to confirm run finish with unknown error")

    @abstractmethod
    def _confirm_finish_when_enabled(self) -> ConfirmRunFinishResponse: ...

    # ---------------------------------- 生命周期回收 ----------------------------------

    def close(self) -> None:
        """正常关闭当前客户端持有的 Core 资源；幂等且不隐式 confirm，不抛出。

        所有权语义由实现与连接模式决定：
        - Owner Mode（默认）：关闭关联的 Core 进程与本地传输通道；
        - Detached Mode：仅释放本客户端的会话引用与本地连接，不关闭共享 Core 进程。
        """

    def abort(self, cause: Optional[BaseException] = None) -> None:
        """异常路径回收当前客户端持有的 Core 资源；幂等且不抛出。

        - Owner Mode（默认）：尽力通知 Core 退出并有界回收子进程；
        - Detached Mode：仅关闭本地连接（由服务端断连清理接管未释放会话），不影响共享 Core。
        """

    # ---------------------------------- 进程fork ----------------------------------

    @abstractmethod
    def fork(self) -> "CoreProtocol":
        """
        创建一个新的 CoreProtocol，此函数用于处理多进程fork的情况
        """
        ...


class NullCoreProtocol(CoreProtocol):
    """空 Core 实现：不启动进程、不发送 RPC。

    生命周期调用统一返回失败，Upsert 全部空操作；用于 fork child 等需要与真实
    Core 脱钩的场景，子类可通过 message 定制失败原因。
    """

    def __init__(self, mode: ModeType, *, message: str = "null core does not support this operation") -> None:
        super().__init__(mode)
        self._message = message

    # ---------------------------------- 实验开始 ----------------------------------

    def _start_when_enabled(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return DeliverRunStartResponse(success=False, message=self._message)

    # ---------------------------------- 数据上报：全部空操作 ----------------------------------

    def _upsert_columns_when_enabled(self, columns: List[ColumnRecord]) -> None:
        return None

    def _upsert_scalars_when_enabled(self, scalars: List[ScalarRecord]) -> None:
        return None

    def _upsert_media_when_enabled(self, media: List[MediaRecord]) -> None:
        return None

    def _upsert_histograms_when_enabled(self, histograms: List[HistogramRecord]) -> None:
        return None

    def _upsert_logs_when_enabled(self, logs: List[LogRecord]) -> None:
        return None

    def _upsert_saves_when_enabled(self, saves: List[SaveRecord]) -> None:
        return None

    # ---------------------------------- 通知运行结束 ----------------------------------

    def _finish_when_enabled(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        return DeliverRunFinishResponse(success=False, message=self._message)

    # ---------------------------------- 进度查询与确认 ----------------------------------

    def _get_operation_when_online(self) -> GetOperationStatsResponse:
        return GetOperationStatsResponse(success=False, message=self._message)

    def _confirm_finish_when_enabled(self) -> ConfirmRunFinishResponse:
        return ConfirmRunFinishResponse(success=False, message=self._message)

    # ---------------------------------- 进程 fork 与回收 ----------------------------------

    def fork(self) -> "CoreProtocol":
        """空 Core 没有可脱离的资源，返回自身。"""
        return self

    def close(self) -> None:
        """空操作。"""

    def abort(self, cause: Optional[BaseException] = None) -> None:
        """空操作。"""


_TERMINAL_STATS_MARKERS = ("SESSION_NOT_FOUND", "NOT_STARTED", "CLOSED", "status=NOT_FOUND")


def is_terminal_stats_error(response: GetOperationStatsResponse) -> bool:
    """判断 stats 失败是否属于终态。

    proto 还没有 reason 字段，CoreGo 会把 CoreGoError 的原因码写进 message；
    命中这些 token 说明 session 已经结束，继续轮询只会刷告警。
    """
    if response.success:
        return False
    message = response.message or ""
    return any(marker in message for marker in _TERMINAL_STATS_MARKERS)


class CoreSyncProtocol(ABC):
    """
    SwanLab Core Sync 协议
    负责完成Sync业务，设计理念与 core 类似
    """

    @abstractmethod
    def deliver_sync_start(self, start_request: DeliverSyncStartRequest) -> DeliverSyncStartResponse: ...

    @abstractmethod
    def deliver_sync_flush(self) -> DeliverSyncFlushResponse: ...

    @abstractmethod
    def get_operation_stats(self) -> GetOperationStatsResponse:
        """返回 sync 上传进度快照。"""
        ...

    @abstractmethod
    def confirm_sync_finish(self) -> ConfirmSyncFinishResponse: ...

    def close(self) -> None:
        """正常关闭并释放底层同步资源；默认空实现以兼容纯 Python sync。"""

    def abort(self, cause: Optional[BaseException] = None) -> None:
        """失败或中断路径回收底层同步资源；默认空实现以兼容纯 Python sync。"""
