"""
@author: Nexisato
@file: core_service.py
@time: 2026/10/27 15:40
@description: CoreService 的 RPC 封装。

构造 protobuf 请求并复用 Channel 的超时头与错误映射。
所有 run 级方法显式携带 session_id；每个方法只调用一次 channel，
不重试、不重连，success=False 在这里转成协议错误。
"""

from typing import List, Optional

from google.protobuf.empty_pb2 import Empty

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    ConfirmRunFinishRequest,
    ConfirmRunFinishResponse,
    DeliverRunFinishRequest,
    DeliverRunFinishResponse,
    DeliverRunStartRequest,
    DeliverRunStartResponse,
    GetOperationStatsRequest,
    GetOperationStatsResponse,
    ResumeRunSessionRequest,
    ResumeRunSessionResponse,
    SpinupServiceRequest,
    SpinupServiceResponse,
    TeardownServiceRequest,
    TeardownServiceResponse,
    UpsertColumnsRequest,
    UpsertHistogramsRequest,
    UpsertLogsRequest,
    UpsertMediaRequest,
    UpsertSavesRequest,
    UpsertScalarsRequest,
)
from swanlab.proto.swanlab.metric.column.v1.column_pb2 import ColumnRecord
from swanlab.proto.swanlab.metric.data.v1.data_pb2 import HistogramRecord, MediaRecord, ScalarRecord
from swanlab.proto.swanlab.save.v1.save_pb2 import SaveRecord
from swanlab.proto.swanlab.terminal.v1.log_pb2 import LogRecord
from swanlab.sdk.internal.core_go.config import (
    CONFIRM_TIMEOUT,
    RPC_TIMEOUT,
    RUN_FINISH_TIMEOUT,
    RUN_START_TIMEOUT,
    SESSION_RESUME_TIMEOUT,
    STATS_TIMEOUT,
    TEARDOWN_TIMEOUT,
    UPSERT_SAVES_TIMEOUT,
    UPSERT_TIMEOUT,
    CoreGoError,
    ReasonCode,
    Stage,
)
from swanlab.sdk.internal.core_go.rpc.common import call_checked
from swanlab.sdk.typings.core_go import RpcChannelType

__all__ = ["CoreServiceRpc"]

_CORE_SERVICE_PREFIX = "/swanlab.grpc.core.v1.CoreService/"

_SPINUP_SERVICE_PATH = f"{_CORE_SERVICE_PREFIX}SpinupService"
_TEARDOWN_SERVICE_PATH = f"{_CORE_SERVICE_PREFIX}TeardownService"
_DELIVER_RUN_START_PATH = f"{_CORE_SERVICE_PREFIX}DeliverRunStart"
_UPSERT_COLUMNS_PATH = f"{_CORE_SERVICE_PREFIX}UpsertColumns"
_UPSERT_SCALARS_PATH = f"{_CORE_SERVICE_PREFIX}UpsertScalars"
_UPSERT_MEDIA_PATH = f"{_CORE_SERVICE_PREFIX}UpsertMedia"
_UPSERT_HISTOGRAMS_PATH = f"{_CORE_SERVICE_PREFIX}UpsertHistograms"
_UPSERT_LOGS_PATH = f"{_CORE_SERVICE_PREFIX}UpsertLogs"
_UPSERT_SAVES_PATH = f"{_CORE_SERVICE_PREFIX}UpsertSaves"
_DELIVER_RUN_FINISH_PATH = f"{_CORE_SERVICE_PREFIX}DeliverRunFinish"
_GET_OPERATION_STATS_PATH = f"{_CORE_SERVICE_PREFIX}GetOperationStats"
_CONFIRM_RUN_FINISH_PATH = f"{_CORE_SERVICE_PREFIX}ConfirmRunFinish"
_RESUME_RUN_SESSION_PATH = f"{_CORE_SERVICE_PREFIX}ResumeRunSession"


class CoreServiceRpc:
    """CoreService 的强类型薄封装，不持有 channel 生命周期。"""

    def __init__(self, channel: RpcChannelType) -> None:
        self._channel = channel

    def spinup(self) -> None:
        """把服务从 NOT_READY 推进到 READY；READY 下幂等。"""
        self._channel.call(
            _SPINUP_SERVICE_PATH,
            SpinupServiceRequest(),
            SpinupServiceResponse,
            timeout=RPC_TIMEOUT,
            stage=Stage.SPINUP,
        )

    def teardown(self, timeout: float = TEARDOWN_TIMEOUT) -> None:
        """请求关闭整个 core；只发请求，不等进程退出（回收由 launcher 负责）。"""
        self._channel.call(
            _TEARDOWN_SERVICE_PATH,
            TeardownServiceRequest(),
            TeardownServiceResponse,
            timeout=timeout,
            stage=Stage.TEARDOWN,
        )

    def deliver_run_start(
        self, request: DeliverRunStartRequest, *, timeout: float = RUN_START_TIMEOUT
    ) -> DeliverRunStartResponse:
        """创建 run session，返回包含非空 session_id 的响应。"""
        response = call_checked(
            self._channel,
            _DELIVER_RUN_START_PATH,
            request,
            DeliverRunStartResponse,
            timeout=timeout,
            stage=Stage.RUN_START,
            reject_reason=ReasonCode.RUN_START_REJECTED,
            default_message="DeliverRunStart rejected",
        )
        if not response.session_id:
            raise CoreGoError(
                Stage.RUN_START,
                ReasonCode.PROTOCOL_VIOLATION,
                "DeliverRunStart returned an empty session_id",
            )
        return response

    def upsert_columns(
        self,
        columns: List[ColumnRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_COLUMNS_PATH,
            UpsertColumnsRequest(
                columns=columns,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_TIMEOUT,
        )

    def upsert_scalars(
        self,
        scalars: List[ScalarRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_SCALARS_PATH,
            UpsertScalarsRequest(
                data=scalars,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_TIMEOUT,
        )

    def upsert_media(
        self,
        media: List[MediaRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_MEDIA_PATH,
            UpsertMediaRequest(
                data=media,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_TIMEOUT,
        )

    def upsert_histograms(
        self,
        histograms: List[HistogramRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_HISTOGRAMS_PATH,
            UpsertHistogramsRequest(
                data=histograms,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_TIMEOUT,
        )

    def upsert_logs(
        self,
        logs: List[LogRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_LOGS_PATH,
            UpsertLogsRequest(
                logs=logs,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_TIMEOUT,
        )

    def upsert_saves(
        self,
        saves: List[SaveRecord],
        session_id: str,
        *,
        epoch: int = 0,
        batch_id: Optional[str] = None,
    ) -> None:
        self._channel.call(
            _UPSERT_SAVES_PATH,
            UpsertSavesRequest(
                saves=saves,
                session_id=session_id,
                session_epoch=epoch,
                batch_id=batch_id or "",
            ),
            Empty,
            timeout=UPSERT_SAVES_TIMEOUT,
        )

    def deliver_run_finish(
        self,
        request: DeliverRunFinishRequest,
        session_id: str,
        *,
        epoch: int = 0,
    ) -> DeliverRunFinishResponse:
        """交付 run 结束事件；调用方随后用 stats 轮询到 FINISHED。"""
        request.session_id = session_id
        request.session_epoch = epoch
        return call_checked(
            self._channel,
            _DELIVER_RUN_FINISH_PATH,
            request,
            DeliverRunFinishResponse,
            timeout=RUN_FINISH_TIMEOUT,
            stage=Stage.RPC,
            reject_reason=ReasonCode.RUN_FINISH_REJECTED,
            default_message="DeliverRunFinish rejected",
        )

    def get_operation_stats(self, session_id: str) -> GetOperationStatsResponse:
        return call_checked(
            self._channel,
            _GET_OPERATION_STATS_PATH,
            GetOperationStatsRequest(session_id=session_id),
            GetOperationStatsResponse,
            timeout=STATS_TIMEOUT,
            reject_reason=ReasonCode.PROTOCOL_VIOLATION,
            default_message="GetOperationStats rejected",
        )

    def resume_run_session(self, session_id: str, resume_token: str) -> ResumeRunSessionResponse:
        """用恢复凭证在新控制连接上重新附着 session。"""
        return call_checked(
            self._channel,
            _RESUME_RUN_SESSION_PATH,
            ResumeRunSessionRequest(session_id=session_id, resume_token=resume_token),
            ResumeRunSessionResponse,
            timeout=SESSION_RESUME_TIMEOUT,
            reject_reason=ReasonCode.PROTOCOL_VIOLATION,
            default_message="ResumeRunSession rejected",
        )

    def confirm_run_finish(self, session_id: str, *, epoch: int = 0) -> ConfirmRunFinishResponse:
        """释放 run session；不关闭服务端进程。"""
        return call_checked(
            self._channel,
            _CONFIRM_RUN_FINISH_PATH,
            ConfirmRunFinishRequest(session_id=session_id, session_epoch=epoch),
            ConfirmRunFinishResponse,
            timeout=CONFIRM_TIMEOUT,
            reject_reason=ReasonCode.RUN_FINISH_REJECTED,
            default_message="ConfirmRunFinish rejected",
        )
