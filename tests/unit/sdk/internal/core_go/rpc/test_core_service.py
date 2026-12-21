"""
@author: Nexisato
@file: test_core_service.py
@time: 2026/10/27
@description: CoreServiceRpc 的 HTTP 路由、请求构造、session_id 与协议错误测试。
"""

from typing import Any, Optional, Type, TypeVar

import pytest
from google.protobuf.empty_pb2 import Empty

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    ConfirmRunFinishResponse,
    DeliverRunFinishRequest,
    DeliverRunFinishResponse,
    DeliverRunStartRequest,
    DeliverRunStartResponse,
    GetOperationStatsResponse,
    ResumeRunSessionResponse,
    SpinupServiceRequest,
    UpsertColumnsRequest,
    UpsertHistogramsRequest,
    UpsertLogsRequest,
    UpsertMediaRequest,
    UpsertSavesRequest,
    UpsertScalarsRequest,
)
from swanlab.proto.swanlab.metric.data.v1.data_pb2 import ScalarRecord
from swanlab.sdk.internal.core_go.config import (
    CONFIRM_TIMEOUT,
    RPC_TIMEOUT,
    RUN_FINISH_TIMEOUT,
    RUN_START_TIMEOUT,
    SESSION_RESUME_TIMEOUT,
    STATS_TIMEOUT,
    UPSERT_SAVES_TIMEOUT,
    UPSERT_TIMEOUT,
    CoreGoError,
    ReasonCode,
    Stage,
)
from swanlab.sdk.internal.core_go.rpc import CoreServiceRpc

_RespT = TypeVar("_RespT")


@pytest.fixture
def service(fake_rpc_channel):
    return CoreServiceRpc(fake_rpc_channel), fake_rpc_channel


def test_spinup_calls_channel_once(service):
    client, channel = service

    client.spinup()

    assert [call[0] for call in channel.calls] == ["/swanlab.grpc.core.v1.CoreService/SpinupService"]
    assert isinstance(channel.calls[0][1], SpinupServiceRequest)
    assert channel.stages == [Stage.SPINUP]


def test_teardown_uses_given_timeout(service):
    client, channel = service

    client.teardown(timeout=1.5)

    path, request, _, timeout = channel.calls[0]
    assert path == "/swanlab.grpc.core.v1.CoreService/TeardownService"
    assert timeout == 1.5
    assert request is not None
    assert channel.stages == [Stage.TEARDOWN]


def test_deliver_run_start_returns_session(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"] = DeliverRunStartResponse(
        success=True,
        session_id="s-1",
    )

    response = client.deliver_run_start(DeliverRunStartRequest())

    assert response.session_id == "s-1"
    assert [call[0] for call in channel.calls] == ["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"]


def test_deliver_run_start_rejected(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"] = DeliverRunStartResponse(
        success=False,
        message="bad run",
    )

    with pytest.raises(CoreGoError) as caught:
        client.deliver_run_start(DeliverRunStartRequest())

    assert caught.value.stage is Stage.RUN_START
    assert caught.value.reason is ReasonCode.RUN_START_REJECTED
    assert caught.value.message == "bad run"


def test_deliver_run_start_requires_session(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"] = DeliverRunStartResponse(
        success=True,
        session_id="",
    )

    with pytest.raises(CoreGoError) as caught:
        client.deliver_run_start(DeliverRunStartRequest())

    assert caught.value.reason is ReasonCode.PROTOCOL_VIOLATION


@pytest.mark.parametrize(
    "method_name, expected_path, request_type, field",
    [
        ("upsert_columns", "/swanlab.grpc.core.v1.CoreService/UpsertColumns", UpsertColumnsRequest, "columns"),
        ("upsert_scalars", "/swanlab.grpc.core.v1.CoreService/UpsertScalars", UpsertScalarsRequest, "data"),
        ("upsert_media", "/swanlab.grpc.core.v1.CoreService/UpsertMedia", UpsertMediaRequest, "data"),
        (
            "upsert_histograms",
            "/swanlab.grpc.core.v1.CoreService/UpsertHistograms",
            UpsertHistogramsRequest,
            "data",
        ),
        ("upsert_logs", "/swanlab.grpc.core.v1.CoreService/UpsertLogs", UpsertLogsRequest, "logs"),
        ("upsert_saves", "/swanlab.grpc.core.v1.CoreService/UpsertSaves", UpsertSavesRequest, "saves"),
    ],
)
def test_upsert_attaches_session_id(service, method_name, expected_path, request_type, field):
    client, channel = service

    getattr(client, method_name)([], "s-1")

    path, request, response_type, _ = channel.calls[0]
    assert path == expected_path
    assert isinstance(request, request_type)
    assert response_type is Empty
    assert request.session_id == "s-1"
    assert list(getattr(request, field)) == []


def test_upsert_epoch_and_explicit_batch_id(service):
    client, channel = service
    records = [ScalarRecord(key="loss", step=1, value={"number": 0.5})]

    client.upsert_scalars(records, "s-1", epoch=2, batch_id="idem-1")
    client.upsert_scalars(records, "s-1", epoch=3, batch_id="idem-2")

    first = channel.calls[0][1]
    second = channel.calls[1][1]
    assert first.session_epoch == 2
    assert second.session_epoch == 3
    assert first.batch_id == "idem-1"
    assert second.batch_id == "idem-2"


def test_deliver_run_finish_sets_session_id(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunFinish"] = DeliverRunFinishResponse(success=True)
    request = DeliverRunFinishRequest()

    client.deliver_run_finish(request, "s-1")

    assert request.session_id == "s-1"


def test_finish_and_confirm_attach_session_epoch(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunFinish"] = DeliverRunFinishResponse(success=True)
    channel.responses["/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish"] = ConfirmRunFinishResponse(success=True)
    request = DeliverRunFinishRequest()

    client.deliver_run_finish(request, "s-1", epoch=4)
    client.confirm_run_finish("s-1", epoch=4)

    assert request.session_epoch == 4
    confirm_request = channel.calls[1][1]
    assert confirm_request.session_id == "s-1"
    assert confirm_request.session_epoch == 4


def test_deliver_run_finish_rejected(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunFinish"] = DeliverRunFinishResponse(
        success=False,
        message="still running",
    )

    with pytest.raises(CoreGoError) as caught:
        client.deliver_run_finish(DeliverRunFinishRequest(), "s-1")

    assert caught.value.reason is ReasonCode.RUN_FINISH_REJECTED
    assert caught.value.retryable is False


def test_get_operation_stats_rejected(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/GetOperationStats"] = GetOperationStatsResponse(
        success=False,
        message="no such session",
    )

    with pytest.raises(CoreGoError) as caught:
        client.get_operation_stats("s-1")

    assert caught.value.reason is ReasonCode.PROTOCOL_VIOLATION


def test_resume_run_session_uses_token_and_timeout(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/ResumeRunSession"] = ResumeRunSessionResponse(
        success=True, epoch=3, lease_ttl_ms=1_800_000
    )

    response = client.resume_run_session("s-1", "secret-token")

    path, request, response_type, timeout = channel.calls[0]
    assert path == "/swanlab.grpc.core.v1.CoreService/ResumeRunSession"
    assert request.session_id == "s-1"
    assert request.resume_token == "secret-token"
    assert response_type is ResumeRunSessionResponse
    assert timeout == SESSION_RESUME_TIMEOUT
    assert response.epoch == 3


def test_confirm_run_finish_rejected(service):
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish"] = ConfirmRunFinishResponse(
        success=False,
        message="not finished",
    )

    with pytest.raises(CoreGoError) as caught:
        client.confirm_run_finish("s-1")

    assert caught.value.reason is ReasonCode.RUN_FINISH_REJECTED
    # success=false 是确定性拒绝；可重试失败由 Core 返回 UNAVAILABLE。
    assert caught.value.retryable is False


def test_method_timeouts_match_semantics(service):
    """start / upsert / stats / finish / confirm 各自使用语义匹配且互不相同的超时。"""
    client, channel = service
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"] = DeliverRunStartResponse(
        success=True,
        session_id="s-1",
    )
    channel.responses["/swanlab.grpc.core.v1.CoreService/DeliverRunFinish"] = DeliverRunFinishResponse(success=True)
    channel.responses["/swanlab.grpc.core.v1.CoreService/GetOperationStats"] = GetOperationStatsResponse(success=True)
    channel.responses["/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish"] = ConfirmRunFinishResponse(success=True)

    client.deliver_run_start(DeliverRunStartRequest())
    client.upsert_scalars([], "s-1")
    client.upsert_saves([], "s-1")
    client.deliver_run_finish(DeliverRunFinishRequest(), "s-1")
    client.get_operation_stats("s-1")
    client.confirm_run_finish("s-1")

    timeouts = {path: timeout for path, _, _, timeout in channel.calls}
    assert timeouts["/swanlab.grpc.core.v1.CoreService/DeliverRunStart"] == RUN_START_TIMEOUT
    assert timeouts["/swanlab.grpc.core.v1.CoreService/UpsertScalars"] == UPSERT_TIMEOUT
    assert timeouts["/swanlab.grpc.core.v1.CoreService/UpsertSaves"] == UPSERT_SAVES_TIMEOUT
    assert timeouts["/swanlab.grpc.core.v1.CoreService/DeliverRunFinish"] == RUN_FINISH_TIMEOUT
    assert timeouts["/swanlab.grpc.core.v1.CoreService/GetOperationStats"] == STATS_TIMEOUT
    assert timeouts["/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish"] == CONFIRM_TIMEOUT
    assert len(set(timeouts.values())) == len(timeouts)


def test_unimplemented_is_not_rewritten():
    class ErrorChannel:
        def call(
            self,
            path: str,
            request: Any,
            response_type: Type[_RespT],
            timeout: Optional[float] = RPC_TIMEOUT,
            *,
            stage: Any = Stage.RPC,
        ) -> _RespT:
            raise CoreGoError(
                Stage.RPC,
                ReasonCode.UNIMPLEMENTED,
                "UpsertScalars is not implemented yet",
                status_name="UNIMPLEMENTED",
                status_code=12,
            )

    client = CoreServiceRpc(ErrorChannel())

    with pytest.raises(CoreGoError) as caught:
        client.upsert_scalars([], "s-1")

    assert caught.value.reason is ReasonCode.UNIMPLEMENTED
    assert caught.value.status_name == "UNIMPLEMENTED"
    assert caught.value.status_code == 12
