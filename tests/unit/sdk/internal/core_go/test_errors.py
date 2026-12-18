"""
@author: Nexisato
@file: test_errors.py
@time: 2026/10/27
@description: CoreGoError / ReasonCode / reason_for_status 的单元测试。
"""

import pytest

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    CORE_ERROR_KIND_AUTH,
    CORE_ERROR_KIND_OTHER,
    CORE_ERROR_KIND_TRANSIENT,
)
from swanlab.sdk.internal.core_go.config import CoreGoError, ReasonCode, Stage, classify_start_error, reason_for_status


def test_error_str_includes_stage_reason_and_status_name():
    error = CoreGoError(
        Stage.RPC,
        ReasonCode.UNIMPLEMENTED,
        "UpsertScalars is not implemented yet",
        status_name="UNIMPLEMENTED",
        status_code=12,
        detail="server details",
    )

    assert str(error) == "[RPC/UNIMPLEMENTED] UpsertScalars is not implemented yet (status=UNIMPLEMENTED)"
    assert isinstance(error, Exception)
    assert error.args == ("UpsertScalars is not implemented yet",)


def test_error_str_without_status_name():
    error = CoreGoError(Stage.SPAWN, ReasonCode.BINARY_NOT_FOUND, "binary missing")

    assert str(error) == "[SPAWN/BINARY_NOT_FOUND] binary missing"


def test_error_to_dict_is_json_friendly():
    error = CoreGoError(
        Stage.PORT_FILE,
        ReasonCode.OWNERSHIP_MISMATCH,
        "pid mismatch",
        detail="stderr tail",
    )

    assert error.to_dict() == {
        "stage": "PORT_FILE",
        "reason": "OWNERSHIP_MISMATCH",
        "message": "pid mismatch",
        "status_name": None,
        "status_code": None,
        "detail": "stderr tail",
        "retryable": False,
        "too_large": False,
    }


def test_error_keeps_original_cause():
    cause = RuntimeError("boom")
    error = CoreGoError(Stage.CHANNEL, ReasonCode.RPC_UNAVAILABLE, "connect failed", cause=cause)

    assert error.__cause__ is cause


@pytest.mark.parametrize(
    "status_name, expected",
    [
        ("UNIMPLEMENTED", ReasonCode.UNIMPLEMENTED),
        ("UNAVAILABLE", ReasonCode.RPC_UNAVAILABLE),
        ("DEADLINE_EXCEEDED", ReasonCode.DEADLINE_EXCEEDED),
        ("FAILED_PRECONDITION", ReasonCode.FAILED_PRECONDITION),
        ("NOT_FOUND", ReasonCode.SESSION_NOT_FOUND),
        ("RESOURCE_EXHAUSTED", ReasonCode.RESOURCE_EXHAUSTED),
        ("INVALID_ARGUMENT", ReasonCode.INVALID_ARGUMENT),
        ("INTERNAL", ReasonCode.RPC_ERROR),
        ("CANCELED", ReasonCode.RPC_ERROR),
        ("UNAUTHENTICATED", ReasonCode.RPC_ERROR),
        ("", ReasonCode.RPC_ERROR),
    ],
)
def test_reason_for_status_mapping(status_name, expected):
    assert reason_for_status(status_name) is expected


def test_reason_for_status_is_case_insensitive():
    assert reason_for_status(" unimplemented ") is ReasonCode.UNIMPLEMENTED


@pytest.mark.parametrize(
    "reason, expected",
    [
        (ReasonCode.RESOURCE_EXHAUSTED, True),
        (ReasonCode.RPC_UNAVAILABLE, True),
        (ReasonCode.DEADLINE_EXCEEDED, True),
        (ReasonCode.CHANNEL_TIMEOUT, True),
        (ReasonCode.RPC_ERROR, False),
        (ReasonCode.INVALID_ARGUMENT, False),
        (ReasonCode.FAILED_PRECONDITION, False),
        (ReasonCode.UNIMPLEMENTED, False),
        (ReasonCode.SESSION_NOT_FOUND, False),
        (ReasonCode.NOT_STARTED, False),
        (ReasonCode.CLOSED, False),
    ],
)
def test_retryable_is_derived_from_reason(reason, expected):
    assert CoreGoError(Stage.RPC, reason, "boom").retryable is expected


def test_retryable_can_be_overridden():
    error = CoreGoError(Stage.RPC, ReasonCode.RESOURCE_EXHAUSTED, "boom", retryable=False)

    assert error.retryable is False


def test_error_is_core_protocol_error():
    from swanlab.sdk.protocol import CoreProtocolError

    assert isinstance(CoreGoError(Stage.RPC, ReasonCode.RPC_ERROR, "boom"), CoreProtocolError)


def test_import_core_go_does_not_load_grpc(run_python_isolated):
    """core_go 顶层导入不触发 grpc；用子进程避免测试自身提前加载。"""
    code = "import sys; import swanlab.sdk.internal.core_go; print('grpc' in sys.modules)"

    result = run_python_isolated(code)

    assert result.stdout.strip() == "False", result.stderr


@pytest.mark.parametrize(
    "stage, reason, status_name, expected",
    [
        (Stage.RUN_START, ReasonCode.RPC_UNAVAILABLE, "UNAVAILABLE", CORE_ERROR_KIND_TRANSIENT),
        (Stage.RUN_START, ReasonCode.DEADLINE_EXCEEDED, "DEADLINE_EXCEEDED", CORE_ERROR_KIND_TRANSIENT),
        (Stage.RUN_START, ReasonCode.RPC_UNAVAILABLE, " unavailable ", CORE_ERROR_KIND_TRANSIENT),
        # reason_for_status("UNAUTHENTICATED") 会落到 RPC_ERROR，分类必须只看 status_name
        (Stage.RUN_START, ReasonCode.RPC_ERROR, "UNAUTHENTICATED", CORE_ERROR_KIND_AUTH),
        (Stage.RUN_START, ReasonCode.RPC_ERROR, " unauthenticated ", CORE_ERROR_KIND_AUTH),
        (Stage.RUN_START, ReasonCode.RPC_ERROR, "INTERNAL", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.INVALID_ARGUMENT, "INVALID_ARGUMENT", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.SESSION_NOT_FOUND, "NOT_FOUND", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.FAILED_PRECONDITION, "FAILED_PRECONDITION", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.RESOURCE_EXHAUSTED, "RESOURCE_EXHAUSTED", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.RPC_ERROR, "CANCELED", CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.RUN_START_REJECTED, None, CORE_ERROR_KIND_OTHER),
        (Stage.RUN_START, ReasonCode.RUN_START_REJECTED, "", CORE_ERROR_KIND_OTHER),
        # 非 RUN_START 阶段即使带 UNAVAILABLE/DEADLINE_EXCEEDED/UNAUTHENTICATED 也必须归为 OTHER
        (Stage.CHANNEL, ReasonCode.RPC_UNAVAILABLE, "UNAVAILABLE", CORE_ERROR_KIND_OTHER),
        (Stage.CHANNEL, ReasonCode.DEADLINE_EXCEEDED, "DEADLINE_EXCEEDED", CORE_ERROR_KIND_OTHER),
        (Stage.SPINUP, ReasonCode.RPC_UNAVAILABLE, "UNAVAILABLE", CORE_ERROR_KIND_OTHER),
        (Stage.SPINUP, ReasonCode.RPC_ERROR, "UNAUTHENTICATED", CORE_ERROR_KIND_OTHER),
        (Stage.SPAWN, ReasonCode.BINARY_NOT_FOUND, None, CORE_ERROR_KIND_OTHER),
        (Stage.PORT_FILE, ReasonCode.PORT_FILE_TIMEOUT, None, CORE_ERROR_KIND_OTHER),
        (Stage.LIFECYCLE, ReasonCode.CLOSED, None, CORE_ERROR_KIND_OTHER),
        (Stage.RPC, ReasonCode.RPC_UNAVAILABLE, "UNAVAILABLE", CORE_ERROR_KIND_OTHER),
        (Stage.RUNTIME, ReasonCode.RUNTIME_UNAVAILABLE, None, CORE_ERROR_KIND_OTHER),
    ],
)
def test_classify_start_error(stage, reason, status_name, expected):
    error = CoreGoError(stage, reason, "boom", status_name=status_name)
    assert classify_start_error(error) == expected
