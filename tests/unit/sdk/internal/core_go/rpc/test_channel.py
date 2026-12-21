"""
@author: Nexisato
@file: test_channel.py
@time: 2026/10/27
@description: HTTP/1.1 Channel 的 UDS/TCP 连接、Keep-Alive 双连接生命周期、超时与状态映射测试。
"""

import contextlib
import http.server
import json
import os
import socket
import socketserver
import tempfile
import threading
import time
from typing import Callable, Dict, List, Optional, Tuple

import pytest
from google.protobuf.empty_pb2 import Empty

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    ConfirmRunFinishRequest,
    ConfirmRunFinishResponse,
    DeliverRunFinishRequest,
    DeliverRunFinishResponse,
    DeliverRunStartRequest,
    DeliverRunStartResponse,
    GetOperationStatsResponse,
    ResumeRunSessionResponse,
    SpinupServiceRequest,
    SpinupServiceResponse,
    UpsertScalarsRequest,
)
from swanlab.proto.swanlab.grpc.core.v1.sync_pb2 import (
    ConfirmSyncFinishResponse,
    DeliverSyncFlushResponse,
    DeliverSyncStartRequest,
    DeliverSyncStartResponse,
)
from swanlab.sdk.internal.core_go.config import MAX_MESSAGE_BYTES, CoreGoError, ReasonCode, Stage
from swanlab.sdk.internal.core_go.rpc import Channel, CoreServiceRpc, CoreSyncRpc
from swanlab.sdk.internal.core_go.rpc import channel as channel_module
from swanlab.sdk.internal.core_go.runtime import Endpoint

_SPINUP_PATH = "/swanlab.grpc.core.v1.CoreService/SpinupService"
_UPSERT_SCALARS_PATH = "/swanlab.grpc.core.v1.CoreService/UpsertScalars"
_CONFIRM_PATH = "/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish"

EXPECTED_ALL_RPC_PATHS = sorted(
    [
        "/swanlab.grpc.core.v1.CoreService/SpinupService",
        "/swanlab.grpc.core.v1.CoreService/TeardownService",
        "/swanlab.grpc.core.v1.CoreService/DeliverRunStart",
        "/swanlab.grpc.core.v1.CoreService/UpsertColumns",
        "/swanlab.grpc.core.v1.CoreService/UpsertScalars",
        "/swanlab.grpc.core.v1.CoreService/UpsertMedia",
        "/swanlab.grpc.core.v1.CoreService/UpsertHistograms",
        "/swanlab.grpc.core.v1.CoreService/UpsertLogs",
        "/swanlab.grpc.core.v1.CoreService/UpsertSaves",
        "/swanlab.grpc.core.v1.CoreService/DeliverRunFinish",
        "/swanlab.grpc.core.v1.CoreService/GetOperationStats",
        "/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish",
        "/swanlab.grpc.core.v1.CoreService/ResumeRunSession",
        "/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncStart",
        "/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncFlush",
        "/swanlab.grpc.core.v1.CoreSyncService/GetOperationStats",
        "/swanlab.grpc.core.v1.CoreSyncService/ConfirmSyncFinish",
    ]
)

HttpResponder = Callable[[str, Dict[str, str], bytes], Tuple[int, Dict[str, str], bytes]]


class _RecordingServer:
    """支持 TCP 与 UDS 的轻量 HTTP/1.1 Keep-Alive 测试服务器，精确统计连接与请求。"""

    def __init__(self, responder: HttpResponder, unix_path: Optional[str] = None) -> None:
        self._responder = responder
        self.unix_path = unix_path
        self.connections: List[int] = []
        self.requests: List[Tuple[int, str, Dict[str, str], bytes]] = []
        self._conn_seq = 0
        self._lock = threading.Lock()
        self._server = self._make_server()
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)

    def _make_server(self):
        parent = self

        class Handler(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def setup(self) -> None:
                super().setup()
                with parent._lock:
                    parent._conn_seq += 1
                    self._conn_id = parent._conn_seq
                    parent.connections.append(self._conn_id)

            def do_POST(self) -> None:  # noqa: N802 - stdlib BaseHTTPRequestHandler naming
                length = int(self.headers.get("Content-Length") or "0")
                body = self.rfile.read(length) if length > 0 else b""
                headers = {k.lower(): v for k, v in self.headers.items()}
                with parent._lock:
                    parent.requests.append((self._conn_id, self.path, headers, body))

                status, resp_headers, resp_body = parent._responder(self.path, headers, body)
                self.send_response(status)
                for key, val in resp_headers.items():
                    self.send_header(key, val)
                self.send_header("Content-Length", str(len(resp_body)))
                self.end_headers()
                if resp_body:
                    self.wfile.write(resp_body)
                if resp_headers.get("Connection", "").lower() == "close":
                    self.close_connection = True

            def log_message(self, format: str, *args) -> None:  # noqa: A002
                return

        if self.unix_path is not None:

            class UnixHTTPServer(socketserver.ThreadingMixIn, socketserver.UnixStreamServer):
                daemon_threads = True

            return UnixHTTPServer(self.unix_path, Handler)

        class TCPHTTPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
            daemon_threads = True

        return TCPHTTPServer(("127.0.0.1", 0), Handler)

    @property
    def port(self) -> int:
        addr = self._server.server_address
        assert isinstance(addr, tuple)
        return int(addr[1])

    def start(self) -> "_RecordingServer":
        self._thread.start()
        return self

    def close(self) -> None:
        self._server.shutdown()
        self._server.server_close()
        self._thread.join(timeout=2.0)


@contextlib.contextmanager
def _http_server(responder: HttpResponder, unix_path: Optional[str] = None):
    srv = _RecordingServer(responder, unix_path=unix_path).start()
    try:
        yield srv
    finally:
        srv.close()


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return sock.getsockname()[1]


def test_rpc_package_and_channel_do_not_load_grpc(run_python_isolated):
    """rpc 包与 Channel 仅使用标准库 http.client，不导入 grpcio。"""
    code = (
        "import sys; import swanlab.sdk.internal.core_go.rpc; "
        "from swanlab.sdk.internal.core_go.rpc import Channel; "
        "print('grpc' in sys.modules, 'pb2_grpc' in ' '.join(sys.modules))"
    )
    result = run_python_isolated(code)

    assert result.stdout.strip() == "False False", result.stderr


def test_channel_open_refused_maps_to_rpc_unavailable():
    endpoint = Endpoint(kind="tcp", pid=os.getpid(), tcp_port=_free_port())

    with pytest.raises(CoreGoError) as caught:
        # Windows 回环未监听端口的 TCP SYN 重试约 1–2s 才返回 WSAECONNREFUSED，超时需大于该窗口
        Channel.open(endpoint, timeout=5.0)

    assert caught.value.stage is Stage.CHANNEL
    assert caught.value.reason is ReasonCode.RPC_UNAVAILABLE
    assert caught.value.retryable is True


def test_channel_open_timeout_maps_to_channel_timeout(monkeypatch):
    def timeout_connect(self):
        raise socket.timeout("connect timed out")

    monkeypatch.setattr(channel_module.http.client.HTTPConnection, "connect", timeout_connect)
    endpoint = Endpoint(kind="tcp", pid=os.getpid(), tcp_port=1)

    with pytest.raises(CoreGoError) as caught:
        Channel.open(endpoint, timeout=0.2)

    assert caught.value.stage is Stage.CHANNEL
    assert caught.value.reason is ReasonCode.CHANNEL_TIMEOUT
    assert caught.value.retryable is True


def test_channel_open_non_positive_timeout_maps_to_channel_timeout():
    endpoint = Endpoint(kind="tcp", pid=os.getpid(), tcp_port=1)

    with pytest.raises(CoreGoError) as caught:
        Channel.open(endpoint, timeout=0.0)

    assert caught.value.stage is Stage.CHANNEL
    assert caught.value.reason is ReasonCode.CHANNEL_TIMEOUT


@pytest.mark.parametrize(
    "endpoint, expected_msg",
    [
        (Endpoint(kind="unix", pid=1, unix_path=None), "unix_path"),
        (Endpoint(kind="tcp", pid=1, tcp_port=None), "tcp_port"),
        (Endpoint(kind="weird", pid=1), "unsupported endpoint kind"),
    ],
)
def test_channel_open_invalid_endpoint_maps_to_local_error(endpoint, expected_msg):
    with pytest.raises(CoreGoError) as caught:
        Channel.open(endpoint, timeout=0.2)

    assert caught.value.stage is Stage.CHANNEL
    assert caught.value.reason is ReasonCode.RPC_LOCAL_ERROR
    assert caught.value.retryable is False
    assert expected_msg in caught.value.message


@pytest.mark.skipif(not hasattr(socket, "AF_UNIX"), reason="AF_UNIX requires POSIX")
def test_channel_unix_socket_roundtrip_and_keepalive():
    def responder(path, headers, body):
        assert headers["content-type"] == "application/proto"
        assert headers["x-swanlab-timeout-ms"] == "2000"
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    # macOS AF_UNIX 路径长度上限为 104 字节，pytest tmp_path 可能超限，使用短临时目录。
    with tempfile.TemporaryDirectory(prefix="sl_") as short_dir:
        sock_path = os.path.join(short_dir, "core.sock")
        with _http_server(responder, unix_path=sock_path) as srv:
            endpoint = Endpoint(kind="unix", pid=os.getpid(), unix_path=sock_path)
            channel = Channel.open(endpoint, timeout=1.0)
            try:
                resp1 = channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=2.0)
                resp2 = channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=2.0)
                assert isinstance(resp1, SpinupServiceResponse)
                assert isinstance(resp2, SpinupServiceResponse)
                assert len(srv.connections) == 1
                assert len(srv.requests) == 2
            finally:
                channel.close()


def test_channel_open_ignores_http_proxy_env_on_loopback(monkeypatch):
    monkeypatch.setenv("http_proxy", "http://127.0.0.1:1")
    monkeypatch.setenv("HTTP_PROXY", "http://127.0.0.1:1")
    monkeypatch.delenv("no_proxy", raising=False)
    monkeypatch.delenv("NO_PROXY", raising=False)

    def responder(path, headers, body):
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
        finally:
            channel.close()


def test_channel_dual_connections_lazy_data_and_reuse():
    """open() 只建控制连接；首次 Upsert* 才懒建数据连接并持续复用。"""

    def responder(path, headers, body):
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            # 多次控制请求共用第 1 条连接
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            channel.call(
                _CONFIRM_PATH, ConfirmRunFinishRequest(session_id="s-1"), ConfirmRunFinishResponse, timeout=None
            )
            assert len(srv.connections) == 1

            # 首次数据请求才建第 2 条连接，后续数据请求复用它
            channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert len(srv.connections) == 2
            assert [req[0] for req in srv.requests] == [1, 1, 2, 2]
        finally:
            channel.close()


def test_channel_rejects_oversized_request_before_send():
    called = []

    def responder(path, headers, body):
        called.append(path)
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            # 先完成一次控制调用，确保控制连接已被服务端接入，消除并发调度竞态
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            with pytest.raises(CoreGoError) as caught:
                channel.call(_UPSERT_SCALARS_PATH, b"x" * (MAX_MESSAGE_BYTES + 1), Empty, timeout=0.5)
            assert channel._data_conn is None
        finally:
            channel.close()

    assert called == [_SPINUP_PATH]
    assert len(srv.connections) == 1  # 未懒建数据连接
    assert caught.value.reason is ReasonCode.REQUEST_TOO_LARGE
    assert caught.value.retryable is False
    assert caught.value.too_large is True


@pytest.mark.parametrize(
    ("http_status", "rpc_code", "numeric_code", "expected_reason", "expected_retryable"),
    [
        (503, "UNAVAILABLE", 14, ReasonCode.RPC_UNAVAILABLE, True),
        (501, "UNIMPLEMENTED", 12, ReasonCode.UNIMPLEMENTED, False),
        (404, "NOT_FOUND", 5, ReasonCode.SESSION_NOT_FOUND, False),
        (504, "DEADLINE_EXCEEDED", 4, ReasonCode.DEADLINE_EXCEEDED, True),
        (401, "UNAUTHENTICATED", 16, ReasonCode.RPC_ERROR, False),
        (429, "RESOURCE_EXHAUSTED", 8, ReasonCode.RESOURCE_EXHAUSTED, True),
    ],
)
def test_channel_maps_json_rpc_errors_and_preserves_keepalive(
    http_status,
    rpc_code,
    numeric_code,
    expected_reason,
    expected_retryable,
):
    call_count = 0

    def responder(path, headers, body):
        nonlocal call_count
        call_count += 1
        if call_count == 1:
            payload = json.dumps(
                {"code": rpc_code, "numeric_code": numeric_code, "message": f"server {rpc_code}"}
            ).encode("utf-8")
            return http_status, {"Content-Type": "application/json"}, payload
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            with pytest.raises(CoreGoError) as caught:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            # Keep-Alive 连接必须仍然完整可用，下一次请求直接复用同一条连接。
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
        finally:
            channel.close()

    error = caught.value
    assert error.stage is Stage.RPC
    assert error.reason is expected_reason
    assert error.status_name == rpc_code
    assert error.status_code == numeric_code
    assert error.retryable is expected_retryable
    assert len(srv.connections) == 1
    assert len(srv.requests) == 2


def test_channel_413_maps_to_too_large_and_reconnects_data_connection():
    calls = 0

    def responder(path, headers, body):
        nonlocal calls
        calls += 1
        if calls == 1:
            payload = json.dumps(
                {"code": "RESOURCE_EXHAUSTED", "numeric_code": 8, "message": "request size exceeds limit"}
            ).encode("utf-8")
            return 413, {"Content-Type": "application/json", "Connection": "close"}, payload
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            with pytest.raises(CoreGoError) as caught:
                channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert caught.value.reason is ReasonCode.REQUEST_TOO_LARGE
            assert caught.value.too_large is True
            assert caught.value.retryable is False

            # 413 带 Connection: close 关闭旧数据连接后，下次 Upsert 自动重建第 3 条连接。
            channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert len(srv.connections) == 3
            assert [req[0] for req in srv.requests] == [2, 3]
        finally:
            channel.close()


def test_channel_non_json_error_falls_back_to_http_status():
    def responder(path, headers, body):
        return 503, {"Content-Type": "text/plain"}, b"upstream unavailable"

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            with pytest.raises(CoreGoError) as caught:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
        finally:
            channel.close()

    assert caught.value.reason is ReasonCode.RPC_UNAVAILABLE
    assert caught.value.status_name == "UNAVAILABLE"
    assert caught.value.status_code == 14
    assert "upstream unavailable" in caught.value.message


def test_channel_timeout_none_omits_header_and_clears_socket_timeout(monkeypatch):
    monkeypatch.setattr(channel_module, "_SOCKET_TIMEOUT_GRACE", 0.05)

    def responder(path, headers, body):
        if headers.get("x-swanlab-timeout-ms") is None:
            time.sleep(0.15)
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            # 先把控制连接 socket timeout 设成很短的 0.06s
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=0.01)
            # 再发 Confirm (timeout=None)，必须清除已有 socket 上的短超时，等待 0.15s 不超时
            channel.call(
                _CONFIRM_PATH, ConfirmRunFinishRequest(session_id="s-1"), ConfirmRunFinishResponse, timeout=None
            )
        finally:
            channel.close()

    assert srv.requests[0][2]["x-swanlab-timeout-ms"] == "10"
    assert "x-swanlab-timeout-ms" not in srv.requests[1][2]


def test_channel_control_socket_timeout_does_not_reconnect(monkeypatch):
    monkeypatch.setattr(channel_module, "_SOCKET_TIMEOUT_GRACE", 0.02)

    def responder(path, headers, body):
        time.sleep(0.2)
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            with pytest.raises(CoreGoError) as first_err:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=0.01)
            with pytest.raises(CoreGoError) as second_err:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
        finally:
            channel.close()

    assert first_err.value.reason is ReasonCode.DEADLINE_EXCEEDED
    assert first_err.value.status_name == "DEADLINE_EXCEEDED"
    assert second_err.value.reason is ReasonCode.RPC_UNAVAILABLE
    assert second_err.value.status_name == "UNAVAILABLE"
    assert len(srv.connections) == 1


def test_channel_stats_timeout_only_discards_stats_connection(monkeypatch):
    """状态查询超时只丢弃 stats 连接，绑定 session 的控制连接与数据面不受影响。"""
    monkeypatch.setattr(channel_module, "_SOCKET_TIMEOUT_GRACE", 0.02)

    def responder(path, headers, body):
        if path.endswith("/GetOperationStats"):
            time.sleep(0.2)
            return (
                200,
                {"Content-Type": "application/proto"},
                GetOperationStatsResponse(success=True).SerializeToString(),
            )
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            original_control = channel._control_conn
            assert original_control is not None

            with pytest.raises(CoreGoError) as caught:
                channel.call(
                    "/swanlab.grpc.core.v1.CoreService/GetOperationStats",
                    b"",
                    GetOperationStatsResponse,
                    timeout=0.01,
                )
            assert caught.value.reason is ReasonCode.DEADLINE_EXCEEDED
            assert channel._control_conn is original_control
            assert channel._stats_conn is None

            # 控制连接仍可继续使用，不会被状态查询超时连带关闭。
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            assert len(srv.connections) == 2
            assert [req[0] for req in srv.requests] == [1, 2, 1]
        finally:
            channel.close()


def test_channel_data_connection_reconnects_after_remote_disconnect():
    calls = 0

    def responder(path, headers, body):
        nonlocal calls
        calls += 1
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            # 第一次成功建立数据连接并复用
            channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert len(srv.connections) == 2

            # 模拟数据连接意外断开（发送坏 socket / RemoteDisconnected）
            with channel._data_lock:
                assert channel._data_conn is not None
                assert channel._data_conn.sock is not None
                channel._data_conn.sock.close()

            with pytest.raises(CoreGoError) as caught:
                channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert caught.value.reason is ReasonCode.RPC_UNAVAILABLE

            # 下一次 Upsert 自动重建第 3 条数据连接并成功
            channel.call(_UPSERT_SCALARS_PATH, UpsertScalarsRequest(session_id="s-1"), Empty, timeout=1.0)
            assert len(srv.connections) == 3
        finally:
            channel.close()


def test_channel_close_is_idempotent_and_rejects_calls():
    def responder(path, headers, body):
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        channel.close()
        channel.close()

        with pytest.raises(CoreGoError) as caught:
            channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)

    assert caught.value.reason is ReasonCode.CLOSED


def test_channel_tcp_sets_nodelay_and_disables_auto_open():
    def responder(path, headers, body):
        return 200, {"Content-Type": "application/proto"}, b""

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            ctrl = channel._control_conn
            assert ctrl is not None
            assert ctrl.auto_open == 0
            assert ctrl.sock is not None
            assert ctrl.sock.getsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY) != 0

            # 模拟连接内部 sock 已关闭：auto_open=0 与显式保护必须抛出 RPC_UNAVAILABLE 且不能重连
            ctrl.close()
            assert ctrl.sock is None
            with pytest.raises(CoreGoError) as caught:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            assert caught.value.reason is ReasonCode.RPC_UNAVAILABLE
            assert len(srv.requests) == 0
        finally:
            channel.close()


def test_channel_close_wakes_inflight_call_without_reconnect():
    entered = threading.Event()
    release = threading.Event()

    def responder(path, headers, body):
        entered.set()
        release.wait(timeout=2.0)
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    errors: List[CoreGoError] = []

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)

        def worker():
            try:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=5.0)
            except CoreGoError as exc:
                errors.append(exc)

        thread = threading.Thread(target=worker, daemon=True)
        thread.start()
        assert entered.wait(timeout=2.0)
        channel.close()
        thread.join(timeout=2.0)
        release.set()

    assert not thread.is_alive()
    assert len(errors) == 1
    assert errors[0].reason is ReasonCode.CLOSED


@pytest.mark.parametrize(
    ("resp_headers", "resp_body"),
    [
        ({}, b""),
        ({"Content-Type": "text/plain"}, b""),
        ({"Content-Type": "application/json"}, b"{}"),
    ],
)
def test_channel_rejects_200_with_missing_or_wrong_content_type_and_keeps_keepalive(resp_headers, resp_body):
    calls = 0

    def responder(path, headers, body):
        nonlocal calls
        calls += 1
        if calls == 1:
            return 200, resp_headers, resp_body
        return 200, {"Content-Type": "application/proto"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            with pytest.raises(CoreGoError) as caught:
                channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            assert caught.value.reason is ReasonCode.PROTOCOL_VIOLATION
            assert caught.value.retryable is False

            # 响应体已读尽，Keep-Alive 连接仍可继续复用
            resp = channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            assert isinstance(resp, SpinupServiceResponse)
        finally:
            channel.close()

    assert len(srv.connections) == 1
    assert len(srv.requests) == 2


def test_channel_accepts_proto_content_type_with_mime_parameters():
    def responder(path, headers, body):
        return 200, {"Content-Type": "Application/Proto; charset=utf-8"}, SpinupServiceResponse().SerializeToString()

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            resp = channel.call(_SPINUP_PATH, SpinupServiceRequest(), SpinupServiceResponse, timeout=1.0)
            assert isinstance(resp, SpinupServiceResponse)
        finally:
            channel.close()


def test_all_upsert_wrappers_use_data_connection_and_others_use_control():
    """CoreServiceRpc 的全部 Upsert* 封装必须走数据连接，其余控制与 Sync 方法走控制连接。"""
    responses = {
        "/swanlab.grpc.core.v1.CoreService/DeliverRunStart": DeliverRunStartResponse(
            success=True, session_id="s-1"
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreService/DeliverRunFinish": DeliverRunFinishResponse(
            success=True
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreService/GetOperationStats": GetOperationStatsResponse(
            success=True
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish": ConfirmRunFinishResponse(
            success=True
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreService/ResumeRunSession": ResumeRunSessionResponse(
            success=True, epoch=2
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncStart": DeliverSyncStartResponse(
            success=True, message="success"
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncFlush": DeliverSyncFlushResponse(
            success=True, message="success"
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreSyncService/GetOperationStats": GetOperationStatsResponse(
            success=True
        ).SerializeToString(),
        "/swanlab.grpc.core.v1.CoreSyncService/ConfirmSyncFinish": ConfirmSyncFinishResponse(
            success=True, message="success"
        ).SerializeToString(),
    }

    def responder(path, headers, body):
        return 200, {"Content-Type": "application/proto"}, responses.get(path, b"")

    with _http_server(responder) as srv:
        channel = Channel.open(Endpoint(kind="tcp", pid=os.getpid(), tcp_port=srv.port), timeout=2.0)
        try:
            core_rpc = CoreServiceRpc(channel)
            sync_rpc = CoreSyncRpc(channel)

            core_rpc.spinup()
            core_rpc.deliver_run_start(DeliverRunStartRequest())
            core_rpc.get_operation_stats("s-1")
            core_rpc.deliver_run_finish(DeliverRunFinishRequest(), "s-1")
            core_rpc.confirm_run_finish("s-1")
            core_rpc.resume_run_session("s-1", "token")
            core_rpc.teardown()
            sync_rpc.deliver_sync_start(DeliverSyncStartRequest())
            sync_rpc.deliver_sync_flush()
            sync_rpc.get_operation_stats()
            sync_rpc.confirm_sync_finish()

            core_rpc.upsert_columns([], "s-1")
            core_rpc.upsert_scalars([], "s-1")
            core_rpc.upsert_media([], "s-1")
            core_rpc.upsert_histograms([], "s-1")
            core_rpc.upsert_logs([], "s-1")
            core_rpc.upsert_saves([], "s-1")
        finally:
            channel.close()

    # 顺序：open 建控制连接 1；首次 GetOperationStats 懒建状态连接 2；首次 Upsert 懒建数据连接 3。
    assert len(srv.connections) == 3
    by_path = {path: conn_id for conn_id, path, _, _ in srv.requests}
    assert sorted(by_path) == EXPECTED_ALL_RPC_PATHS
    for path, conn_id in by_path.items():
        if path.startswith("/swanlab.grpc.core.v1.CoreService/Upsert"):
            assert conn_id == 3, f"{path} should use data connection"
        elif path == "/swanlab.grpc.core.v1.CoreService/GetOperationStats":
            assert conn_id == 2, f"{path} should use stats connection"
        else:
            assert conn_id == 1, f"{path} should use control connection"
