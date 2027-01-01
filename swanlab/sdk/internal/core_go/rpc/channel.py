"""
@author: Nexisato
@file: channel.py
@time: 2026/10/27 15:40
@description: 基于标准库 HTTP/1.1 + Protobuf 的本地 IPC 传输边界。

维护控制连接、数据连接与状态查询连接三条独立的 UDS/Loopback HTTP/1.1 Keep-Alive 长连接：
- 控制连接在 open() 时建立，绑定 Go 侧会话生命周期，损坏后不自动重连；
- 数据连接在首次 Upsert* 时懒建连并复用，不绑定会话，损坏或收到 Connection: close 后按需重建；
- 状态连接仅承载 GetOperationStats；查询超时只丢弃状态连接，不得关闭绑定会话的控制连接；
- 透传 X-SwanLab-Timeout-Ms 给服务端先行超时，客户端 socket 设置 +1.0s 兜底超时。
"""

import http
import http.client
import json
import socket
import threading
from typing import Any, Dict, Optional, Tuple, Type, TypeVar

from google.protobuf.message import DecodeError

from swanlab.sdk.internal.core_go.config import (
    CHANNEL_READY_TIMEOUT,
    MAX_MESSAGE_BYTES,
    RPC_TIMEOUT,
    CoreGoError,
    ReasonCode,
    Stage,
    reason_for_status,
)
from swanlab.sdk.internal.core_go.runtime import Endpoint
from swanlab.sdk.internal.pkg import safe

__all__ = ["Channel"]

_RespT = TypeVar("_RespT")

_CONTENT_TYPE_PROTO = "application/proto"
_HEADER_TIMEOUT_MS = "X-SwanLab-Timeout-Ms"
_SOCKET_TIMEOUT_GRACE = 1.0
_ERROR_BODY_SNIPPET_LIMIT = 200

_CORE_SERVICE_PREFIX = "/swanlab.grpc.core.v1.CoreService/"
_DATA_METHOD_PREFIX = f"{_CORE_SERVICE_PREFIX}Upsert"


def _is_data_method(path: str) -> bool:
    return path.startswith(_DATA_METHOD_PREFIX)


def _is_stats_method(path: str) -> bool:
    # 只有 CoreService 的观测查询与 session 生命周期解耦；
    # CoreSyncService/GetOperationStats 仍依赖绑定 sync session 的控制连接。
    return path == f"{_CORE_SERVICE_PREFIX}GetOperationStats"


def _parse_media_type(content_type: str) -> str:
    return content_type.split(";", 1)[0].strip().lower()


_HTTP_STATUS_FALLBACK: Dict[int, Tuple[ReasonCode, str, Optional[int]]] = {
    400: (ReasonCode.INVALID_ARGUMENT, "INVALID_ARGUMENT", 3),
    401: (ReasonCode.RPC_ERROR, "UNAUTHENTICATED", 16),
    404: (ReasonCode.SESSION_NOT_FOUND, "NOT_FOUND", 5),
    408: (ReasonCode.RPC_ERROR, "CANCELED", 1),
    412: (ReasonCode.FAILED_PRECONDITION, "FAILED_PRECONDITION", 9),
    413: (ReasonCode.REQUEST_TOO_LARGE, "RESOURCE_EXHAUSTED", 8),
    429: (ReasonCode.RESOURCE_EXHAUSTED, "RESOURCE_EXHAUSTED", 8),
    500: (ReasonCode.RPC_ERROR, "INTERNAL", 13),
    501: (ReasonCode.UNIMPLEMENTED, "UNIMPLEMENTED", 12),
    503: (ReasonCode.RPC_UNAVAILABLE, "UNAVAILABLE", 14),
    504: (ReasonCode.DEADLINE_EXCEEDED, "DEADLINE_EXCEEDED", 4),
}


class _TCPHTTPConnection(http.client.HTTPConnection):
    """通过 Loopback TCP 直连本地 HTTP/1.1 服务端的连接实现。"""

    auto_open = 0

    def connect(self) -> None:
        super().connect()
        if self.sock is not None:
            # 本地小包连续写请求头与 Protobuf 请求体，禁用 Nagle 避免 Delayed ACK 停顿
            self.sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)


class _UnixHTTPConnection(http.client.HTTPConnection):
    """通过 AF_UNIX Domain Socket 直连本地 HTTP/1.1 服务端的连接实现。"""

    auto_open = 0

    def __init__(self, unix_path: str, timeout: Optional[float] = None) -> None:
        super().__init__("127.0.0.1", timeout=timeout)
        self._unix_path = unix_path

    def connect(self) -> None:
        af_unix = getattr(socket, "AF_UNIX", None)
        if af_unix is None:
            raise OSError("AF_UNIX sockets are not supported on this platform")
        sock = socket.socket(af_unix, socket.SOCK_STREAM)
        try:
            if self.timeout is not None:
                sock.settimeout(self.timeout)
            sock.connect(self._unix_path)
        except BaseException:
            sock.close()
            raise
        self.sock = sock


def _build_connection(endpoint: Endpoint, timeout: Optional[float]) -> http.client.HTTPConnection:
    conn: http.client.HTTPConnection
    if endpoint.kind == "unix":
        if not endpoint.unix_path:
            raise CoreGoError(Stage.CHANNEL, ReasonCode.RPC_LOCAL_ERROR, "unix endpoint missing unix_path")
        if not hasattr(socket, "AF_UNIX"):
            raise CoreGoError(
                Stage.CHANNEL,
                ReasonCode.RPC_LOCAL_ERROR,
                "AF_UNIX sockets are not supported on this platform",
            )
        conn = _UnixHTTPConnection(endpoint.unix_path, timeout=timeout)
    elif endpoint.kind == "tcp":
        if endpoint.tcp_port is None or endpoint.tcp_port <= 0:
            raise CoreGoError(Stage.CHANNEL, ReasonCode.RPC_LOCAL_ERROR, "tcp endpoint missing tcp_port")
        conn = _TCPHTTPConnection("127.0.0.1", endpoint.tcp_port, timeout=timeout)
    else:
        raise CoreGoError(Stage.CHANNEL, ReasonCode.RPC_LOCAL_ERROR, f"unsupported endpoint kind: {endpoint.kind}")

    return conn


def _shutdown_connection(conn: Optional[http.client.HTTPConnection], label: str) -> None:
    if conn is None:
        return
    sock = conn.sock
    if sock is not None:
        with safe.block(level="debug", message=f"failed to shutdown {label}"):
            sock.shutdown(socket.SHUT_RDWR)


def _close_connection(conn: Optional[http.client.HTTPConnection], label: str) -> None:
    if conn is None:
        return
    with safe.block(level="debug", message=f"failed to close {label}"):
        conn.close()


def _serialize_request(request: Any) -> bytes:
    if isinstance(request, (bytes, bytearray, memoryview)):
        return bytes(request)
    return request.SerializeToString()


def _socket_timeout(timeout: Optional[float]) -> Optional[float]:
    if timeout is None:
        return None
    return max(timeout, 0.0) + _SOCKET_TIMEOUT_GRACE


def _build_headers(timeout: Optional[float]) -> Dict[str, str]:
    headers: Dict[str, str] = {
        "Content-Type": _CONTENT_TYPE_PROTO,
        "Connection": "keep-alive",
    }
    if timeout is not None:
        headers[_HEADER_TIMEOUT_MS] = str(max(1, int(timeout * 1000)))
    return headers


def _map_http_error(
    status: int,
    reason_phrase: str,
    body: bytes,
    path: str,
    stage: Stage,
) -> CoreGoError:
    fallback_reason, fallback_name, fallback_code = _HTTP_STATUS_FALLBACK.get(
        status,
        (ReasonCode.RPC_ERROR, f"HTTP_{status}", None),
    )

    parsed: Optional[Dict[str, Any]] = None
    if body:
        try:
            loaded = json.loads(body.decode("utf-8"))
            if isinstance(loaded, dict):
                parsed = loaded
        except (UnicodeDecodeError, json.JSONDecodeError):
            parsed = None

    raw_code = parsed.get("code") if parsed is not None else None
    raw_numeric = parsed.get("numeric_code") if parsed is not None else None
    raw_msg = parsed.get("message") if parsed is not None else None
    msg_text = raw_msg.strip() if isinstance(raw_msg, str) and raw_msg.strip() else None

    if isinstance(raw_code, str) and raw_code.strip():
        status_name = raw_code.strip()
        status_code = (
            raw_numeric if isinstance(raw_numeric, int) and not isinstance(raw_numeric, bool) else fallback_code
        )
        reason = (
            ReasonCode.REQUEST_TOO_LARGE
            if status == http.HTTPStatus.REQUEST_ENTITY_TOO_LARGE
            else reason_for_status(status_name)
        )
        message = msg_text or f"RPC {path} failed with {status_name}"
        return CoreGoError(stage, reason, message, status_name=status_name, status_code=status_code)

    snippet = body.decode("utf-8", "replace").strip()[:_ERROR_BODY_SNIPPET_LIMIT] if body else ""
    if msg_text is not None:
        message = msg_text
    elif snippet:
        message = f"HTTP {status} from {path}: {snippet}"
    else:
        message = f"HTTP {status} {reason_phrase} from {path}".strip()

    return CoreGoError(
        stage,
        fallback_reason,
        message,
        status_name=fallback_name,
        status_code=fallback_code,
    )


def _decode_response(path: str, body: bytes, response_type: Type[_RespT], stage: Stage) -> _RespT:
    message = response_type()
    try:
        message.ParseFromString(body)  # type: ignore[attr-defined]
    except DecodeError as exc:
        raise CoreGoError(
            stage,
            ReasonCode.PROTOCOL_VIOLATION,
            f"invalid protobuf response from {path}: {exc}",
            cause=exc,
        ) from exc
    return message


class Channel:
    """基于 HTTP/1.1 Keep-Alive 的 Core IPC 客户端通道。"""

    def __init__(self, endpoint: Endpoint, control_conn: Optional[http.client.HTTPConnection]) -> None:
        self._endpoint = endpoint
        self._target = endpoint.target
        self._state_lock = threading.Lock()
        self._control_lock = threading.Lock()
        self._data_lock = threading.Lock()
        self._stats_lock = threading.Lock()
        self._control_conn: Optional[http.client.HTTPConnection] = control_conn
        self._data_conn: Optional[http.client.HTTPConnection] = None
        self._stats_conn: Optional[http.client.HTTPConnection] = None
        self._closed = False

    @classmethod
    def open(cls, endpoint: Endpoint, timeout: float = CHANNEL_READY_TIMEOUT) -> "Channel":
        """建立到 Go 端点的控制 Keep-Alive 连接；超时或不可达转成 CoreGoError。"""
        if timeout <= 0:
            raise CoreGoError(
                Stage.CHANNEL,
                ReasonCode.CHANNEL_TIMEOUT,
                f"HTTP channel not ready within {timeout:.1f}s: {endpoint.target}",
            )

        conn = _build_connection(endpoint, timeout=timeout)
        try:
            conn.connect()
        except (socket.timeout, TimeoutError) as exc:
            _close_connection(conn, f"control channel {endpoint.target}")
            raise CoreGoError(
                Stage.CHANNEL,
                ReasonCode.CHANNEL_TIMEOUT,
                f"HTTP channel not ready within {timeout:.1f}s: {endpoint.target}",
                cause=exc,
            ) from exc
        except OSError as exc:
            _close_connection(conn, f"control channel {endpoint.target}")
            raise CoreGoError(
                Stage.CHANNEL,
                ReasonCode.RPC_UNAVAILABLE,
                f"HTTP channel unavailable for {endpoint.target}: {exc}",
                cause=exc,
            ) from exc

        return cls(endpoint, conn)

    def _is_closed(self) -> bool:
        with self._state_lock:
            return self._closed

    def call(
        self,
        path: str,
        request: Any,
        response_type: Type[_RespT],
        timeout: Optional[float] = RPC_TIMEOUT,
        *,
        stage: Stage = Stage.RPC,
    ) -> _RespT:
        """发送一次 Unary Protobuf HTTP/1.1 请求；不重试，错误映射为 CoreGoError。"""
        if self._is_closed():
            raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")

        payload = _serialize_request(request)
        if len(payload) > MAX_MESSAGE_BYTES:
            raise CoreGoError(
                stage,
                ReasonCode.REQUEST_TOO_LARGE,
                f"request size {len(payload)} exceeds RPC limit {MAX_MESSAGE_BYTES}",
            )

        if _is_stats_method(path):
            resp_bytes = self._call_stats(path, payload, timeout, stage)
        elif _is_data_method(path):
            resp_bytes = self._call_data(path, payload, timeout, stage)
        else:
            resp_bytes = self._call_control(path, payload, timeout, stage)

        return _decode_response(path, resp_bytes, response_type, stage)

    def _call_control(self, path: str, payload: bytes, timeout: Optional[float], stage: Stage) -> bytes:
        with self._control_lock:
            with self._state_lock:
                if self._closed:
                    raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")
                conn = self._control_conn
            if conn is None:
                raise CoreGoError(
                    stage,
                    ReasonCode.RPC_UNAVAILABLE,
                    f"control connection is unavailable: {self._target}",
                    status_name="UNAVAILABLE",
                    status_code=14,
                )
            return self._execute_on_conn(
                conn,
                self._discard_control_conn,
                path,
                payload,
                timeout,
                stage,
            )

    def _call_data(self, path: str, payload: bytes, timeout: Optional[float], stage: Stage) -> bytes:
        with self._data_lock:
            conn = self._ensure_data_conn_locked(timeout, stage)
            return self._execute_on_conn(
                conn,
                self._discard_data_conn,
                path,
                payload,
                timeout,
                stage,
            )

    def _call_stats(self, path: str, payload: bytes, timeout: Optional[float], stage: Stage) -> bytes:
        with self._stats_lock:
            conn = self._ensure_stats_conn_locked(timeout, stage)
            return self._execute_on_conn(
                conn,
                self._discard_stats_conn,
                path,
                payload,
                timeout,
                stage,
            )

    def _execute_on_conn(
        self,
        conn: http.client.HTTPConnection,
        discard: Any,
        path: str,
        payload: bytes,
        timeout: Optional[float],
        stage: Stage,
    ) -> bytes:
        try:
            status, reason_phrase, content_type, body, closing = self._send_and_read(conn, path, payload, timeout)
        except (socket.timeout, TimeoutError) as exc:
            discard(conn)
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.DEADLINE_EXCEEDED,
                f"RPC call timed out on {path}",
                status_name="DEADLINE_EXCEEDED",
                status_code=4,
                cause=exc,
            ) from exc
        except (OSError, http.client.HTTPException) as exc:
            discard(conn)
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.RPC_UNAVAILABLE,
                f"RPC call failed on {path}: {exc}",
                status_name="UNAVAILABLE",
                status_code=14,
                cause=exc,
            ) from exc

        if closing:
            discard(conn)

        if status != http.HTTPStatus.OK:
            raise _map_http_error(status, reason_phrase, body, path, stage)
        if _parse_media_type(content_type) != _CONTENT_TYPE_PROTO:
            raise CoreGoError(
                stage,
                ReasonCode.PROTOCOL_VIOLATION,
                f"unexpected Content-Type {content_type!r} from {path}, expected {_CONTENT_TYPE_PROTO!r}",
            )
        return body

    def _ensure_data_conn_locked(self, timeout: Optional[float], stage: Stage) -> http.client.HTTPConnection:
        with self._state_lock:
            if self._closed:
                raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")
            conn = self._data_conn
        if conn is not None:
            return conn

        sock_timeout = _socket_timeout(timeout)
        new_conn = _build_connection(self._endpoint, timeout=sock_timeout)
        try:
            new_conn.connect()
        except (socket.timeout, TimeoutError) as exc:
            _close_connection(new_conn, f"data channel {self._target}")
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.DEADLINE_EXCEEDED,
                f"data channel connect timed out: {self._target}",
                status_name="DEADLINE_EXCEEDED",
                status_code=4,
                cause=exc,
            ) from exc
        except OSError as exc:
            _close_connection(new_conn, f"data channel {self._target}")
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.RPC_UNAVAILABLE,
                f"data channel connect failed for {self._target}: {exc}",
                status_name="UNAVAILABLE",
                status_code=14,
                cause=exc,
            ) from exc

        closed_during_connect = False
        with self._state_lock:
            if self._closed:
                closed_during_connect = True
            else:
                self._data_conn = new_conn
        if closed_during_connect:
            _close_connection(new_conn, f"data channel {self._target}")
            raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")
        return new_conn

    def _ensure_stats_conn_locked(self, timeout: Optional[float], stage: Stage) -> http.client.HTTPConnection:
        with self._state_lock:
            if self._closed:
                raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")
            conn = self._stats_conn
        if conn is not None:
            return conn

        sock_timeout = _socket_timeout(timeout)
        new_conn = _build_connection(self._endpoint, timeout=sock_timeout)
        try:
            new_conn.connect()
        except (socket.timeout, TimeoutError) as exc:
            _close_connection(new_conn, f"stats channel {self._target}")
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.DEADLINE_EXCEEDED,
                f"stats channel connect timed out: {self._target}",
                status_name="DEADLINE_EXCEEDED",
                status_code=4,
                cause=exc,
            ) from exc
        except OSError as exc:
            _close_connection(new_conn, f"stats channel {self._target}")
            if self._is_closed():
                raise CoreGoError(
                    stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}", cause=exc
                ) from exc
            raise CoreGoError(
                stage,
                ReasonCode.RPC_UNAVAILABLE,
                f"stats channel connect failed for {self._target}: {exc}",
                status_name="UNAVAILABLE",
                status_code=14,
                cause=exc,
            ) from exc

        closed_during_connect = False
        with self._state_lock:
            if self._closed:
                closed_during_connect = True
            else:
                self._stats_conn = new_conn
        if closed_during_connect:
            _close_connection(new_conn, f"stats channel {self._target}")
            raise CoreGoError(stage, ReasonCode.CLOSED, f"HTTP channel is closed: {self._target}")
        return new_conn

    @staticmethod
    def _send_and_read(
        conn: http.client.HTTPConnection,
        path: str,
        payload: bytes,
        timeout: Optional[float],
    ) -> Tuple[int, str, str, bytes, bool]:
        sock = conn.sock
        if sock is None:
            raise http.client.NotConnected(f"HTTP connection is closed before sending {path}")

        sock_timeout = _socket_timeout(timeout)
        conn.timeout = sock_timeout
        sock.settimeout(sock_timeout)

        headers = _build_headers(timeout)
        conn.request("POST", path, body=payload, headers=headers)
        response = conn.getresponse()
        body = response.read()
        content_type = response.getheader("Content-Type") or ""
        closing = bool(response.will_close)
        return response.status, response.reason or "", content_type, body, closing

    def _discard_control_conn(self, conn: http.client.HTTPConnection) -> None:
        with self._state_lock:
            if self._control_conn is conn:
                self._control_conn = None
        _shutdown_connection(conn, f"control channel {self._target}")
        _close_connection(conn, f"control channel {self._target}")

    def _discard_data_conn(self, conn: http.client.HTTPConnection) -> None:
        with self._state_lock:
            if self._data_conn is conn:
                self._data_conn = None
        _shutdown_connection(conn, f"data channel {self._target}")
        _close_connection(conn, f"data channel {self._target}")

    def _discard_stats_conn(self, conn: http.client.HTTPConnection) -> None:
        with self._state_lock:
            if self._stats_conn is conn:
                self._stats_conn = None
        _shutdown_connection(conn, f"stats channel {self._target}")
        _close_connection(conn, f"stats channel {self._target}")

    def close(self) -> None:
        """幂等关闭控制、数据与状态查询连接；关闭失败不抛出。"""
        with self._state_lock:
            if self._closed:
                return
            self._closed = True
            control = self._control_conn
            data = self._data_conn
            stats = self._stats_conn
            self._control_conn = None
            self._data_conn = None
            self._stats_conn = None

        if control is not None:
            _shutdown_connection(control, f"control channel {self._target}")
        if data is not None:
            _shutdown_connection(data, f"data channel {self._target}")
        if stats is not None:
            _shutdown_connection(stats, f"stats channel {self._target}")

        if control is not None:
            with self._control_lock:
                _close_connection(control, f"control channel {self._target}")
        if data is not None:
            with self._data_lock:
                _close_connection(data, f"data channel {self._target}")
        if stats is not None:
            with self._stats_lock:
                _close_connection(stats, f"stats channel {self._target}")
