"""
@author: cunyue
@file: test_client_session.py
@time: 2026/3/7 21:32
@description: 测试 SwanLab 运行时客户端会话辅助函数
"""

import copy
import http.server
import threading

import pytest
import responses
from requests import Request, Response
from requests.adapters import HTTPAdapter

from swanlab.exceptions import ApiError
from swanlab.sdk.internal.pkg.client.session import (
    TimeoutHTTPAdapter,
    WarningRetry,
    create,
    request_retries_ctx,
)


@pytest.fixture
def session():
    """创建一个默认的 Session 实例用于测试"""
    return create(timeout=10, default_retry=0)  # 为了测试报错包装，关掉默认重试


def test_create_session_properties():
    """测试会话创建时的默认属性挂载"""
    sess = create(timeout=30)
    # 验证是否挂载了 Version Header
    assert "X-SwanLab-SDK-Version" in sess.headers

    sess = create(timeout=30, default_retry=5)
    # 验证是否挂载了 Version Header
    assert "X-SwanLab-SDK-Version" in sess.headers

    # 获取 adapter
    adapter = sess.get_adapter("http://")

    # 加入类型断言：告诉类型检查器这具体是一个 TimeoutHTTPAdapter
    assert isinstance(adapter, TimeoutHTTPAdapter)

    # 现在的 adapter 会被 IDE 识别为 TimeoutHTTPAdapter，不再报错
    assert adapter.timeout == 30
    assert adapter.max_retries.total == 5


@responses.activate()
def test_session_send_success(session):
    """测试 2xx 成功响应时，直接返回 Response 对象"""
    responses.add(responses.GET, "http://api.test/data", json={"ok": True}, status=200)

    resp = session.get("http://api.test/data")
    assert resp.status_code == 200
    assert resp.json() == {"ok": True}


# ============================================================
# 连接池复用测试（#1888）
# ============================================================


def test_copy_shares_connection_pool():
    """
    copy.copy 得到的 adapter 与原 adapter 共用连接池。

    HTTPAdapter 实现了 __getstate__/__setstate__，copy.copy 会调用 __setstate__，
    其中重新执行 init_poolmanager() 并清空 proxy_manager。
    """
    adapter = create(timeout=10).get_adapter("https://")
    assert isinstance(adapter, TimeoutHTTPAdapter)

    clone = copy.copy(adapter)

    assert clone.poolmanager is adapter.poolmanager
    assert clone.proxy_manager is adapter.proxy_manager
    assert clone.timeout == adapter.timeout


def test_derive_retry_adapter_shares_pool_and_isolates_max_retries():
    """派生 adapter 共用连接池，且不改变原 adapter 的重试配置。"""
    adapter = create(timeout=10, default_retry=5).get_adapter("http://")
    assert isinstance(adapter, TimeoutHTTPAdapter)

    no_retry = adapter._derive(0)
    two_retry = adapter._derive(2)

    assert no_retry.poolmanager is adapter.poolmanager
    assert no_retry.max_retries.total == 0
    assert two_retry.max_retries.total == 2
    # 原 adapter 不受影响
    assert adapter.max_retries.total == 5
    # 同一 retries 复用同一实例
    assert adapter._derive(0) is no_retry


class _KeepAliveHandler(http.server.BaseHTTPRequestHandler):
    """支持 keep-alive 的 HTTP/1.1 服务，按 (ip, port) 记录 TCP 连接。"""

    protocol_version = "HTTP/1.1"
    connections: set = set()

    def do_POST(self):
        self.connections.add(self.client_address)
        self.rfile.read(int(self.headers.get("Content-Length", 0)))
        body = b"{}"
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, format: str, *args: object) -> None:  # pragma: no cover
        pass


@pytest.mark.parametrize("kwargs", [{}, {"retries": 0}], ids=["default", "retries=0"])
def test_session_reuses_single_tcp_connection(kwargs):
    """
    同一 session 连续请求只建立 1 条 TCP 连接，与是否传 retries 无关。

    回归 #1888：retries 分支复制 adapter 时丢了连接池。
    """
    _KeepAliveHandler.connections = set()
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _KeepAliveHandler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = f"http://127.0.0.1:{server.server_address[1]}/api/house/metrics"

    try:
        sess = create(timeout=10)
        for _ in range(10):
            assert sess.post(url, json={"type": "scalar"}, **kwargs).status_code == 200
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)

    assert len(_KeepAliveHandler.connections) == 1


def test_timeout_adapter_applies_default_when_requests_passes_none(mocker):
    """requests 会显式传 timeout=None，此时 adapter 应替换为配置的默认超时。"""
    adapter = TimeoutHTTPAdapter(timeout=30)
    request = Request("GET", "http://api.test/data").prepare()
    response = Response()
    response.status_code = 200
    mock_send = mocker.patch.object(HTTPAdapter, "send", return_value=response)

    adapter.send(request, timeout=None)

    assert mock_send.call_args.kwargs["timeout"] == 30


@responses.activate()
def test_session_send_api_error_custom_parsed(session):
    """测试 4xx/5xx 时，能否正确提取 JSON 中的错误信息并抛出 ApiError"""
    responses.add(
        responses.POST,
        "http://api.test/submit",
        json={"code": "1001", "message": "API Token Invalid"},
        status=401,
        headers={"traceid": "trace-abc-123"},
    )

    with pytest.raises(ApiError) as exc_info:
        session.post("http://api.test/submit")

    error = exc_info.value
    assert error.code == "1001"
    assert error.message == "API Token Invalid"
    assert error.trace_id == "trace-abc-123"
    assert error.response.status_code == 401


@responses.activate()
def test_session_send_api_error_fallback(session):
    """测试 502 等非 JSON 报错时，能否回退为通用报错信息抛出"""
    responses.add(responses.GET, "http://api.test/bad", body="<html>502 Bad Gateway</html>", status=502)

    with pytest.raises(ApiError) as exc_info:
        session.get("http://api.test/bad")

    error = exc_info.value
    # 因为没解析出 code，所以默认会设置成未知或回退值
    assert error.code == "unknown code"
    assert error.message == "unknown error"
    assert error.trace_id == "unknown"  # 没有 traceid header


@responses.activate()
def test_session_send_logs_project_error_by_default(session, mocker):
    """测试 /api/project 不再被传输层 URL 特判静默"""
    responses.add(responses.POST, "http://api.test/api/project", json={"code": "409", "message": "exists"}, status=409)
    mock_error = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.error")

    with pytest.raises(ApiError):
        session.post("http://api.test/api/project")

    mock_error.assert_called_once()


@responses.activate()
def test_session_send_can_suppress_error_log_per_request(session, mocker):
    """测试单次请求可以关闭错误日志，但仍然抛出 ApiError"""
    responses.add(responses.POST, "http://api.test/submit", json={"code": "1001", "message": "invalid"}, status=401)
    responses.add(
        responses.POST, "http://api.test/submit-again", json={"code": "1002", "message": "invalid"}, status=401
    )
    mock_error = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.error")

    with pytest.raises(ApiError) as exc_info:
        session.post("http://api.test/submit", log_error=False)

    assert exc_info.value.code == "1001"
    assert exc_info.value.message == "invalid"
    mock_error.assert_not_called()

    with pytest.raises(ApiError):
        session.post("http://api.test/submit-again")

    mock_error.assert_called_once()


@responses.activate()
def test_request_retries_context_cleanup(session):
    """测试无论请求成功与否，重试次数的 ContextVar 都会被清理"""
    responses.add(responses.GET, "http://api.test/fail", status=500)

    # 确认初始状态为空
    assert request_retries_ctx.get() is None

    # 带 retries 参数发起请求，预期会失败
    with pytest.raises(ApiError):
        session.get("http://api.test/fail", retries=3)

    # 无论中间发生了什么（包括抛出异常），finally 块必须确保清理了上下文
    assert request_retries_ctx.get() is None


# ============================================================
# WarningRetry 测试
# ============================================================


def test_warning_retry_increment_with_response(mocker):
    """测试因服务端状态码触发重试时，打印包含 status 的 warning 日志"""
    retry = WarningRetry(total=3, status_forcelist=[500], raise_on_status=False)
    mock_resp = mocker.MagicMock()
    mock_resp.status = 500
    mock_resp.get_redirect_location.return_value = None

    mock_warning = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.warning")

    new_retry = retry.increment(method="GET", url="http://api.test/data", response=mock_resp)

    mock_warning.assert_called_once()
    log_msg = mock_warning.call_args[0][0]
    assert "[HTTP] retry #1" in log_msg
    assert "GET" in log_msg
    assert "http://api.test/data" in log_msg
    assert "status=500" in log_msg
    assert len(new_retry.history) == 1


def test_warning_retry_increment_with_error(mocker):
    """测试因连接错误触发重试时，打印包含 error 的 warning 日志"""
    retry = WarningRetry(total=3, raise_on_status=False)
    err = ConnectionError("Connection refused")

    mock_warning = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.warning")

    new_retry = retry.increment(method="POST", url="http://api.test/submit", error=err)

    mock_warning.assert_called_once()
    log_msg = mock_warning.call_args[0][0]
    assert "[HTTP] retry #1" in log_msg
    assert "POST" in log_msg
    assert "http://api.test/submit" in log_msg
    assert "error=ConnectionError" in log_msg
    assert len(new_retry.history) == 1


def test_warning_retry_increment_without_method_or_url(mocker):
    """测试未提供 method/url 时，日志中使用 UNKNOWN 和空字符串"""
    retry = WarningRetry(total=3, raise_on_status=False)
    err = TimeoutError("timed out")

    mock_warning = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.warning")

    retry.increment(error=err)

    log_msg = mock_warning.call_args[0][0]
    assert "UNKNOWN" in log_msg


def test_warning_retry_increment_retry_count_increments(mocker):
    """测试多次 increment 后 retry count 递增"""
    retry = WarningRetry(total=3, status_forcelist=[500], raise_on_status=False)
    mock_resp = mocker.MagicMock()
    mock_resp.status = 500
    mock_resp.get_redirect_location.return_value = None

    mock_warning = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.warning")

    retry = retry.increment(method="GET", url="http://api.test/data", response=mock_resp)
    assert len(retry.history) == 1
    assert "retry #1" in mock_warning.call_args[0][0]

    retry = retry.increment(method="GET", url="http://api.test/data", response=mock_resp)
    assert len(retry.history) == 2
    assert "retry #2" in mock_warning.call_args[0][0]


@responses.activate
def test_quiet_transient_logging_suppresses_retry_and_503_but_keeps_401(mocker):
    """quiet_transient=True 时抑制 retry 和 5xx 日志，但保留 401 错误日志。"""
    sess = create(timeout=10, default_retry=1)
    mock_warning = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.warning")
    mock_error = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.error")
    mock_debug = mocker.patch("swanlab.sdk.internal.pkg.client.session.console.debug")

    responses.add(responses.POST, "http://api.test/transient", json={"message": "busy"}, status=503)
    with pytest.raises(ApiError):
        sess.post("http://api.test/transient", quiet_transient=True)

    mock_warning.assert_not_called()
    mock_error.assert_not_called()
    assert any("-> 503" in str(call.args[0]) for call in mock_debug.call_args_list)

    responses.add(responses.POST, "http://api.test/auth", json={"message": "bad key"}, status=401)
    with pytest.raises(ApiError):
        sess.post("http://api.test/auth", quiet_transient=True)

    mock_error.assert_called_once()
    assert "-> 401" in str(mock_error.call_args[0][0])
