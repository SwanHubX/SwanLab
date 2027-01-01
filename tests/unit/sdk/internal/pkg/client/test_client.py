"""
@author: cunyue
@file: test_client.py
@time: 2026/4/14 00:44
@description: 测试 SwanLab 运行时客户端的核心功能，包括初始化、认证、请求发送和错误处理。
"""

from datetime import datetime, timedelta, timezone
from unittest.mock import MagicMock, patch

import pytest
import requests
import responses

from swanlab.exceptions import ApiError, AuthenticationError
from swanlab.sdk.internal.pkg.client import STARTUP_RETRIES, Client


@pytest.fixture()
def mock_base_url():
    """用户传入的基础 URL"""
    return "http://mock.example.com"


@pytest.fixture()
def mock_api_url(mock_base_url):
    """Client 内部强制拼接后的真实 API URL"""
    return f"{mock_base_url}/api"


@pytest.fixture()
def mock_login():
    patcher = patch("swanlab.sdk.internal.pkg.client.login_by_api_key")
    mock_func = patcher.start()
    mock_func.return_value = {
        "sid": "mock-token-123",
        "expiredAt": "2999-01-01T00:00:00.000Z",
        "userInfo": {"username": "test-user", "name": "Test User"},
    }
    yield mock_func
    patcher.stop()


@pytest.fixture()
def client(mock_login, mock_base_url):
    _ = mock_login
    return Client(api_key="test-key", base_url=mock_base_url)


def test_token_refresh_logic(client, mock_login):
    """测试当 token 即将过期时，发起请求是否会自动触发鉴权刷新"""
    assert mock_login.call_count == 1

    # 将过期时间设置为当前时间，模拟即将过期
    client._expired_at = datetime.now(timezone.utc)
    client._session.request = MagicMock()

    # 模拟正常响应防止 decode 报错
    mock_resp = MagicMock()
    mock_resp.json.return_value = {}
    client._session.request.return_value = mock_resp

    client.get("/test-refresh")

    # 验证：初始化调了 1 次，过期刷新调了 1 次，共 2 次
    assert mock_login.call_count == 2


def test_client_init_and_auth(mock_login, client, mock_base_url, mock_api_url):
    """测试客户端初始化时，是否正确调用了登录接口并挂载 Cookie"""
    # 验证强制 /api 后缀拼接
    assert client._base_url == mock_api_url

    # 验证鉴权时使用的是拼接后的 URL，并使用启动重试策略
    mock_login.assert_called_once_with(
        mock_api_url,
        "test-key",
        timeout=10,
        retries=STARTUP_RETRIES,
        quiet_transient=False,
    )
    assert client._session.cookies.get("sid") == "mock-token-123"


def test_init_wraps_connection_error(mock_base_url):
    """首次认证的网络错误统一包装为 AuthenticationError，原始异常保留在 __cause__。"""
    with patch(
        "swanlab.sdk.internal.pkg.client.login_by_api_key",
        side_effect=requests.ConnectionError("boom"),
    ):
        with pytest.raises(AuthenticationError, match="Failed to initialize") as exc:
            Client(api_key="test-key", base_url=mock_base_url)

    assert isinstance(exc.value.__cause__, requests.ConnectionError)


def test_init_converts_unauthorized_to_authentication_error(mock_base_url):
    """首次认证的 401 应转换为 AuthenticationError，不参与降级。"""
    error = ApiError(MagicMock(status_code=401), method="POST", code=401, message="unauthorized")
    with patch("swanlab.sdk.internal.pkg.client.login_by_api_key", side_effect=error):
        with pytest.raises(AuthenticationError, match="Failed to initialize") as exc:
            Client(api_key="test-key", base_url=mock_base_url)

    assert exc.value.__cause__ is error


def test_init_malformed_login_response_is_transient(mock_base_url):
    """200 但响应体为空/缺字段属于服务端异常，包装为可降级的 AuthenticationError。"""
    with patch("swanlab.sdk.internal.pkg.client.login_by_api_key", return_value={}):
        with pytest.raises(AuthenticationError, match="Invalid login response") as exc:
            Client(api_key="test-key", base_url=mock_base_url)

    assert isinstance(exc.value.__cause__, ApiError)


@pytest.mark.parametrize("field", ["username", "sid"])
@pytest.mark.parametrize("value", [None, 42, "", "  "])
def test_init_rejects_invalid_login_fields(mock_base_url, mock_login, field, value):
    payload = mock_login.return_value
    target = payload["userInfo"] if field == "username" else payload
    target[field] = value

    with pytest.raises(AuthenticationError, match="Invalid login response") as exc:
        Client(api_key="test-key", base_url=mock_base_url)

    assert isinstance(exc.value.__cause__, ApiError)
    assert exc.value.__cause__.code == "invalid_login_response"


def test_runtime_refresh_tolerates_connection_error(client):
    """运行中刷新鉴权失败时保持容错，不打断训练。"""
    client._expired_at = datetime.now(timezone.utc)
    with patch(
        "swanlab.sdk.internal.pkg.client.login_by_api_key",
        side_effect=requests.ConnectionError("boom"),
    ):
        assert client._refresh_auth() is None


def test_runtime_refresh_keeps_session_default_retries(client):
    """运行期刷新不沿用启动重试策略，应使用会话默认重试。"""
    client._expired_at = datetime.now(timezone.utc)
    with patch(
        "swanlab.sdk.internal.pkg.client.login_by_api_key",
        side_effect=requests.ConnectionError("boom"),
    ) as mock_login:
        assert client._refresh_auth() is None

    assert mock_login.call_args.kwargs["retries"] is None


def test_client_http_methods_and_url_join(client, mock_api_url):
    """测试 HTTP 请求的方法分发与 URL 拼接是否正确"""
    client._session.request = MagicMock()
    mock_response = MagicMock()
    mock_response.json.return_value = {"msg": "success"}
    client._session.request.return_value = mock_response

    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)

    # 1. 测试 GET 请求
    resp = client.get("/project", params={"id": 1})
    client._session.request.assert_called_with(
        "GET", mock_api_url + "/project", params={"id": 1}, retries=None, log_error=True
    )
    assert resp.data == {"msg": "success"}  # 顺便验证数据类的 data 是否正确包装

    # 2. 测试 POST 请求
    client.post("run", data={"name": "test"})
    client._session.request.assert_called_with(
        "POST", mock_api_url + "/run", json={"name": "test"}, retries=None, log_error=True
    )

    # 3. 测试单次请求错误日志开关透传
    client.post("run", data={"name": "test"}, log_error=False)
    client._session.request.assert_called_with(
        "POST", mock_api_url + "/run", json={"name": "test"}, retries=None, log_error=False
    )


# -------------------------------------------------------------------
# Retry Mechanism Tests (重试机制测试)
# -------------------------------------------------------------------


@responses.activate()
def test_retry_default_on_server_error(client, mock_api_url):
    """默认重试：服务端持续返回 500，最终应抛出异常（而非静默失败）"""
    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)

    # 拦截拼接后的完整 URL
    responses.add(responses.GET, mock_api_url + "/health", status=500)

    with pytest.raises(ApiError):
        client.get("/health")

    assert len(responses.calls) == 6


@responses.activate()
def test_retry_custom_zero_disables_retry(client, mock_api_url):
    """retries=0：禁用重试，第一次失败后立即抛出，调用次数恰好为 1"""
    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)
    responses.add(responses.POST, mock_api_url + "/run", status=503)

    with pytest.raises(ApiError):
        client.post("/run", data={"name": "test"}, retries=0)

    assert len(responses.calls) == 1


@responses.activate()
def test_retry_custom_count(client, mock_api_url):
    """retries=2：前两次返回 500，第三次成功，最终应正常返回"""
    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)
    target_url = mock_api_url + "/data"

    responses.add(responses.GET, target_url, status=500)
    responses.add(responses.GET, target_url, status=500)
    responses.add(responses.GET, target_url, json={"result": "ok"}, status=200)

    resp = client.get("/data", retries=2)

    assert resp.raw.status_code == 200
    assert resp.data == {"result": "ok"}
    assert len(responses.calls) == 3


def test_retry_invalid_negative_raises(client):
    """retries 为负数时，Adapter 应抛出 ValueError"""
    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)

    with pytest.raises(ValueError, match="Invalid retry count"):
        client.get("/bad", retries=-1)


@responses.activate()
def test_retry_context_isolation(client, mock_api_url):
    """ContextVar 隔离：一次带 retries 的请求结束后，不影响下一次普通请求"""
    client._expired_at = datetime.now(timezone.utc) + timedelta(days=30)

    responses.add(responses.GET, mock_api_url + "/a", status=500)
    responses.add(responses.GET, mock_api_url + "/b", json={"ok": True})

    with pytest.raises(ApiError):
        client.get("/a", retries=0)

    resp = client.get("/b")
    assert resp.raw.status_code == 200
    assert resp.data == {"ok": True}
