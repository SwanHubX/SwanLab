"""
@author: cunyue
@file: session.py
@time: 2026/3/7 17:50
@description: SwanLab 运行时客户端会话辅助函数
具有默认重试次数和超时时间，也支持自定义重试次数和超时时间
"""

import contextvars
import copy
import time
from typing import Dict, Optional

from requests import Session
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from swanlab.exceptions import ApiError
from swanlab.sdk.internal.pkg import console, env, helper

from .utils import decode_error_response

__all__ = ["create", "TimeoutHTTPAdapter", "SessionWithRetry", "request_retries_ctx", "STARTUP_RETRIES"]
VERSION_HEADER = "X-SwanLab-SDK-Version"
TRACE_ID = "swanlab.client"
# 启动期间的重试次数：登录握手与项目/实验初始化共用。
# 保留 2 次重试（最多 3 次请求）覆盖瞬时抖动，仍低于会话默认的 5 次，避免 Cloud 不可用时 init 阻塞过久。
# 注意：启动业务请求仍使用会话默认 timeout（见 #1795），连接黑洞时最坏耗时会随重试次数放大。
STARTUP_RETRIES = 2
# 派生 adapter 缓存上限，只用于防止异常入参让缓存无限增长
_MAX_RETRY_ADAPTER_CACHE = 16
# 用于存储当前请求的重试次数，避免在请求中传递 retries 参数
request_retries_ctx: contextvars.ContextVar[Optional[int]] = contextvars.ContextVar("request_retries", default=None)
request_log_error_ctx: contextvars.ContextVar[bool] = contextvars.ContextVar("request_log_error", default=True)
# 临时网络/5xx 日志降级为 debug：重试与最终错误共用同一个开关，避免调用方传两个参数。
request_quiet_transient_ctx: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "request_quiet_transient", default=False
)


class WarningRetry(Retry):
    """
    在每次触发重试时打印 warning 日志；允许在可后台恢复的启动探测中降级为 debug。
    """

    def increment(self, method=None, url=None, response=None, error=None, _pool=None, _stacktrace=None):
        # urllib3 以位置参数传入 method/url，必须显式声明形参，否则日志里拿不到请求信息
        new_retry = super().increment(method, url, response=response, error=error, _pool=_pool, _stacktrace=_stacktrace)

        status = getattr(response, "status", None) if response is not None else None
        reason = f"status={status}" if status is not None else f"error={error!r}"
        retry_count = len(new_retry.history)
        msg = f"[HTTP] retry #{retry_count} {method or 'UNKNOWN'} {url or ''} because {reason}"

        if request_quiet_transient_ctx.get():
            console.debug(msg)
        else:
            console.warning(msg)

        return new_retry


class TimeoutHTTPAdapter(HTTPAdapter):
    """
    支持默认超时的 HTTPAdapter。
    """

    def __init__(self, *args, **kwargs):
        self.timeout = kwargs.pop("timeout", None)
        super().__init__(*args, **kwargs)
        # 按 retries 缓存的派生 adapter
        self._retry_adapters: Dict[int, "TimeoutHTTPAdapter"] = {}

    def __copy__(self):
        """
        拷贝时与原 adapter 共用连接池。

        HTTPAdapter 实现了 __getstate__/__setstate__，copy.copy 会调用 __setstate__，
        其中重新执行 init_poolmanager() 并清空 proxy_manager，副本因此拿不到共用连接池。
        PoolManager 与 ProxyManager 都是线程安全的，可以直接共用。
        """
        clone = object.__new__(self.__class__)
        clone.__dict__.update(self.__dict__)
        # 新副本使用独立的缓存
        clone._retry_adapters = {}
        return clone

    def _derive(self, retries: int) -> "TimeoutHTTPAdapter":
        """返回 retries 对应的派生 adapter，同一 retries 只创建一次。"""
        adapter = self._retry_adapters.get(retries)
        if adapter is None:
            adapter = copy.copy(self)
            adapter.max_retries = self.max_retries.new(total=retries)
            # 限制缓存规模，避免异常入参让缓存无限增长
            if len(self._retry_adapters) < _MAX_RETRY_ADAPTER_CACHE:
                self._retry_adapters[retries] = adapter
        return adapter

    def send(self, request, *args, **kwargs):
        if self.timeout is not None and kwargs.get("timeout") is None:
            kwargs["timeout"] = self.timeout

        # 2. 直接从上下文中读取 retries，无需触碰 request.headers
        retries = request_retries_ctx.get()

        if retries is None:
            return super().send(request, *args, **kwargs)

        if not isinstance(retries, int) or retries < 0:
            raise ValueError(f"Invalid retry count: '{retries}'. Must be a non-negative integer.")

        # 调用基类实现，避免在派生 adapter 上再次派生
        return HTTPAdapter.send(self._derive(retries), request, *args, **kwargs)


class SessionWithRetry(Session):
    """
    支持在请求级别自定义重试次数和错误日志开关的 Session。
    """

    def request(self, method, url, *args, **kwargs):
        retries = kwargs.pop("retries", None)
        log_error = kwargs.pop("log_error", True)
        quiet_transient = kwargs.pop("quiet_transient", False)

        retries_token = request_retries_ctx.set(retries) if retries is not None else None
        log_error_token = request_log_error_ctx.set(log_error)
        quiet_token = request_quiet_transient_ctx.set(quiet_transient)
        try:
            return super().request(method, url, *args, **kwargs)
        finally:
            # 请求结束后清理上下文，避免影响复用该线程的其他请求。
            request_quiet_transient_ctx.reset(quiet_token)
            request_log_error_ctx.reset(log_error_token)
            if retries_token is not None:
                request_retries_ctx.reset(retries_token)

    def send(self, request, **kwargs):
        """
        重写底层发送方法，统一处理所有响应的校验逻辑和网络日志记录
        """
        method = (request.method or "unknown").upper()
        start = time.perf_counter()

        # 记录请求日志，由于可能比较耗费性能，所以提前用DEBUG终止
        if env.DEBUG:
            console.debug(f"[HTTP] {method} {request.url}")

        # 调用父类（或 Adapter）获取响应
        response = super().send(request, **kwargs)

        elapsed_ms = (time.perf_counter() - start) * 1000
        trace_id = response.headers.get("traceid", "unknown")

        # 1. 2xx 响应：直接放行
        if response.ok:
            return response

        # 2. 非 2xx 响应：准备 Fallback 默认值
        error_code = "unknown code"
        error_message = "unknown error"

        # 3. 尝试解码后端详细错误信息（安全调用，失败返回 None）
        decoded = decode_error_response(response)
        if decoded is not None:
            error_code, error_message = decoded

        # 4. 记录错误日志（可后台恢复的临时 HTTP 状态支持按调用方开关降级为 debug）
        if request_log_error_ctx.get():
            log_msg = (
                f"[HTTP] {method} {request.url} -> {response.status_code} ({elapsed_ms:.0f}ms) trace:{trace_id}"
                f" | [ERR] code={error_code} message={error_message}"
            )
            is_transient_status = response.status_code in (408, 429) or response.status_code >= 500
            if is_transient_status and request_quiet_transient_ctx.get():
                console.debug(log_msg)
            else:
                console.error(log_msg)
        # 5. 抛出友好的自定义 ApiError
        raise ApiError(response, method=method, trace_id=trace_id, code=error_code, message=error_message)

    # ---------------------------------- 类型提示占位符，保留以保证 IDE 友好 ----------------------------------

    def get(self, url, params=None, retries: Optional[int] = None, **kwargs):
        return self.request("GET", url, params=params, retries=retries, **kwargs)

    def options(self, url, retries: Optional[int] = None, **kwargs):
        return self.request("OPTIONS", url, retries=retries, **kwargs)

    def head(self, url, retries: Optional[int] = None, **kwargs):
        return self.request("HEAD", url, retries=retries, **kwargs)

    def post(self, url, data=None, json=None, retries: Optional[int] = None, **kwargs):
        return self.request("POST", url, data=data, json=json, retries=retries, **kwargs)

    def put(self, url, data=None, retries: Optional[int] = None, **kwargs):
        return self.request("PUT", url, data=data, retries=retries, **kwargs)

    def patch(self, url, data=None, retries: Optional[int] = None, **kwargs):
        return self.request("PATCH", url, data=data, retries=retries, **kwargs)

    def delete(self, url, retries: Optional[int] = None, **kwargs):
        return self.request("DELETE", url, retries=retries, **kwargs)


def create(timeout: int = 60, default_retry: Optional[int] = None) -> SessionWithRetry:
    """
    创建一个挂载了超时和重试机制的会话实例。
    """
    default_retry = default_retry if default_retry is not None else 5
    session = SessionWithRetry()

    retry_strategy = WarningRetry(
        total=default_retry,
        # urllib3 Retry accepts float backoff_factor, but Python 3.9 type metadata may mark it as int.
        backoff_factor=0.5,  # pyright: ignore[reportArgumentType]
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=frozenset(["GET", "POST", "PUT", "DELETE", "PATCH"]),
        raise_on_status=False,
    )

    adapter = TimeoutHTTPAdapter(max_retries=retry_strategy, timeout=timeout)

    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers[VERSION_HEADER] = helper.get_swanlab_version()
    return session
