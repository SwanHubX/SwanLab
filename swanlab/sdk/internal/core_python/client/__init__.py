"""
@author: cunyue
@file: __init__.py
@time: 2026/3/7 14:04
@description: SwanLab 运行时客户端，用于与 SwanLab 后端 API 进行交互
"""

from typing import Optional

from swanlab.sdk.internal.pkg import client, console
from swanlab.sdk.internal.pkg.client import STARTUP_RETRIES
from swanlab.sdk.typings.pkg.client import JSONBody, JSONDict

__all__ = [
    "exists",
    "reset",
    "new",
    "current",
    "current_api_key",
    "get",
    "post",
    "put",
    "patch",
    "delete",
    "STARTUP_RETRIES",
]

# ==============================================================================
# 模块级全局状态与代理快捷函数
# ==============================================================================

_default_client: Optional[client.Client] = None


def new(api_key: str, base_url: str, timeout: int = 10, *, quiet_transient: bool = False) -> client.Client:
    """创建一个新的 SwanLab 运行时客户端。"""
    global _default_client
    console.debug("Creating new SwanLab client.")
    if _default_client is not None:
        raise RuntimeError("SwanLab client already exists. Call `reset` first.")
    _default_client = client.Client(
        api_key=api_key,
        base_url=base_url,
        timeout=timeout,
        quiet_transient=quiet_transient,
    )
    return _default_client


def current() -> Optional[client.Client]:
    """返回当前存活客户端；未初始化时返回 None（不抛错：调用方要能据此降级）。"""
    return _default_client


def exists() -> bool:
    """检查当前的 SwanLab 运行时客户端是否已存在。"""
    global _default_client
    return _default_client is not None


def current_api_key() -> Optional[str]:
    """安全读取当前存活客户端的 api_key；未初始化或仅 mocked exists 时返回 None。"""
    if _default_client is None:
        return None
    key = getattr(_default_client, "api_key", None)
    return key if isinstance(key, str) and key else None


def reset():
    """重置/销毁当前的 SwanLab 运行时客户端。"""
    global _default_client
    console.debug("Resetting SwanLab client.")
    if _default_client is None:
        raise RuntimeError("SwanLab client is not initialized. Call `new` first.")
    _default_client = None


def _get_client() -> client.Client:
    """获取当前的默认客户端。"""
    if _default_client is None:
        raise RuntimeError("SwanLab client is not initialized. Call `new` first.")
    return _default_client


def get(url: str, params: Optional[JSONDict] = None, retries: Optional[int] = None, log_error: bool = True):
    return _get_client().get(url, params=params, retries=retries, log_error=log_error)


def post(url: str, data: JSONBody = None, retries: Optional[int] = None, log_error: bool = True):
    return _get_client().post(url, data=data, retries=retries, log_error=log_error)


def put(url: str, data: JSONBody = None, retries: Optional[int] = None, log_error: bool = True):
    return _get_client().put(url, data=data, retries=retries, log_error=log_error)


def patch(url: str, data: JSONBody = None, retries: Optional[int] = None, log_error: bool = True):
    return _get_client().patch(url, data=data, retries=retries, log_error=log_error)


def delete(url: str, retries: Optional[int] = None, log_error: bool = True):
    return _get_client().delete(url, retries=retries, log_error=log_error)


def username() -> str:
    return _get_client().username
