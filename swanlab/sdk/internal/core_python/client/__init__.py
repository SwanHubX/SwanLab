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
    "get",
    "post",
    "put",
    "patch",
    "delete",
    "username",
    "api_key",
    "api_host",
    "STARTUP_RETRIES",
]

# ==============================================================================
# 模块级全局状态与代理快捷函数
# ==============================================================================

_default_client: Optional[client.Client] = None


def new(api_key: str, base_url: str, timeout: int = 10) -> client.Client:
    """创建一个新的 SwanLab 运行时客户端。"""
    global _default_client
    console.debug("Creating new SwanLab client.")
    if _default_client is not None:
        raise RuntimeError("SwanLab client already exists. Call `reset` first.")
    _default_client = client.Client(api_key=api_key, base_url=base_url, timeout=timeout)
    return _default_client


def exists() -> bool:
    """检查当前的 SwanLab 运行时客户端是否已存在。"""
    global _default_client
    return _default_client is not None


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


def api_key() -> str:
    """获取当前客户端的 API Key。"""
    return _get_client().api_key


def api_host() -> str:
    """获取当前客户端的 API 服务地址（不含 /api 路径前缀）。"""
    return _get_client().api_host
