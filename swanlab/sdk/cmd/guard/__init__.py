"""
@author: cunyue
@file: __init__.py
@time: 2026/3/13 21:37
@description: SwanLab SDK CMD 守卫函数，用于检查运行时状态和实现线程安全
"""

from functools import wraps
from typing import Callable, TypeVar, cast

from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.run import has_run
from swanlab.sdk.internal.run.lifecycle import with_cmd_lock as with_cmd_lock


def with_run(cmd: str, allow_finished: bool = False):
    """
    装饰器：要求必须有 run 在运行，否则抛出 RuntimeError

    :param cmd: 命令名称
    :param allow_finished: 是否允许最近已结束的 run 通过检查（用于重复 finish()）
    """

    def decorator(func: Callable) -> Callable:
        @wraps(func)
        def wrapper(*args, **kwargs):
            if not has_run():
                if allow_finished:
                    console.warning("SwanLab Run has already finished or has not started.")
                    return None
                raise RuntimeError(f"`swanlab.{cmd}` requires an active Run, call `swanlab.init()` first.")
            return func(*args, **kwargs)

        return wrapper

    return decorator


def without_run(cmd: str):
    """
    装饰器：要求必须没有 run 在运行，否则抛出 RuntimeError
    """

    def decorator(func: Callable) -> Callable:
        @wraps(func)
        def wrapper(*args, **kwargs):
            if has_run():
                raise RuntimeError(f"`swanlab.{cmd}` requires no active Run, call `swanlab.finish()` first.")
            return func(*args, **kwargs)

        return wrapper

    return decorator


_F = TypeVar("_F", bound=Callable)


def on_command_error(handler: Callable[[Exception], object]):
    """Include argument binding in the error boundary of a non-throwing command."""

    def decorate(command: _F) -> _F:
        @wraps(command)
        def guarded(*args, **kwargs):
            try:
                return command(*args, **kwargs)
            except Exception as error:
                return handler(error)

        return cast(_F, guarded)

    return decorate
