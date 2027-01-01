"""串行化生命周期命令。普通日志只绑定一次 Run，不获取这把锁。"""

import asyncio
import threading
from contextlib import contextmanager
from functools import wraps
from typing import Iterator, Optional

from swanlab.sdk.internal.bus import worker
from swanlab.sdk.internal.pkg import fork

# init(reinit=True) 和 swanlab.finish() 已持锁，随后还会调用 Run.finish()。
_cmd_lock = threading.RLock()
_phase: Optional[str] = None


def _reset_cmd_lock() -> None:
    global _cmd_lock, _phase
    _cmd_lock = threading.RLock()
    _phase = None


fork.register(_reset_cmd_lock)


@contextmanager
def _command_scope() -> Iterator[None]:
    # 另一线程可能正持锁等待当前事件循环里的 async_log，不能阻塞事件循环。
    lock = _cmd_lock
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        blocking = True
    else:
        blocking = False
    if not lock.acquire(blocking=blocking):
        raise RuntimeError("Another Run lifecycle command is in progress. Use asyncio.to_thread to wait for it.")
    try:
        yield
    finally:
        lock.release()


def with_cmd_lock(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        # 必须先检查执行上下文，finish 可能正持锁等待当前回调结束。
        role = worker.current()
        if role is not None:
            raise RuntimeError(f"Cannot call swanlab.{func.__name__}() from the {role}")
        with _command_scope():
            # 只有同线程回调能重入。半初始化的实例不能被关闭，清理结束前也不能创建新实例。
            if _phase is not None:
                raise RuntimeError(f"Cannot call swanlab.{func.__name__}() while the Run is {_phase}")
            return func(*args, **kwargs)

    return wrapper


def exclusive_phase(phase: str):
    """只在构造或清理 Run 期间禁止生命周期重入，保留 reinit 先关闭旧实例的调用顺序。"""

    def decorate(func):
        @with_cmd_lock
        @wraps(func)
        def wrapper(*args, **kwargs):
            global _phase
            _phase = phase
            try:
                return func(*args, **kwargs)
            finally:
                _phase = None

        return wrapper

    return decorate
