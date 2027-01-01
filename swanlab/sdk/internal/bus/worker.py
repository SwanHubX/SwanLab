"""标记可能被 Run 等待的执行上下文，供事件写入和生命周期守卫使用。"""

import threading
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Iterator, Optional

from swanlab.sdk.internal.pkg import fork

CONSUMER = "background consumer thread"
ASYNC_LOG = "async_log worker"

# copy_context().run 可以切换协程上下文，不能让它覆盖专用线程的身份。
_thread = threading.local()
_task: ContextVar[Optional[str]] = ContextVar("swanlab_worker", default=None)


def current() -> Optional[str]:
    return getattr(_thread, "role", None) or _task.get()


def mark_async_worker() -> None:
    """专用线程还会在任务返回后执行 Future 回调，标记须覆盖线程的整个生命周期。"""
    _thread.role = ASYNC_LOG


def _reset() -> None:
    _thread.role = None
    _task.set(None)


fork.register(_reset)


@contextmanager
def consumer_thread() -> Iterator[None]:
    previous = getattr(_thread, "role", None)
    _thread.role = CONSUMER
    try:
        yield
    finally:
        _thread.role = previous


@contextmanager
def async_task() -> Iterator[None]:
    token = _task.set(ASYNC_LOG)
    try:
        yield
    finally:
        _task.reset(token)
