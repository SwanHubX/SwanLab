"""标记可能被 Run 等待的执行上下文，供事件写入和生命周期守卫使用。"""

import threading
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import Iterator, Optional

from swanlab.sdk.internal.pkg import fork

CONSUMER = "background consumer thread"
ASYNC_LOG = "async_log worker"

# copy_context().run 可以切换协程上下文，不能让它覆盖专用线程的身份。
_thread = threading.local()


@dataclass
class _AsyncScope:
    # 子任务与 to_thread 会复制上下文。共享有效期，让它们在原任务结束后解除限制。
    active: bool = True


_task: ContextVar[Optional[_AsyncScope]] = ContextVar("swanlab_worker", default=None)


def current() -> Optional[str]:
    scope = _task.get()
    return getattr(_thread, "role", None) or (ASYNC_LOG if scope and scope.active else None)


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
    scope = _AsyncScope()
    token = _task.set(scope)
    try:
        yield
    finally:
        scope.active = False
        _task.reset(token)
