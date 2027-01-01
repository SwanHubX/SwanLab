"""串行化全局 Run 的创建和清理，包括直接调用 run.finish() 的路径。"""

import threading
from functools import wraps

from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.run.components.asynctask import in_async_log_worker
from swanlab.sdk.internal.run.components.consumer import in_consumer_thread

# init(reinit=True) 和 swanlab.finish() 已持锁，随后还会调用 Run.finish()。
_cmd_lock = threading.RLock()
_finishing = False


def _reset_cmd_lock() -> None:
    global _cmd_lock, _finishing
    _cmd_lock = threading.RLock()
    _finishing = False


fork.register(_reset_cmd_lock)


def with_cmd_lock(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        # finish 可能正在持锁等待消费者退出，必须在取锁前拒绝。
        if in_consumer_thread():
            raise RuntimeError(f"Cannot call swanlab.{func.__name__}() from the background consumer thread")
        if in_async_log_worker():
            raise RuntimeError(f"Cannot call swanlab.{func.__name__}() from an async_log worker")
        with _cmd_lock:
            # 只有同线程回调能重入。旧 Run 还要回收全局钩子和 client，不能在此时创建新 Run。
            if _finishing:
                raise RuntimeError(f"Cannot call swanlab.{func.__name__}() while the Run is finishing")
            return func(*args, **kwargs)

    return wrapper


def with_finish_lock(func):
    @with_cmd_lock
    @wraps(func)
    def wrapper(*args, **kwargs):
        global _finishing
        _finishing = True
        try:
            return func(*args, **kwargs)
        finally:
            _finishing = False

    return wrapper
