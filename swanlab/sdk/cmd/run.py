"""
@author: cunyue
@file: run.py
@time: 2026/3/14
@description: SwanLab SDK run methods

_make_run_cmd 将 Run 上的方法包装为顶层 cmd 函数：
  - __wrapped__ 指向 Run 原方法，help() / inspect 可追溯
  - __doc__ 复用原方法文档，无需重复维护

新增公开方法时，在 Run 上实现后，在此文件末尾追加一行：
    xxx = _make_run_cmd("xxx")
并同步更新 swanlab/__init__.pyi 中的函数声明。
"""

from functools import wraps
from typing import Any, Callable

from swanlab.sdk.cmd.guard import with_cmd_lock, with_run
from swanlab.sdk.internal.run import Run, get_run
from swanlab.sdk.internal.run.components.asynctask import in_async_log_worker
from swanlab.sdk.internal.run.components.consumer import in_consumer_thread


def _make_run_cmd(method_name: str) -> Callable:
    run_method = getattr(Run, method_name)

    @with_run(method_name)
    def resolve() -> Callable:
        return getattr(get_run(), method_name)

    resolve_locked = with_cmd_lock(resolve)

    @wraps(run_method)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        # 普通调用仅在绑定 Run 时与 init / reinit 互斥，等待 flush 时不持有命令锁。
        # 消费者和异步任务不能等待命令锁，finish 可能正在持锁等待它们退出。
        method = resolve() if in_consumer_thread() or in_async_log_worker() else resolve_locked()
        return method(*args, **kwargs)

    return wrapper


# 生命周期命令仍与 init / reinit 串行执行。
@wraps(Run.finish)
@with_cmd_lock
@with_run("finish", allow_finished=True)
def finish(*args: Any, **kwargs: Any) -> None:
    return get_run().finish(*args, **kwargs)


# ── 每新增一个公开方法，在此追加一行 ──────────────────────────────────────────
log = _make_run_cmd("log")
log_text = _make_run_cmd("log_text")
log_image = _make_run_cmd("log_image")
log_audio = _make_run_cmd("log_audio")
log_video = _make_run_cmd("log_video")
log_echarts = _make_run_cmd("log_echarts")
log_object3d = _make_run_cmd("log_object3d")
log_molecule = _make_run_cmd("log_molecule")
log_html = _make_run_cmd("log_html")
log_histogram = _make_run_cmd("log_histogram")
async_log = _make_run_cmd("async_log")
define_metric = _make_run_cmd("define_metric")
save = _make_run_cmd("save")
