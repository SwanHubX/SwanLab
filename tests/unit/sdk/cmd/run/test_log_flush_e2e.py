"""在独立进程验证回调重入，死锁时可以超时退出而不阻塞 pytest 清理。"""

import multiprocessing
import threading
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch

import pytest

import swanlab


def _start_run(callback):
    settings = swanlab.Settings.model_validate(
        {"probe": {"hardware": False, "monitor": False, "git": False, "requirements": False}}
    )
    return swanlab.init(mode="offline", project="flush", callbacks=[callback], settings=settings)


def _reenter_on_flush():
    completed = []

    class Callback(swanlab.Callback):
        @property
        def name(self):
            return "reentrant"

        def on_scalar_flush(self, scalar_records, **kwargs):
            key = scalar_records[0].key
            run.define_metric(key + "_next")
            swanlab.define_metric(key + "_other")
            # 消费者不能关闭自身。拒绝后 Run 仍应正常工作。
            for finish in (run.finish, swanlab.finish):
                with pytest.raises(RuntimeError, match="background consumer thread"):
                    finish()
            completed.append(key)

    with _start_run(Callback()) as run:
        run.log({"loss": 1})
        assert completed == ["loss"]
        run.log_scalar(key="acc", value=2)
        assert completed == ["loss", "acc"]
        swanlab.log({"lr": 3})
        assert completed == ["loss", "acc", "lr"]


def _finish_during_flush():
    entered = threading.Event()
    stopping = threading.Event()
    rejected = []

    class Callback(swanlab.Callback):
        @property
        def name(self):
            return "late"

        def on_scalar_flush(self, scalar_records, **kwargs):
            entered.set()
            assert stopping.wait(5)
            for define in (run.define_metric, swanlab.define_metric):
                with pytest.raises(RuntimeError, match="requires an active Run"):
                    define("late")
                rejected.append(scalar_records[0].key)

    run = _start_run(Callback())

    def late_task():
        with pytest.raises(RuntimeError, match="async_log worker"):
            run.finish()
        assert stopping.wait(5)
        with pytest.raises(RuntimeError, match="requires an active Run"):
            swanlab.define_metric("late_worker")
        return {"done": 1}

    task = run.async_log(late_task)
    log_thread = threading.Thread(target=swanlab.log, args=({"loss": 1},))
    log_thread.start()
    assert entered.wait(5)
    stop = run._components.stop

    def signal_stop(**kwargs):
        stopping.set()
        stop(**kwargs)

    with patch.object(run._components, "stop", signal_stop):
        swanlab.finish()
    assert task.result(timeout=5) == {"done": 1}
    log_thread.join(5)
    assert not log_thread.is_alive()
    assert rejected == ["loss", "loss", "done", "done"]
    assert not swanlab.has_run()


def _concurrent_finish():
    """第二次 finish 必须等到首次清理结束，旧 Run 不能清掉下一次 init 的全局状态。"""
    stopping = threading.Event()
    finishing_again = threading.Event()
    returned = threading.Event()
    run = swanlab.init(mode="disabled", project="first")
    stop = run._components.stop

    def finish_again():
        assert stopping.wait(5)
        finishing_again.set()
        run.finish()
        returned.set()

    def blocked_stop(**kwargs):
        stopping.set()
        assert finishing_again.wait(5)
        assert not returned.wait(0.2)
        with pytest.raises(RuntimeError, match="while the Run is finishing"):
            swanlab.init(mode="disabled", project="too-early")
        stop(**kwargs)

    with ThreadPoolExecutor(max_workers=1) as pool:
        second = pool.submit(finish_again)
        with patch.object(run._components, "stop", blocked_stop):
            run.finish()
        second.result(timeout=5)
    assert returned.is_set()
    with swanlab.init(mode="disabled", project="next") as next_run:
        assert swanlab.get_run() is next_run


def _exercise(scenario, backend):
    swanlab.require(backend)
    scenario()


@pytest.mark.parametrize("backend", ["core_python", "core"])
@pytest.mark.parametrize("scenario", [_reenter_on_flush, _finish_during_flush, _concurrent_finish])
def test_log_flush_callback_does_not_deadlock(scenario, backend, request):
    if backend == "core":
        request.getfixturevalue("require_core_binary")
    proc = multiprocessing.get_context("spawn").Process(target=_exercise, args=(scenario, backend))
    proc.start()
    try:
        proc.join(timeout=20)
        assert proc.exitcode == 0, f"{scenario.__name__} timed out or failed (exitcode={proc.exitcode})"
    finally:
        if proc.is_alive():
            proc.kill()
            proc.join(timeout=5)
