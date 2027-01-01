"""在独立进程验证回调重入，死锁时可以超时退出而不阻塞 pytest 清理。"""

import asyncio
import contextvars
import multiprocessing
import threading
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from unittest.mock import patch

import psutil
import pytest

import swanlab


def _start_run(callback):
    settings = swanlab.Settings.model_validate(
        {"probe": {"hardware": False, "monitor": False, "git": False, "requirements": False}}
    )
    return swanlab.init(mode="offline", project="flush", callbacks=[callback], settings=settings)


def _reenter_on_flush():
    completed = []
    initialized = []

    class Callback(swanlab.Callback):
        @property
        def name(self):
            return "reentrant"

        def on_run_initialized(self, *args, **kwargs):
            current = swanlab.get_run()
            for log in (swanlab.log, current.log):
                with pytest.raises(RuntimeError, match="requires an active Run"):
                    log({"early": 1})
            with pytest.raises(RuntimeError, match="initializing"):
                swanlab.init(mode="disabled", project="nested", reinit=True)
            for finish in (swanlab.finish, current.finish):
                with pytest.raises(RuntimeError, match="initializing"):
                    finish()
            initialized.append(current)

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
        assert initialized == [run]
        assert run.alive and swanlab.get_run() is run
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

    task = run.async_log(contextvars.copy_context().run, late_task)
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


def _spawn_score(receiver):
    # 等待回调注册且 finish 开始，确保回调在进程池管理线程执行。
    with receiver:
        assert receiver.poll(10)
        return {"score": receiver.recv()}


def _finish_during_async_callbacks():
    """finish 在另一线程等待任务时，协程和 Future 完成回调不能反过来等待命令锁。"""
    run = swanlab.init(mode="disabled", project="async-callbacks")
    completed = []

    def on_done(future):
        with pytest.raises(RuntimeError, match="requires an active Run"):
            swanlab.log({"late_callback": 1})
        with pytest.raises(RuntimeError, match="async_log worker"):
            run.finish()
        completed.append(future.result()["score"])

    async def exercise():
        loop = asyncio.get_running_loop()
        stopping = asyncio.Event()
        resume = asyncio.Event()
        stop = run._components.stop

        async def compute():
            await asyncio.wait_for(stopping.wait(), timeout=5)
            with pytest.raises(RuntimeError, match="requires an active Run"):
                swanlab.log({"late_coroutine": 1})
            await asyncio.wait_for(resume.wait(), timeout=5)
            return {"score": 1}

        def signal_stop(**kwargs):
            loop.call_soon_threadsafe(stopping.set)
            sender.send(2)
            stop(**kwargs)

        receiver, sender = multiprocessing.Pipe(duplex=False)
        with receiver, sender:
            run.async_log(compute, mode="asyncio").add_done_callback(on_done)
            run.async_log(_spawn_score, receiver, mode="spawn").add_done_callback(on_done)
            with patch.object(run._components, "stop", signal_stop):
                closing = asyncio.create_task(asyncio.to_thread(run.finish))
                await asyncio.wait_for(stopping.wait(), timeout=5)
                try:
                    with pytest.raises(RuntimeError, match="asyncio.to_thread"):
                        run.finish()
                finally:
                    resume.set()
                    await closing

    asyncio.run(exercise())
    assert sorted(completed) == [1, 2]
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
@pytest.mark.parametrize(
    "scenario", [_reenter_on_flush, _finish_during_flush, _finish_during_async_callbacks, _concurrent_finish]
)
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
            # 超时强杀场景进程前，先回收它创建的 spawn 进程池，避免留下孤儿进程。
            with suppress(psutil.NoSuchProcess):
                for child in psutil.Process(proc.pid).children():
                    child.kill()
            proc.kill()
            proc.join(timeout=5)
