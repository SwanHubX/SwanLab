"""在独立进程验证回调重入，死锁时可以超时退出而不阻塞 pytest 清理。"""

import multiprocessing
import threading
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
                rejected.append(define)

    run = _start_run(Callback())
    log_thread = threading.Thread(target=swanlab.log, args=({"loss": 1},))
    log_thread.start()
    assert entered.wait(5)
    stop = run._components.stop

    def signal_stop(**kwargs):
        stopping.set()
        stop(**kwargs)

    with patch.object(run._components, "stop", signal_stop):
        swanlab.finish()
    log_thread.join(5)
    assert not log_thread.is_alive()
    assert len(rejected) == 2
    assert not swanlab.has_run()


def _exercise(scenario, backend):
    swanlab.require(backend)
    scenario()


@pytest.mark.parametrize("backend", ["core_python", "core"])
@pytest.mark.parametrize("scenario", [_reenter_on_flush, _finish_during_flush])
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
