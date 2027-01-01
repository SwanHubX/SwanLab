"""
@author: cunyue
@file: test_finish_hook.py
@time: 2026/3/14
@description: 测试 Run 退出清理、异常钩子与信号处理器
"""

import asyncio
import gc
import signal
import sys
import threading
import weakref
from concurrent.futures import ThreadPoolExecutor
from typing import cast
from unittest.mock import ANY, MagicMock, patch

import pytest

import swanlab
from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import ConfirmRunFinishResponse, DeliverRunFinishResponse
from swanlab.sdk.internal import run as run_module
from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.run import Run, clear_run, get_run, has_run


def _make_exc_info(exc: BaseException):
    """辅助：构造 (tp, val, tb) 三元组"""
    # noinspection PyBroadException
    try:
        raise exc
    except BaseException:
        tp, val, tb = sys.exc_info()
        assert tp is not None and val is not None
        return tp, val, tb


def _make_mock_run(state: str = "running") -> MagicMock:
    """构造一个最小化的 Run 替身"""
    mock = MagicMock(spec=Run)
    mock._state = state
    mock._init_pid = fork.current_pid()
    # alive property 依赖 fork.is_forked(_init_pid) 和 _state，手动计算
    type(mock).alive = property(lambda self: not fork.is_forked(self._init_pid) and self._state == "running")
    mock._api_lock = threading.RLock()
    return mock


def _make_real_finish_run() -> Run:
    """构造只覆盖 finish() 所需字段的 Run 实例。"""
    run = Run.__new__(Run)
    run._init_pid = fork.current_pid()
    run._state = "running"
    run._api_lock = threading.RLock()
    run.__dict__["mode"] = "online"
    run._ctx = MagicMock()
    run._components = MagicMock()
    run._probe = MagicMock()
    run._core = MagicMock()
    run._core.deliver_run_finish.return_value = DeliverRunFinishResponse(success=True, message="OK")
    run._core.confirm_run_finish.return_value = ConfirmRunFinishResponse(success=True, message="OK")
    run._callbacker = MagicMock()
    run._handle_atexit = MagicMock()
    run._sys_origin_excepthook = MagicMock()
    run._original_sigint_handler = signal.SIG_DFL
    run._original_sigterm_handler = signal.SIG_DFL
    run._is_main_thread = True
    run._atexit_registered = True
    run._excepthook_installed = True
    run._sigint_installed = True
    run._sigterm_installed = True
    run._fork_registered = True
    return run


class TestAtexitCleanup:
    def test_no_op_when_not_running(self):
        """_state != 'running' 时直接返回，不调用 finish"""
        run = _make_mock_run(state="success")
        Run._handle_atexit(run)
        run.finish.assert_not_called()

    def test_calls_finish_when_running(self):
        """_state == 'running' 时应调用 finish()"""
        run = _make_mock_run(state="running")
        Run._handle_atexit(run)
        run.finish.assert_called_once()


class TestFinish:
    def test_callback_cancellation_still_cleans_hooks_and_run(self):
        original = sys.excepthook

        class Cancel(swanlab.Callback):
            @property
            def name(self):
                return "cancel"

            def on_run_finished(self, *args, **kwargs):
                raise asyncio.CancelledError()

        run = swanlab.init(project="cancel", mode="disabled", callbacks=[Cancel()])
        with pytest.raises(asyncio.CancelledError):
            run.finish()
        assert swanlab.run is None
        assert sys.excepthook is original
        with swanlab.init(project="retry", mode="disabled") as next_run:
            assert next_run.alive

    @pytest.mark.parametrize("pending", [False, True], ids=["drained", "retained"])
    def test_online_finish_uses_run_with_progress(self, pending):
        run = _make_real_finish_run()

        with (
            patch("swanlab.sdk.internal.run.greeting.goodbye"),
            patch("swanlab.sdk.internal.run.run_with_progress") as mock_run_with_progress,
            patch("swanlab.sdk.internal.run.atexit.unregister"),
            patch("swanlab.sdk.internal.run.fork.unregister") as mock_fork_unregister,
            patch("swanlab.sdk.internal.run.signal.signal"),
            patch("swanlab.sdk.internal.run.console.reset"),
            patch("swanlab.sdk.internal.run._current_run", run),
        ):
            mock_run_with_progress.return_value = ConfirmRunFinishResponse(success=not pending, message="finish result")
            run.finish()
            assert run.alive is False
            assert has_run() is False
            with pytest.raises(RuntimeError, match="No active Run"):
                get_run()
            assert swanlab.run is None
            # confirm 失败（如存在未确认上传记录）时也照常清理全局实例，失败原因已在 finish 内报告
            assert run_module._current_run is None

        kwargs = mock_run_with_progress.call_args.kwargs
        assert kwargs["stats_fn"] == run._core.get_operation_stats
        kwargs["blocking_fn"]()
        core = cast(MagicMock, run._core)
        core.confirm_run_finish.assert_called_once()
        core.close.assert_called_once()
        mock_fork_unregister.assert_called_once()


class TestExcepthook:
    def test_keyboard_interrupt_calls_aborted(self):
        """KeyboardInterrupt → finish(state='aborted', ...)"""
        run = _make_mock_run()
        run._sys_origin_excepthook = MagicMock()
        tp, val, tb = _make_exc_info(KeyboardInterrupt())
        Run._handle_except(run, tp, val, tb)
        run.finish.assert_called_once_with(state="aborted", error=ANY)

    def test_generic_exception_calls_crashed(self):
        """普通异常 → finish(state='crashed')，error 包含完整 traceback"""
        run = _make_mock_run()
        run._sys_origin_excepthook = MagicMock()
        tp, val, tb = _make_exc_info(RuntimeError("boom"))
        Run._handle_except(run, tp, val, tb)
        call_kwargs = run.finish.call_args.kwargs
        assert call_kwargs["state"] == "crashed"
        assert "boom" in call_kwargs["error"]

    def test_no_op_when_not_running(self):
        """_state != 'running' 时不调用 finish"""
        run = _make_mock_run(state="success")
        run._sys_origin_excepthook = MagicMock()
        tp, val, tb = _make_exc_info(RuntimeError("no run"))
        Run._handle_except(run, tp, val, tb)
        run.finish.assert_not_called()

    def test_always_calls_saved_origin_excepthook(self):
        """无论是否有活跃 Run，始终调用注册时保存的原始 hook，而非 sys.__excepthook__"""
        run = _make_mock_run(state="success")
        saved_hook = MagicMock()
        run._sys_origin_excepthook = saved_hook
        tp, val, tb = _make_exc_info(RuntimeError("test"))
        Run._handle_except(run, tp, val, tb)
        saved_hook.assert_called_once_with(tp, val, tb)

    def test_calls_saved_hook_not_builtin(self):
        """当外层框架替换了 sys.excepthook 时，调用保存的外层 hook，而非内置默认 hook"""
        run = _make_mock_run()
        outer_framework_hook = MagicMock()
        run._sys_origin_excepthook = outer_framework_hook
        tp, val, tb = _make_exc_info(RuntimeError("outer"))
        with patch("sys.__excepthook__") as mock_builtin:
            Run._handle_except(run, tp, val, tb)
        outer_framework_hook.assert_called_once_with(tp, val, tb)
        mock_builtin.assert_not_called()

    def test_internal_error_doesnt_crash(self):
        """excepthook 内部出错时不向上抛出，仍调用保存的原始 hook"""
        run = _make_mock_run()
        run.finish.side_effect = Exception("internal boom")
        saved_hook = MagicMock()
        run._sys_origin_excepthook = saved_hook
        tp, val, tb = _make_exc_info(RuntimeError("outer"))
        Run._handle_except(run, tp, val, tb)
        saved_hook.assert_called_once_with(tp, val, tb)


class TestSigintHandler:
    def setup_method(self):
        self._original_sigint_handler = signal.getsignal(signal.SIGINT)

    def teardown_method(self):
        signal.signal(signal.SIGINT, self._original_sigint_handler)

    def test_calls_finish_aborted_when_running(self):
        """SIGINT handler 在实验运行中应调用 finish(state='aborted')，frame=None 时 error 无调用栈"""
        run = _make_mock_run()
        run._original_sigint_handler = signal.SIG_DFL
        with pytest.raises(KeyboardInterrupt):
            Run._handle_sigint(run, signal.SIGINT, None)
        run.finish.assert_called_once_with(state="aborted", error="KeyboardInterrupt by user", async_log_timeout=0)

    def test_error_contains_stack_when_frame_provided(self):
        """frame 不为 None 时，error 应包含调用栈信息"""
        import sys

        run = _make_mock_run()
        run._original_sigint_handler = signal.SIG_IGN
        # 用当前真实 frame 模拟信号打断场景
        frame = sys._getframe()
        Run._handle_sigint(run, signal.SIGINT, frame)
        call_kwargs = run.finish.call_args.kwargs
        assert call_kwargs["state"] == "aborted"
        assert "KeyboardInterrupt by user" in call_kwargs["error"]
        # 调用栈非空时 error 应包含文件路径信息
        assert "test_finish_hook.py" in call_kwargs["error"]

    def test_no_op_when_not_running(self):
        """_state != 'running' 时不调用 finish，仍抛出 KeyboardInterrupt"""
        run = _make_mock_run(state="success")
        run._original_sigint_handler = signal.SIG_DFL
        with pytest.raises(KeyboardInterrupt):
            Run._handle_sigint(run, signal.SIGINT, None)
        run.finish.assert_not_called()

    def test_calls_original_callable_handler(self):
        """如果原始 handler 是 callable，应调用它而非 raise KeyboardInterrupt"""
        run = _make_mock_run()
        original = MagicMock()
        run._original_sigint_handler = original
        Run._handle_sigint(run, signal.SIGINT, None)
        run.finish.assert_called_once_with(state="aborted", error="KeyboardInterrupt by user", async_log_timeout=0)
        original.assert_called_once_with(signal.SIGINT, None)

    def test_sig_ign_does_nothing(self):
        """如果原始 handler 是 SIG_IGN，应静默返回，不抛出 KeyboardInterrupt"""
        run = _make_mock_run()
        run._original_sigint_handler = signal.SIG_IGN
        # Should not raise
        Run._handle_sigint(run, signal.SIGINT, None)
        run.finish.assert_called_once_with(state="aborted", error="KeyboardInterrupt by user", async_log_timeout=0)

    def test_finish_error_still_restores_and_raises_keyboard_interrupt(self):
        """finish 抛异常时仍恢复原 handler 并抛出 KeyboardInterrupt"""
        run = _make_mock_run()
        run._original_sigint_handler = signal.SIG_DFL
        run.finish.side_effect = RuntimeError("finish failed")
        with patch("swanlab.sdk.internal.pkg.safe.console.trace") as mock_trace:
            with pytest.raises(KeyboardInterrupt):
                Run._handle_sigint(run, signal.SIGINT, None)
        mock_trace.assert_called_once()
        assert signal.getsignal(signal.SIGINT) == signal.SIG_DFL


class TestSigtermHandler:
    def setup_method(self):
        self._original_sigterm_handler = signal.getsignal(signal.SIGTERM)

    def teardown_method(self):
        signal.signal(signal.SIGTERM, self._original_sigterm_handler)

    def test_finishes_aborted_then_resends_signal_with_default_handler(self):
        """SIG_DFL：先 finish(state='aborted')，再恢复默认 handler 并重新发送 SIGTERM，进程以 SIGTERM 退出"""
        run = _make_mock_run()
        run._original_sigterm_handler = signal.SIG_DFL
        with patch("swanlab.sdk.internal.run.os.kill") as mock_kill:
            Run._handle_sigterm(run, signal.SIGTERM, None)
        run.finish.assert_called_once_with(state="aborted", error="Terminated by SIGTERM", async_log_timeout=0)
        assert signal.getsignal(signal.SIGTERM) == signal.SIG_DFL
        mock_kill.assert_called_once_with(ANY, signal.SIGTERM)

    def test_no_finish_when_not_running(self):
        """实验已结束时不调用 finish，但仍重新发送信号"""
        run = _make_mock_run(state="success")
        run._original_sigterm_handler = signal.SIG_DFL
        with patch("swanlab.sdk.internal.run.os.kill") as mock_kill:
            Run._handle_sigterm(run, signal.SIGTERM, None)
        run.finish.assert_not_called()
        mock_kill.assert_called_once()

    def test_calls_original_callable_handler(self):
        """原始 handler 为 callable 时调用它，不重新发送信号"""
        run = _make_mock_run()
        original = MagicMock()
        run._original_sigterm_handler = original
        with patch("swanlab.sdk.internal.run.os.kill") as mock_kill:
            Run._handle_sigterm(run, signal.SIGTERM, None)
        run.finish.assert_called_once_with(state="aborted", error="Terminated by SIGTERM", async_log_timeout=0)
        original.assert_called_once_with(signal.SIGTERM, None)
        mock_kill.assert_not_called()

    def test_sig_ign_does_nothing_more(self):
        """原始 handler 为 SIG_IGN 时只结束实验，不重新发送信号"""
        run = _make_mock_run()
        run._original_sigterm_handler = signal.SIG_IGN
        with patch("swanlab.sdk.internal.run.os.kill") as mock_kill:
            Run._handle_sigterm(run, signal.SIGTERM, None)
        run.finish.assert_called_once_with(state="aborted", error="Terminated by SIGTERM", async_log_timeout=0)
        mock_kill.assert_not_called()

    def test_finish_error_still_restores_and_resends_signal(self):
        """finish 抛异常时仍恢复原 handler 并重新发送 SIGTERM"""
        run = _make_mock_run()
        run._original_sigterm_handler = signal.SIG_DFL
        run.finish.side_effect = RuntimeError("finish failed")
        with (
            patch("swanlab.sdk.internal.pkg.safe.console.trace") as mock_trace,
            patch("swanlab.sdk.internal.run.os.kill") as mock_kill,
        ):
            Run._handle_sigterm(run, signal.SIGTERM, None)
        mock_trace.assert_called_once()
        assert signal.getsignal(signal.SIGTERM) == signal.SIG_DFL
        mock_kill.assert_called_once_with(ANY, signal.SIGTERM)


class TestSigintRegistration:
    """Run.__init__ 的 SIGINT / SIGTERM 注册应只在主线程进行（Ray actor 等非主线程环境不注册、不崩溃）"""

    def setup_method(self):
        self._saved_excepthook = sys.excepthook
        self._original_sigint_handler = signal.getsignal(signal.SIGINT)
        self._original_sigterm_handler = signal.getsignal(signal.SIGTERM)

    def teardown_method(self):
        sys.excepthook = self._saved_excepthook
        signal.signal(signal.SIGINT, self._original_sigint_handler)
        signal.signal(signal.SIGTERM, self._original_sigterm_handler)
        clear_run()

    def _init_run(self) -> Run:
        """在重 mock 下执行一次真实的 Run.__init__"""
        ctx = MagicMock()
        ctx.config.settings.integration.webhook.url = None
        ctx.config.settings.run.config = None
        with (
            patch("swanlab.sdk.internal.run.Components"),
            patch("swanlab.sdk.internal.run.DeliverProbeStartRequest"),
            patch("swanlab.sdk.internal.run.console"),
            patch("swanlab.sdk.internal.run.greeting"),
            patch("swanlab.sdk.internal.run.atexit"),
        ):
            return Run(ctx)

    def test_register_in_main_thread(self):
        """主线程 init：正常注册 SIGINT 与 SIGTERM handler"""
        run = self._init_run()
        assert run._is_main_thread is True
        for signum, method in ((signal.SIGINT, "_handle_sigint"), (signal.SIGTERM, "_handle_sigterm")):
            handler = signal.getsignal(signum)
            assert callable(handler)
            with patch.object(run, method) as dispatch:
                handler(signum, None)
                dispatch.assert_called_once_with(signum, None)

    @pytest.mark.parametrize("signum", [signal.SIGINT, signal.SIGTERM])
    def test_worker_finish_does_not_chain_or_retain_runs(self, signum):
        calls = []

        def original(sig, frame):
            calls.append((sig, frame))

        signal.signal(signum, original)
        refs = []
        handlers = []
        with ThreadPoolExecutor(max_workers=1) as pool:
            for _ in range(3):
                run = swanlab.init(project="worker-finish", mode="disabled")
                refs.append(weakref.ref(run))
                handlers.append(signal.getsignal(signum))
                pool.submit(run.finish).result(timeout=5)
                del run
        gc.collect()
        assert all(ref() is None for ref in refs)
        assert all(handler is handlers[0] for handler in handlers)
        handler = signal.getsignal(signum)
        assert callable(handler)
        handler(signum, None)
        assert calls == [(signum, None)]
        assert signal.getsignal(signum) is original

    def test_skip_in_non_main_thread(self):
        """非主线程 init（如 Ray actor）：跳过注册且不抛 ValueError"""
        holder = {}

        def target():
            try:
                holder["run"] = self._init_run()
            except Exception as e:  # noqa: BLE001
                holder["error"] = e

        before = signal.getsignal(signal.SIGINT)
        before_sigterm = signal.getsignal(signal.SIGTERM)
        t = threading.Thread(target=target)
        t.start()
        t.join()
        assert "error" not in holder, f"Run.__init__ raised in non-main thread: {holder.get('error')}"
        run = holder["run"]
        assert run._is_main_thread is False
        assert signal.getsignal(signal.SIGINT) == before
        assert signal.getsignal(signal.SIGTERM) == before_sigterm


class TestFinishSigintRestore:
    def setup_method(self):
        self._saved_excepthook = sys.excepthook

    def teardown_method(self):
        sys.excepthook = self._saved_excepthook

    def test_restore_only_in_main_thread(self):
        """清理钩子时仅当前为主线程才恢复 handler（子线程调用 signal.signal 会抛 ValueError）"""
        for in_main_thread, expected_calls in ((True, 2), (False, 0)):
            run = _make_real_finish_run()
            run._sigint_installed = True
            run._sigterm_installed = True
            with (
                patch("swanlab.sdk.internal.run.greeting.goodbye"),
                patch("swanlab.sdk.internal.run.run_with_progress") as mock_rwp,
                patch("swanlab.sdk.internal.run.atexit.unregister"),
                patch("swanlab.sdk.internal.run.signal.signal") as mock_signal,
                patch("swanlab.sdk.internal.run._in_main_thread", return_value=in_main_thread),
                patch("swanlab.sdk.internal.run.console.reset"),
            ):
                mock_rwp.return_value = ConfirmRunFinishResponse(success=True, message="OK")
                run.finish()
            assert mock_signal.call_count == expected_calls

    def test_finish_in_worker_thread_keeps_sigint_hook(self):
        """主线程 init()、子线程 finish()：不抛 ValueError，信号标记留给主线程收尾"""
        run = _make_real_finish_run()
        errors: list[BaseException] = []

        def target():
            try:
                run.finish()
            except BaseException as exc:  # noqa: BLE001
                errors.append(exc)

        with (
            patch("swanlab.sdk.internal.run.greeting.goodbye"),
            patch("swanlab.sdk.internal.run.run_with_progress") as mock_rwp,
            patch("swanlab.sdk.internal.run.console.reset"),
        ):
            mock_rwp.return_value = ConfirmRunFinishResponse(success=True, message="OK")
            worker = threading.Thread(target=target)
            worker.start()
            worker.join(timeout=10)

        assert not errors, f"子线程 finish() 抛出异常: {errors}"
        assert run.alive is False
        assert run._sigint_installed is True
        assert run._sigterm_installed is True
