"""
@author: cunyue
@file: __init__.py
@time: 2026/4/11 14:39
@description: 异步任务管理器组件，专为 swanlab.async_log 设计

线程安全说明：
  submit() 与 finish() 的状态转换在 Run._api_lock 下互斥，进入 shutdown() 前已禁止新提交。
  Future 完成回调（_on_done）在 api-lock 外运行，回调中会从 _handles 移除已完成的 handle，
  因此 _handles 的增删需要 _handles_lock 保护。

回调时序说明：
  CPython 的 Future 实现中，set_result/set_exception 先唤醒等待者（notify_all），
  再执行回调列表（_invoke_callbacks）。因此 f.result() 可能在回调执行之前返回。
  这意味着 shutdown 仅等 f.result() 是不够的——on_success（即 Run.log()）
  可能还没执行，finish() 就先发了信号关闭 consumer，导致数据丢失。

  解决方案：每个任务关联一个 threading.Event，在回调末尾 set，shutdown 同时
  等待 future 完成和回调完成。回调完成后自动从 _handles 中移除 handle，
  保证 _handles 不会无限增长。
"""

import asyncio
import multiprocessing
import threading
import time
from concurrent.futures import Future, ProcessPoolExecutor, ThreadPoolExecutor
from typing import Any, Callable, Optional

from swanlab.sdk.internal.bus import worker
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.typings.run import AsyncLogType


class _TaskHandle:
    """每个 async_log 任务关联的句柄，用于追踪回调完成状态。"""

    __slots__ = ("future", "callback_done", "loop")

    def __init__(self, future: Future, loop: Optional[asyncio.AbstractEventLoop]):
        self.loop = loop
        self.future = future
        # 回调完成后 set，shutdown 同时等待此事件
        self.callback_done = threading.Event()


class AsyncTaskManager:
    """异步任务管理器，将 func 包装为对应模式的异步任务，完成后通过回调写入日志。

    线程池、进程池均为懒初始化，首次 submit 使用对应 mode 时才创建。
    asyncio 模式复用当前运行中的事件循环，不自行创建。
    """

    def __init__(self, max_thread_workers: int = 4, max_process_workers: int = 2):
        self._max_thread_workers = max_thread_workers
        self._max_process_workers = max_process_workers

        self._thread_pool: Optional[ThreadPoolExecutor] = None
        self._spawn_pool: Optional[ProcessPoolExecutor] = None
        self._fork_pool: Optional[ProcessPoolExecutor] = None
        self._handles: list[_TaskHandle] = []
        # 保护 _handles 的增删：submit（api-lock 内）和 _on_done（api-lock 外）并发访问
        self._handles_lock = threading.Lock()

    # ----------------------------------
    # 懒初始化
    # ----------------------------------

    def _ensure_thread_pool(self) -> ThreadPoolExecutor:
        if self._thread_pool is None:
            self._thread_pool = ThreadPoolExecutor(
                max_workers=self._max_thread_workers, initializer=worker.mark_async_worker
            )
        return self._thread_pool

    def _ensure_spawn_pool(self) -> ProcessPoolExecutor:
        if self._spawn_pool is None:
            ctx = multiprocessing.get_context("spawn")
            self._spawn_pool = ProcessPoolExecutor(max_workers=self._max_process_workers, mp_context=ctx)
        return self._spawn_pool

    def _ensure_fork_pool(self) -> ProcessPoolExecutor:
        if self._fork_pool is None:
            ctx = multiprocessing.get_context("fork")
            self._fork_pool = ProcessPoolExecutor(max_workers=self._max_process_workers, mp_context=ctx)
        return self._fork_pool

    # ----------------------------------
    # 公开接口
    # ----------------------------------

    def submit(
        self,
        func: Callable,
        args: tuple = (),
        kwargs: Optional[dict] = None,
        step: Optional[int] = None,
        mode: AsyncLogType = "threading",
        on_success: Optional[Callable[[Any, Optional[int]], None]] = None,
        on_error: Optional[Callable[[], None]] = None,
    ) -> Future:
        """提交异步任务，返回 Future。

        :param func: 要执行的函数（asyncio 模式下须为 ``async def``）
        :param args: 位置参数
        :param kwargs: 关键字参数
        :param step: 日志 step，透传给 on_success
        :param mode: 执行模式
        :param on_success: 成功回调 ``on_success(result, step)``
        :param on_error: 失败回调 ``on_error()``
        :return: concurrent.futures.Future
        """
        if kwargs is None:
            kwargs = {}

        if mode == "asyncio":
            future = Future()
        elif mode == "threading":
            future = self._ensure_thread_pool().submit(func, *args, **kwargs)
        elif mode == "spawn":
            future = self._ensure_spawn_pool().submit(func, *args, **kwargs)
            # spawn 的完成回调在父进程的管理线程执行。已完成的 Future 会在注册者
            # 线程同步调用回调，取消也可能由用户线程触发，不能将这两种线程标为工作线程。
            submitter = threading.current_thread()

            def mark_manager(f: Future) -> None:
                if not f.cancelled() and threading.current_thread() is not submitter:
                    worker.mark_async_worker()

            future.add_done_callback(mark_manager)
        elif mode == "fork":
            future = self._ensure_fork_pool().submit(func, *args, **kwargs)
        else:
            raise ValueError(f"Invalid mode: {mode!r}, expected one of 'asyncio', 'threading', 'spawn', 'fork'")

        handle = _TaskHandle(future, asyncio.get_running_loop() if mode == "asyncio" else None)
        if mode == "asyncio":
            self._submit_asyncio(func, args, kwargs, handle)
        with self._handles_lock:
            self._handles.append(handle)
        future.add_done_callback(lambda f: self._on_done(f, step, on_success, on_error, handle))
        return future

    def check_can_wait(self) -> None:
        """同步 finish 不能在有待完成协程的同一事件循环中等待自己。"""
        try:
            loop = asyncio.get_running_loop()
        except RuntimeError:
            return
        with self._handles_lock:
            if any(handle.loop is loop for handle in self._handles):
                raise RuntimeError(
                    "Pending async_log tasks need this event loop. Await them first or use "
                    "`await asyncio.to_thread(run.finish)`."
                )

    def shutdown(self, timeout: Optional[float] = None) -> None:
        """等待所有已提交任务完成并关闭资源。finish 时调用。

        等价于 wait_all + 释放线程池/进程池。调用后不可再 submit。
        timeout 为总等待时间，而非单任务等待时间。
        """
        # 1. 快照当前 handles，避免遍历时被回调修改列表
        with self._handles_lock:
            handles = list(self._handles)

        # 2. 等待所有任务执行完毕且回调已触发
        deadline = None if timeout is None else time.monotonic() + timeout
        for h in handles:
            # 2.1 检测是否超时
            remaining = None if deadline is None else max(0.0, deadline - time.monotonic())
            if remaining is not None and remaining <= 0:
                pending = sum(1 for h2 in handles if not h2.callback_done.is_set())
                if pending > 0:
                    console.warning(f"async_log: timeout reached, {pending} task(s) still pending")
                break
            # 2.2 等待任务完成
            # noinspection PyBroadException
            try:
                h.future.result(timeout=remaining)
            except Exception:
                # 任务异常已通过 on_error 回调处理，此处仅确保等待不中断
                pass
            remaining = None if deadline is None else max(0.0, deadline - time.monotonic())
            if remaining is not None and remaining <= 0:
                break
            # 等待回调完成（on_success/on_error 执行完毕）
            h.callback_done.wait(timeout=remaining)

        # 3. 释放池资源，虽然我们已经等待所有任务完成，但是更安全的做法是等待池中所有工作线程空闲后再释放
        if self._thread_pool is not None:
            self._thread_pool.shutdown(wait=True)
        if self._spawn_pool is not None:
            self._spawn_pool.shutdown(wait=True)
        if self._fork_pool is not None:
            self._fork_pool.shutdown(wait=True)

    # ----------------------------------
    # asyncio 桥接
    # ----------------------------------

    def _submit_asyncio(self, func: Callable, args: tuple, kwargs: dict, handle: _TaskHandle) -> None:
        """桥接双方的取消。Future 取消只代表收到请求，Task 退出后才能让 finish 放行。"""
        loop = handle.loop
        assert loop is not None
        bridge = handle.future

        async def _run():
            with worker.async_task():
                if not bridge.cancelled():
                    return await func(*args, **kwargs)

        task = loop.create_task(_run())

        def cancel_task(future: Future) -> None:
            if not future.cancelled() or task.done():
                return
            try:
                current_loop = asyncio.get_running_loop()
            except RuntimeError:
                current_loop = None
            if current_loop is loop:
                # 同一循环中立即取消，避免已经排队的唤醒回调抢先恢复协程。
                task.cancel()
            else:
                loop.call_soon_threadsafe(task.cancel)

        @worker.async_task()
        def complete(done: asyncio.Task) -> None:
            try:
                if done.cancelled():
                    bridge.cancel()
                    # Future.cancel() 不唤醒 concurrent.futures.wait / as_completed 的等待者。
                    bridge.set_running_or_notify_cancel()
                    return
                # 即使调用者已取消，也要取走异常，避免事件循环报告未处理异常。
                error = done.exception()
                if bridge.set_running_or_notify_cancel():
                    if error is None:
                        bridge.set_result(done.result())
                    else:
                        bridge.set_exception(error)
            finally:
                if bridge.cancelled():
                    self._release(handle)

        bridge.add_done_callback(cancel_task)
        task.add_done_callback(complete)

    # ----------------------------------
    # 回调（在 api-lock 之外运行）
    # ----------------------------------

    def _on_done(
        self,
        future: Future,
        step: Optional[int],
        on_success: Optional[Callable[[Any, Optional[int]], None]],
        on_error: Optional[Callable[[], None]],
        handle: _TaskHandle,
    ) -> None:
        if future.cancelled():
            # 已取消的排队任务不触发业务回调。协程可能尚在执行 finally，由 complete 清理。
            if handle.loop is None:
                self._release(handle)
            return
        # noinspection PyBroadException
        try:
            result = future.result()
            if on_success is not None:
                on_success(result, step)
        except Exception:
            if on_error is not None:
                on_error()
        finally:
            self._release(handle)

    def _release(self, handle: _TaskHandle) -> None:
        with self._handles_lock:
            self._handles.remove(handle)
        handle.callback_done.set()
