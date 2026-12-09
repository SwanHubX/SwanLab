"""
@author: cunyue
@file: __init__.py
@time: 2026/4/19 18:59
@description: Run 组件工厂与生命周期管理
"""

from __future__ import annotations

from typing import Callable, Optional

from swanlab.sdk.internal.bus import EmitterProtocol, RunEmitter
from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.pkg import console, fork, safe
from swanlab.sdk.internal.run.components.asynctask import AsyncTaskManager
from swanlab.sdk.internal.run.components.config import (
    Config,
    create_run_config,
    create_unbound_run_config,
    deactivate_run_config,
)
from swanlab.sdk.internal.run.components.consumer import (
    DEFAULT_RECORD_BATCH,
    DEFAULT_RPC_BATCH,
    DEFAULT_STOP_FLUSH_TIMEOUT,
    BackgroundConsumer,
    ConsumerProtocol,
)
from swanlab.sdk.internal.run.components.null import NullConsumer, NullEmitter, NullTerminalProxy
from swanlab.sdk.internal.run.components.terminal import TerminalProxy, TerminalProxyProtocol
from swanlab.sdk.internal.run.components.watch import NullWatcher, TorchWatcher, WatcherProtocol

__all__ = [
    "Components",
    "Config",
    "ConsumerProtocol",
    "TerminalProxyProtocol",
    "WatcherProtocol",
    "AsyncTaskManager",
    "BackgroundConsumer",
    "NullConsumer",
    "NullEmitter",
    "NullTerminalProxy",
    "NullWatcher",
    "TorchWatcher",
]


class Components:
    """Run 运行时组件容器，统一管理所有组件的创建与生命周期。

    职责：
    - 创建所有运行时组件（工厂模式）
    - 编排组件启动顺序
    - 编排组件停止顺序

    Run 只持有 Components 引用，通过属性访问需要的组件。
    """

    def __init__(self, ctx: RunContext, *, is_alive: Optional[Callable[[], bool]] = None) -> None:
        """
        :param ctx: Run 上下文
        :param is_alive: Run 存活判定，透传给 watch 组件用于 hook 短路
        """
        self._ctx = ctx
        self._init_pid = fork.current_pid()

        # 核心组件
        self._asynctask = AsyncTaskManager()
        self._emitter = _factory_emitter(ctx)
        self._consumer = _factory_consumer(ctx, self._emitter)
        self._config = _factory_config(ctx, self._emitter)
        self._terminal: TerminalProxyProtocol = _factory_terminal(ctx, self._emitter, self._init_pid)
        self._watcher: WatcherProtocol = _factory_watcher(ctx, is_alive)

    # ----------------------------------
    # 组件访问
    # ----------------------------------

    @property
    def asynctask(self) -> AsyncTaskManager:
        return self._asynctask

    @property
    def consumer(self) -> ConsumerProtocol:
        return self._consumer

    @property
    def emitter(self) -> EmitterProtocol:
        return self._emitter

    @property
    def config(self) -> Config:
        return self._config

    @property
    def terminal(self) -> TerminalProxyProtocol:
        return self._terminal

    @property
    def watcher(self) -> WatcherProtocol:
        return self._watcher

    # ----------------------------------
    # 生命周期：启动
    # ----------------------------------

    def start(self) -> None:
        """启动所有组件，按依赖顺序编排。"""
        # 启动终端代理
        self._terminal.install()
        # 启动消费者线程
        self._consumer.start()

    # ----------------------------------
    # 生命周期：停止
    # ----------------------------------

    def stop(self, async_log_timeout: float | None = None) -> None:
        """停止所有组件，按反向依赖顺序编排。

        :param async_log_timeout: async_log 任务等待超时
        """
        # 0. 先摘掉 watch 的 PyTorch hook，避免停止过程中继续产生待上报直方图
        with safe.block(level="debug", message="watch unwatch failed during run stop"):
            self._watcher.unwatch()
        # 1. 等待异步任务完成
        console.debug("Waiting for async_log tasks to complete...")
        self._asynctask.shutdown(timeout=async_log_timeout)
        # 2. 停止终端代理（可能发射最后的 ConsoleEvent）
        console.debug("Stopping terminal proxy...")
        self._terminal.uninstall()

        # 3. 解绑 config
        deactivate_run_config()

        # 4. 停止消费者线程
        console.debug("Swanlab Run is finishing, waiting for logs to flush...")
        self._consumer.stop()
        self._consumer.join()


# ==========================================
# 工厂函数
# ==========================================


def _factory_emitter(ctx: RunContext) -> EmitterProtocol:
    if ctx.config.settings.mode == "disabled":
        return NullEmitter()
    return RunEmitter()


def _factory_consumer(
    ctx: RunContext,
    e: EmitterProtocol,
) -> ConsumerProtocol:
    if ctx.config.settings.mode == "disabled":
        return NullConsumer(ctx, e.queue)
    record_batch = ctx.config.settings.core.record_batch
    batch_size = min(DEFAULT_RECORD_BATCH, record_batch)
    rpc_batch_size = min(DEFAULT_RPC_BATCH, record_batch)
    consumer = BackgroundConsumer(
        ctx,
        e.queue,
        batch_size=batch_size,
        rpc_batch_size=rpc_batch_size,
        stop_timeout=DEFAULT_STOP_FLUSH_TIMEOUT,
    )
    if isinstance(e, RunEmitter):
        e.set_consumer_guard(lambda: consumer.accepting_events)
    return consumer


def _factory_config(ctx: RunContext, e: EmitterProtocol) -> Config:
    if ctx.config.settings.mode == "disabled":
        return create_unbound_run_config()
    return create_run_config(ctx.config_file, e.emit, skip_store=ctx.config.settings.core.skip_store)


def _factory_terminal(ctx: RunContext, e: EmitterProtocol, init_pid: int) -> TerminalProxyProtocol:
    settings = ctx.config.settings
    if settings.mode == "disabled" or settings.terminal.proxy_type == "none":
        return NullTerminalProxy()
    return TerminalProxy(
        emitter=e,
        proxy_type=settings.terminal.proxy_type,
        max_log_length=settings.terminal.max_length,
        init_pid=init_pid,
    )


def _factory_watcher(ctx: RunContext, is_alive: Optional[Callable[[], bool]]) -> WatcherProtocol:
    if ctx.config.settings.mode == "disabled":
        return NullWatcher()
    return TorchWatcher(is_alive=is_alive)
