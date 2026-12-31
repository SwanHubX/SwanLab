"""
@author: cunyue
@file: __init__.py
@time: 2026/3/12
@description: SwanLab SDK 运行模块，涉及：
1. 数据处理 (基于 Event-Bus 事件驱动架构)
2. 运行、实验上下文管理
3. 触发异步微批处理落盘与回调
"""

import atexit
import glob
import os
import signal
import sys
import threading
import time
import traceback
from concurrent.futures import Future
from functools import cached_property, wraps
from pathlib import Path
from types import TracebackType
from typing import Any, Callable, List, Literal, Mapping, Optional, Tuple, Type, Union, cast, get_args

from google.protobuf.timestamp_pb2 import Timestamp

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    DeliverRunFinishRequest,
)
from swanlab.proto.swanlab.grpc.probe.v1.probe_pb2 import DeliverProbeStartRequest
from swanlab.proto.swanlab.operation.v1.operation_pb2 import (
    CLOUD_STATE_ATTACHED,
    CLOUD_STATE_FAILED,
    CLOUD_STATE_PENDING,
    CLOUD_STATE_UNSPECIFIED,
    OperationStats,
)
from swanlab.proto.swanlab.run.v1.run_pb2 import FinishRecord
from swanlab.sdk.internal.bus import FileSaveEvent, MetricDefineEvent, MetricLogEvent
from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.core_python import client
from swanlab.sdk.internal.pkg import adapter, console, fork, helper, safe, throttle, timer
from swanlab.sdk.internal.run import greeting
from swanlab.sdk.internal.run.components import Components
from swanlab.sdk.internal.run.components.config import Config
from swanlab.sdk.internal.run.components.watch import DEFAULT_MAX_SAMPLES
from swanlab.sdk.internal.run.finish_retry import retry_finish_call
from swanlab.sdk.internal.run.progress import run_with_progress
from swanlab.sdk.internal.run.transforms import (
    Audio,
    ECharts,
    Histogram,
    Html,
    Image,
    Molecule,
    Object3D,
    Text,
    Video,
    normalize_media_input,
)
from swanlab.sdk.typings.run import (
    AsyncLogType,
    FinishType,
    ModeType,
    SaveType,
    WatchLogType,
    WatchModelsType,
    WatchPatternsType,
)
from swanlab.sdk.typings.run.transforms import CaptionsType
from swanlab.sdk.typings.run.transforms.audio import AudioDatasType, AudioRatesType
from swanlab.sdk.typings.run.transforms.echarts import EChartsDatasType
from swanlab.sdk.typings.run.transforms.histogram import (
    HistogramBins,
    HistogramInput,
)
from swanlab.sdk.typings.run.transforms.html import HtmlDatasType
from swanlab.sdk.typings.run.transforms.image import ImageDatasType, ImageFilesType, ImageModesType, ImageSizesType
from swanlab.sdk.typings.run.transforms.molecule import MoleculeDatasType
from swanlab.sdk.typings.run.transforms.object3d import Object3DDatasType
from swanlab.sdk.typings.run.transforms.text import TextDatasType
from swanlab.sdk.typings.run.transforms.video import VideoDatasType, VideoFormat

from . import fmt

__all__ = ["Run", "has_run", "get_run", "set_run", "clear_run"]


def _in_main_thread() -> bool:
    """当前线程是否为主线程。signal.signal() 只允许在主线程调用。"""
    return threading.current_thread() is threading.main_thread()


def _finish_on_signal(run: "Run", message: str, error: str) -> None:
    """信号 handler 的公共收尾逻辑。

    Python 信号 handler 在主线程同步执行期间事件循环无法推进，因此不能无限等待
    依赖事件循环的 asyncio async_log 任务，否则 SIGINT / SIGTERM 收尾会死锁。
    """
    if not run.alive:
        return
    with safe.block(message="SwanLab failed to finish run on signal"):
        console.info(message)
        run.finish(state="aborted", error=error, async_log_timeout=0)


def with_api(cmd: str, must_alive: bool = True):
    """Run API 装饰器，统一处理：fork 检测、存活校验、线程安全

    :param cmd: API 命令名，用于错误信息
    :param must_alive: True 时要求 Run 存活，False 时仅做线程安全（如 finish 允许在非存活状态调用）
    """

    def decorator(f):
        @wraps(f)
        def wrapper(self: "Run", *args, **kwargs):
            if fork.is_forked(self._init_pid):
                raise RuntimeError(
                    "SwanLab Run does not support fork yet. Use `multiprocessing.set_start_method('spawn')` "
                    "or call `swanlab.init()` in the child process."
                )
            if must_alive and not self.alive:
                raise RuntimeError(f"`{cmd}` requires an active Run, call `swanlab.init()` first.")
            with self._api_lock:
                return f(self, *args, **kwargs)

        return wrapper

    return decorator


class Run:
    """A SwanLab run for tracking experiments.

    This class represents a single experiment run and provides methods for logging
    metrics, artifacts, and metadata. Typically created via `swanlab.init()` and
    accessed via `swanlab.get_run()`.

    Attributes:

        config: Configuration object for storing hyperparameters.

        id: Unique identifier for this run.

        dir: Local directory where run data is stored.

        url: Online URL for this run (None in local/offline/disabled mode).

    Examples:

        Access run properties:

        >>> import swanlab
        >>> run = swanlab.init(mode="local", project="my_project")
        >>> print(run.id)
        >>> print(run.dir)
        >>> swanlab.finish()

        Log metrics:

        >>> import swanlab
        >>> run = swanlab.init(mode="local")
        >>> run.log({"loss": 0.5, "accuracy": 0.95})
        >>> swanlab.finish()
    """

    # 类级默认值：保证仅通过 __new__ 构造的测试替身也能安全读取云端状态字段
    _STATUS_POLL_INTERVAL: float = 2.0
    _UPLOAD_WARN_INTERVAL: float = 30.0
    _path: Optional[str] = None
    _cloud_state: int = CLOUD_STATE_UNSPECIFIED
    _cloud_error: Optional[str] = None
    _fallback_error: Optional[str] = None
    _cloud_link_printed: bool = False
    _cloud_failure_reported: bool = False
    _upload_degraded: bool = False
    _upload_warn_throttle: Optional[throttle.WarningThrottle] = None
    _status_timer: Optional[timer.Timer] = None

    def __init__(self, ctx: RunContext, path: Optional[str] = None, *, fallback_error: Optional[str] = None):
        # 1. 基础状态、组件准备
        self._ctx = ctx
        self._is_main_thread = threading.current_thread() is threading.main_thread()
        # 运行实验路径，/:username/:project_name/:run_id
        self._path = path
        self._cloud_state = CLOUD_STATE_ATTACHED if path else CLOUD_STATE_UNSPECIFIED
        self._cloud_error = None
        self._fallback_error = fallback_error
        self._cloud_link_printed = bool(path)
        self._cloud_failure_reported = False
        self._upload_degraded = False
        self._upload_warn_throttle = throttle.WarningThrottle(
            self._UPLOAD_WARN_INTERVAL, clock=lambda: time.monotonic()
        )
        self._status_timer = None
        self._state: Union[FinishType, Literal["running"]] = "running"
        self._init_pid = fork.current_pid()
        # 外部API锁，防止并发调用
        self._api_lock = threading.RLock()
        # skip_store 下 live 策略降级为 now 的告警是否已发出（每 Run 一次）
        self._skip_store_live_warned = False
        # watch 回调通过 Run 存活状态决定是否继续采集
        self._components = Components(ctx, is_alive=lambda: self.alive)
        # 回调器
        self._callbacker = self._ctx.callbacker
        # 独立组件
        self._core = self._ctx.core
        self._probe = self._ctx.probe
        # 2. 注册副作用
        self._atexit_registered = False
        self._excepthook_installed = False
        self._sigint_installed = False
        self._sigterm_installed = False
        self._fork_registered = False
        self._components_started = False
        self._probe_started = False
        try:
            # 设置全局运行实例
            set_run(self)
            # fork 子进程替换为不持有父进程资源的 Core 占位
            fork.register(self._handle_fork)
            self._fork_registered = True
            # 注册退出钩子
            self._sys_origin_excepthook = sys.excepthook
            atexit.register(self._handle_atexit)
            self._atexit_registered = True
            sys.excepthook = self._handle_except
            self._excepthook_installed = True
            # 注册 SIGINT / SIGTERM handler，确保 Ctrl+C、kill、docker stop 等能可靠地将实验标记为 aborted。
            # SIGTERM 默认直接终止进程且不触发 atexit；sys.excepthook 在主线程阻塞于 C 扩展时也可能无法触发。
            # signal() 仅允许在主线程调用；Ray actor 等非主线程环境下跳过注册，
            # atexit / excepthook 钩子仍然生效
            self._original_sigint_handler = signal.getsignal(signal.SIGINT)
            sigterm_handler = signal.getsignal(signal.SIGTERM)
            # getsignal() 对非 Python 安装的 handler 返回 None，此时按 SIG_DFL 处理
            self._original_sigterm_handler = signal.SIG_DFL if sigterm_handler is None else sigterm_handler
            if self._is_main_thread:
                signal.signal(signal.SIGINT, self._handle_sigint)
                self._sigint_installed = True
                signal.signal(signal.SIGTERM, self._handle_sigterm)
                self._sigterm_installed = True

            # 3. 启动组件 + 初始化日志
            # 回调的path在path为空的时候自动生成一个/:project_name/:run_id，否则使用path
            run_settings = ctx.config.settings
            assert run_settings.project.name, "project name is required when init run"
            assert run_settings.run.id, "run id is required when init run"
            run_path = path or f"/{run_settings.project.name}/{run_settings.run.id}"
            callback_settings = run_settings.model_copy(deep=True)
            self._callbacker.on_run_initialized(self._ctx.run_dir, run_path, settings=callback_settings)
            # 启动组件（先置位，确保 start 中途失败也能回滚已创建的线程）
            self._components_started = True
            self._components.start()
            # 启动硬件监控探针
            # skip_store 下不传递 run_dir，probe 负责将 metadata 信息注入 SaveRecord.payload
            probe_run_dir = None if run_settings.core.skip_store else self._ctx.run_dir
            start_request = DeliverProbeStartRequest(
                probe_settings=run_settings.to_probe_proto(
                    run_id=run_settings.run.id,
                    run_dir=probe_run_dir,
                    global_system_step=self._ctx.global_system_step,
                )
            )
            self._probe_started = True
            self._probe.deliver_probe_start(start_request)
            # skip_store 下没有 debug 目录，诊断日志只输出终端
            if self.mode == "disabled" or run_settings.core.skip_store:
                console.init(bind_to=None)
            else:
                console.init(bind_to=self._ctx.debug_dir)
            greeting.welcome(self._ctx, self)
            self._start_status_monitor()
        except BaseException as exc:
            self._abort_init(exc)
            raise

    # ----------------------------------
    # 私有钩子
    # ----------------------------------

    def _handle_sigint(self, signum: int, frame: Any) -> None:
        """SIGINT handler：确保 Ctrl+C 能可靠地将实验标记为 aborted。

        sys.excepthook 依赖 Python 层面抛出 KeyboardInterrupt，但当主线程阻塞在 C 扩展（NumPy/PyTorch 等）时，
        KeyboardInterrupt 可能无法正常传播到 excepthook。
        此 handler 作为额外防线，在信号层直接处理。
        """
        stack = "".join(traceback.format_stack(frame)).strip() if frame is not None else ""
        error = f"KeyboardInterrupt by user\n{stack}" if stack else "KeyboardInterrupt by user"
        try:
            _finish_on_signal(self, "KeyboardInterrupt by user", error)
        finally:
            # 恢复原始 handler 并重新发送信号，让进程正常终止
            signal.signal(signal.SIGINT, self._original_sigint_handler)
            if self._original_sigint_handler is not signal.SIG_IGN:
                if callable(self._original_sigint_handler):
                    self._original_sigint_handler(signum, frame)
                else:
                    # The default handler (SIG_DFL) raises KeyboardInterrupt.
                    raise KeyboardInterrupt

    def _handle_sigterm(self, signum: int, frame: Any) -> None:
        """SIGTERM handler：在进程被终止前将实验标记为 aborted。

        SIGTERM 的默认处理会直接终止进程，既不抛出异常也不执行 atexit。
        结束实验后恢复原始 handler 并重新发送信号，进程仍以 SIGTERM 的退出码结束。
        """
        try:
            _finish_on_signal(self, "Terminated by SIGTERM", "Terminated by SIGTERM")
        finally:
            signal.signal(signal.SIGTERM, self._original_sigterm_handler)
            if self._original_sigterm_handler is not signal.SIG_IGN:
                if callable(self._original_sigterm_handler):
                    self._original_sigterm_handler(signum, frame)
                else:
                    # SIG_DFL：handler 已恢复为默认处理，重新发送信号让进程照常终止
                    os.kill(os.getpid(), signal.SIGTERM)

    def _handle_atexit(self) -> None:
        """程序正常退出时自动结束当前运行"""
        if not self.alive:
            return
        console.debug("SwanLab Run is finishing at exit...")
        self.finish()

    def _handle_except(self, tp: Type[BaseException], val: BaseException, tb: Optional[TracebackType]) -> None:
        """全局异常捕获，将实验标记为 crashed 或 aborted"""
        with safe.block(message="SwanLab failed to handle excepthook"):
            if self.alive:
                state: FinishType = "crashed"
                if tp is KeyboardInterrupt:
                    console.info("KeyboardInterrupt by user, aborting run...")
                    state = "aborted"
                else:
                    console.info("Error happened while training")
                full_error_msg = "".join(traceback.format_exception(tp, val, tb))
                self.finish(state=state, error=full_error_msg)
        self._sys_origin_excepthook(tp, val, tb)

    def _handle_fork(self) -> None:
        """fork 子进程：替换为不持有父进程资源的 Core 占位。

        该回调运行在 fork 子进程，禁止获取可能被其它线程持有的锁或写日志。
        CorePython 等不支持 detach 的实现保持原对象，API 层仍会以 fork 错误拦截。
        """
        # 子进程不会继承父进程后台线程，直接清空句柄即可（fork 回调内不得加锁或写日志）
        self._status_timer = None
        try:
            self._core = self._core.fork()
        except Exception:
            pass

    def _abort_init(self, cause: Optional[BaseException] = None) -> None:
        """init 失败回滚：停组件与 probe、回收 Core、撤销 hook 和全局实例。

        可重复调用；回滚过程不覆盖原始 init 异常。
        """
        if self._state != "running":
            return
        self._state = "crashed"
        self._stop_status_monitor()
        if self._probe_started:
            with safe.block(level="debug", message="probe finish failed during init abort"):
                self._probe.deliver_probe_finish()
        if self._components_started:
            with safe.block(level="debug", message="components stop failed during init abort"):
                self._components.stop()
        with safe.block(level="debug", message="core abort failed during init"):
            self._core.abort(cause)
        self._cleanup_hooks()
        if _current_run is self:
            clear_run()
        with safe.block(level="debug", message="console reset failed during init abort"):
            console.reset()

    def _cleanup_hooks(self) -> None:
        """撤销 init 期注册的全局钩子；可重复调用。

        init() 在主线程、finish() 在子线程时，signal.signal() 会抛 ValueError，
        因此信号 handler 只在当前确为主线程时才恢复；否则保留 _sigint_installed /
        _sigterm_installed 标记，交给对应 handler 在真正收到信号的主线程上收尾。
        """
        if self._fork_registered:
            with safe.block(level="debug", message="fork hook unregister failed"):
                fork.unregister(self._handle_fork)
            self._fork_registered = False
        if self._atexit_registered:
            atexit.unregister(self._handle_atexit)
            self._atexit_registered = False
        if self._excepthook_installed:
            sys.excepthook = self._sys_origin_excepthook
            self._excepthook_installed = False
        if self._sigint_installed and _in_main_thread():
            self._sigint_installed = False
            signal.signal(signal.SIGINT, self._original_sigint_handler)
        if self._sigterm_installed and _in_main_thread():
            self._sigterm_installed = False
            signal.signal(signal.SIGTERM, self._original_sigterm_handler)

    def _report_local_recovery(self, message: str) -> None:
        """confirm 失败且本地副本完整时，提示从 run-*.swanlab 恢复。"""
        if self.mode != "online":
            return
        # 仅当 Core 明确告知已保存本地时提示，避免本地副本不完整时误报。
        if "saved locally" not in message:
            return
        console.warning(
            f"Data is saved at: {self._ctx.run_file}",
            f"After resolving the issue, upload it with `swanlab sync {self._ctx.run_dir}`.",
        )

    # ----------------------------------
    # 公开辅助属性
    # ----------------------------------

    @cached_property
    def id(self) -> str:
        """
        Current run ID.

        :return: Run ID
        """
        assert self._ctx.config.settings.run.id is not None, "Run id is not set."
        return self._ctx.config.settings.run.id

    @cached_property
    def mode(self) -> ModeType:
        """
        Current run mode.

        :return: Run mode
        """
        assert self._ctx.config.settings.mode is not None, "Run mode is not set."
        return self._ctx.config.settings.mode

    @cached_property
    def name(self) -> str:
        """
        Current run name, equal to experiment name.
        """
        assert self._ctx.config.settings.experiment.name is not None, "Experiment name is not set."
        return self._ctx.config.settings.experiment.name

    @cached_property
    def dir(self) -> Path:
        """
        Current run directory.

        :return: Run directory path
        """
        assert self._ctx.run_dir is not None, "Run dir is not set."
        return self._ctx.run_dir

    def _update_cloud_status_from_stats(self, resp: Any) -> Optional[OperationStats]:
        """从统计响应同步最新云端绑定状态、真实路径和失败原因，并返回解析后的统计对象。"""
        if not getattr(resp, "success", False) or not hasattr(resp, "stats") or not resp.HasField("stats"):
            return None
        stats = resp.stats
        if stats.HasField("cloud"):
            cloud = stats.cloud
            self._cloud_state = cloud.state
            if cloud.path:
                self._path = cloud.path
            if cloud.error:
                self._cloud_error = cloud.error
        return stats

    def _sync_cloud_status(self) -> None:
        """当云端路径尚未确定且 Run 仍存活时，主动拉取一次最新云端状态。"""
        if self._path or self.mode != "online" or not self.alive or not hasattr(self, "_core"):
            return
        with safe.block(level="debug", message="sync cloud status failed"):
            self._update_cloud_status_from_stats(self._core.get_operation_stats())

    def _start_status_monitor(self) -> None:
        """在支持运行期状态上报的 online Run 上启动轻量定时器，及时向终端同步恢复或暂停提示。"""
        if self.mode != "online" or getattr(self._core, "reports_runtime_stats", False) is not True:
            return
        self._status_timer = timer.Timer(
            self._poll_runtime_stats,
            interval=self._STATUS_POLL_INTERVAL,
            name="SwanLab·StatusMonitor",
        ).start()

    def _stop_status_monitor(self) -> None:
        """取消并等待运行期状态定时器退出，避免 finish/close 阶段竞态访问 Core。"""
        status_timer = self._status_timer
        self._status_timer = None
        if status_timer is not None:
            status_timer.cancel()
            status_timer.join(timeout=1.0)

    def _poll_runtime_stats(self) -> None:
        """拉取一次 Core 状态快照并在状态跃迁时输出终端提示。"""
        if not self.alive:
            return
        with safe.block(level="debug", message="runtime status poll failed"):
            self._handle_runtime_stats(self._core.get_operation_stats())

    def _handle_runtime_stats(self, resp: Any) -> None:
        """根据 Core 上报的 cloud / upload 状态快照，在状态变化时向终端打印一次性提示。"""
        if not self.alive:
            return
        stats = self._update_cloud_status_from_stats(resp)
        if stats is None:
            return

        if not self._cloud_link_printed and self._path:
            self._cloud_link_printed = True
            console.info("♻️ Connected to SwanLab online service; uploading local records.")
            greeting.print_cloud_link(self)
        elif not self._cloud_failure_reported and self._cloud_state == CLOUD_STATE_FAILED:
            self._cloud_failure_reported = True
            detail = f": {self._cloud_error}" if self._cloud_error else ""
            with console.skip_capture():
                console.error(f"❌ Failed to connect to SwanLab online service{detail}.")
                console.warning(
                    f"⚠️ Records saved to {self._ctx.run_dir}; upload later with `swanlab sync {self._ctx.run_dir}`."
                )

        # attach 失败不额外刷上传失败/暂停告警
        if stats.HasField("cloud") and stats.cloud.state in (CLOUD_STATE_PENDING, CLOUD_STATE_FAILED):
            return
        if stats.HasField("upload"):
            if self._upload_warn_throttle is None:
                self._upload_warn_throttle = throttle.WarningThrottle(
                    self._UPLOAD_WARN_INTERVAL, clock=lambda: time.monotonic()
                )
            suspended = bool(stats.upload.suspended)
            retrying = bool(stats.upload.retrying)
            if suspended or retrying:
                if not self._upload_degraded:
                    self._upload_warn_throttle.reset()
                if self._upload_warn_throttle.should_emit():
                    with console.skip_capture():
                        if suspended:
                            console.warning(
                                "🚨 Upload paused due to network or server issues; "
                                "data is saved locally and will resume automatically."
                            )
                        else:
                            console.warning("🚨 Upload failed due to network or server issues, retrying automatically.")
                self._upload_degraded = True
            elif self._upload_degraded:
                self._upload_degraded = False
                self._upload_warn_throttle.reset()
                console.info("✅ Upload recovered, resuming normally.")

    def _require_cloud_path(self, attr: Literal["path", "url"]) -> str:
        """读取已绑定的云端路径；未绑定时按在线等待或失败状态给出明确异常。"""
        if self.mode != "online":
            raise ValueError(
                f"Run {attr} is unavailable because the current run is not using SwanLab online mode. "
                "Please initialize SwanLab with online mode to access the run path."
            )
        if not self._path:
            self._sync_cloud_status()
        if self._path:
            return self._path
        if self._cloud_state == CLOUD_STATE_FAILED:
            detail = f": {self._cloud_error}" if self._cloud_error else ""
            raise ValueError(
                f"Run {attr} is unavailable because the connection to SwanLab online service failed{detail}. "
                f"Data is saved at {self._ctx.config.run_dir}; after resolving the issue, "
                f"upload it with `swanlab sync {self._ctx.config.run_dir}`."
            )
        raise ValueError(
            f"Run {attr} is unavailable because the run has not connected to SwanLab online service yet "
            "(reconnection is still in progress)."
        )

    @property
    def path(self) -> str:
        """
        Current run path in the format of /:username/:project_name/:run_id.

        :return: Run path
        """
        return self._require_cloud_path("path")

    @property
    def url(self) -> str:
        """
        Current run URL if in online mode, otherwise raises ValueError.
        :return: Run URL
        """
        path = self._require_cloud_path("url")
        settings = self._ctx.config.settings
        return f"{settings.web_host}{helper.fmt_run_path(path)}"

    @cached_property
    def config(self) -> Config:
        return self._components.config

    @property
    def _passive(self) -> bool:
        """被动模式：仅解析验证，不产生任何副作用（文件IO、网络、线程等）。

        当前 disabled 模式为被动模式，未来其他需要跳过运行时组件的模式也可复用此属性。
        """
        return self.mode == "disabled"

    @property
    def alive(self) -> bool:
        """
        If the run is alive. You can log metrics if the run is alive.
        :return: True if the run is alive, False otherwise
        """
        return not fork.is_forked(self._init_pid) and self._state == "running"

    # ----------------------------------
    # 上下文管理器，允许用户以 with 语句启动和结束运行
    # ----------------------------------
    def __enter__(self) -> "Run":
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        if exc_type is not None:
            full_error = "".join(traceback.format_exception(exc_type, exc_val, exc_tb))
            self.finish(state="aborted" if exc_type is KeyboardInterrupt else "crashed", error=full_error)
        else:
            self.finish()

    # ----------------------------------
    # 公开 API：只负责验证输入并发事件
    # ----------------------------------
    @with_api("run.log()")
    def log(self, data: Mapping[str, Any], step: Optional[int] = None):
        """Log a dictionary of metrics for the current step.

        Histograms collected by :meth:`watch` since the last log call are merged into the same
        event, so they share this step. User-provided keys win over collected ones.

        :param data: A mapping of metric names to values. Nested dicts are flattened.

        :param step: Optional step index. If None, the step is auto-incremented.
        """
        self._log_impl(data, step, flush_watch=True)

    @safe.decorator(message="SwanLab failed to log data due to unexpected error")
    def _log_impl(self, data: Mapping[str, Any], step: Optional[int] = None, *, flush_watch: bool = False):
        """log 的无锁内部实现，供 async_log 回调调用以避免与 finish() 的 _api_lock 死锁。

        :param flush_watch: 是否把 watch 缓冲中的直方图并入本次事件。只有 ``Run.log()``
            传 ``True``；``async_log`` 不读取该缓冲，避免提前上报主训练循环尚未完成采集的数据。
        """
        # 1. 验证输入
        if not (this_data := fmt.safe_validate_log_data(data)):
            console.error(f"Log data must be a dict, but got {type(data).__name__}. SwanLab will ignore this log.")
            return
        if step is not None:
            if not isinstance(step, int):
                console.error(
                    f"Step must be an integer or None, but got {type(step).__name__}. SwanLab will ignore this log."
                )
                return
            if step < 0:
                console.error(f"Step must be non-negative, but got {step}. SwanLab will ignore this log.")
                return

        # 2. 获取当前log快照，如步骤、时间戳等
        next_step = self._ctx.next_step(step)
        ts = Timestamp()
        ts.GetCurrentTime()

        # 3. 展平字典并在内部进行合规性验证和截断
        flatten_data = fmt.flatten_dict(this_data)
        if flush_watch:
            # 4. 并入 watch 采集的直方图，共享同一个 step；
            # watch 的 key 已在注册阶段按同一规则清洗校验，这里直接合并，用户显式指定的同名指标优先
            pending = self._components.watcher.pop_pending()
            if pending:
                flatten_data = {**pending, **flatten_data}

        # 5. 推送日志事件
        self._components.emitter.emit(MetricLogEvent(data=flatten_data, step=next_step, timestamp=ts))

    @with_api("run.async_log()")
    def async_log(
        self,
        func: Callable,
        *args,
        step: Optional[int] = None,
        mode: AsyncLogType = "threading",
        **kwargs,
    ) -> Future:
        """Asynchronously execute a function and automatically log its return value.

        ``func`` is submitted to a background thread, process, or the asyncio event loop (depending on *mode*).
        When it completes, its return value — a ``dict`` — is passed to :meth:`log` automatically.
        The call returns a :class:`~concurrent.futures.Future` immediately.

        ``finish()`` waits for all outstanding ``async_log`` tasks before flushing, so no data is lost.

        :param func: A callable returning a ``dict`` suitable for :meth:`log`.
        :param args: Positional arguments forwarded to *func*.
        :param step: Optional step index. If ``None``, auto-incremented when the task **completes** (not when
            submitted). Pass an explicit value if step ordering matters.
        :param mode: Execution mode:

            - ``"asyncio"`` — schedule on the running asyncio event loop. *func* must be a coroutine
              (``async def``). No pickle constraints. Raises :exc:`RuntimeError` if no loop is running.

            - ``"threading"`` (default) — background thread. No pickle constraints; *func* can access
              ``swanlab.config`` and return media objects (:class:`Image`, :class:`Audio`, etc.).
              Subject to the GIL.

            - ``"spawn"`` — new child process (``mp_context=spawn``). Bypasses the GIL, ideal for CPU-bound
              work. *func*, its arguments, and its return value **must be pickle-serializable** (no
              :class:`Image`, ``torch.Tensor``, etc.). The child process cannot access the active Run.

            - ``"fork"`` — **reserved**. Will be enabled after ``swanlab-core`` ships; forked children
              will call ``swanlab.log()`` directly, removing the pickle constraint.

        :param kwargs: Keyword arguments forwarded to *func*.
        :return: A :class:`~concurrent.futures.Future`. In ``"asyncio"`` mode the future is asyncio-compatible
            (wrapped via :func:`asyncio.wrap_future`).
        :raises RuntimeError: No active Run, or no asyncio event loop (``"asyncio"`` mode only).

        Examples:

            Asyncio mode — coroutine function for IO-bound work:

            >>> import swanlab
            >>> run = swanlab.init()
            >>> async def slow_compute():
            ...     import asyncio
            ...     await asyncio.sleep(2)
            ...     return {"score": 0.95}
            >>> future = run.async_log(slow_compute, step=1, mode="asyncio")

            Threading mode (default) — IO-bound or returning media objects:

            >>> def fetch_score():
            ...     import time, numpy as np
            ...     time.sleep(2)
            ...     return {"score": 0.95, "preview": swanlab.Image(np.random.randn(10, 10))}
            >>> future = run.async_log(fetch_score, step=1)

            Spawn mode — CPU-bound, pickle-safe return values:

            >>> def compute_loss():
            ...     return {"loss": 0.123, "acc": 0.95}
            >>> future = run.async_log(compute_loss, step=2, mode="spawn")

            Spawn mode with torch — convert before returning:

            >>> def compute():
            ...     import torch
            ...     t = torch.randn(10)
            ...     return {"value": t.item(), "arr": t.detach().cpu().numpy()}
            >>> future = run.async_log(compute, step=3, mode="spawn")
        """
        if mode == "fork":
            raise NotImplementedError(
                "fork mode is not yet supported, please looking forward to the `swanlab-core` release"
            )

        return self._components.asynctask.submit(
            func,
            args=args,
            kwargs=kwargs,
            step=step,
            mode=mode,
            on_success=lambda result, s: self._log_impl(result, step=s),
            on_error=lambda: console.trace("swanlab.async_log run error"),
        )

    @with_api("run.log_scalar()")
    def log_scalar(self, *, key: str, value: Union[float, int], step: Optional[int] = None):
        """
        Log a scalar value.

        :param key: The key for the scalar value.
        :param value: The scalar value.
        :param step: Optional step for the scalar value.
        """
        self.log({key: value}, step=step)

    @with_api("run.log_text()")
    def log_text(self, *, key: str, data: TextDatasType, caption: CaptionsType = None, step: Optional[int] = None):
        """
        A syntactic sugar for logging text data.

        :param key: The key for the text data.
        :param data: The text data itself or a Text object.
        :param caption: Optional caption for the text data.
        :param step: Optional step for the text data.
        """
        normalized_data = normalize_media_input(Text, data, caption=caption)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_image()")
    def log_image(
        self,
        *,
        key: str,
        data: ImageDatasType,
        mode: ImageModesType = None,
        caption: CaptionsType = None,
        file_type: ImageFilesType = None,
        size: ImageSizesType = None,
        step: Optional[int] = None,
    ):
        """
        A syntactic sugar for logging image data.

        :param key: The key for the image data.
        :param data: The image data itself or an Image object.
        :param mode: PIL mode applied when converting to PIL.Image (e.g. 'RGB', 'L').
        :param caption: Optional caption for the image data.
        :param file_type: Output file format. One of ['png', 'jpg', 'jpeg', 'bmp']. Defaults to 'png'.
        :param size: Resize policy.
        :param step: Optional step for the image data.
        """
        normalized_data = normalize_media_input(Image, data, mode=mode, caption=caption, size=size, file_type=file_type)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_audio()")
    def log_audio(
        self,
        *,
        key: str,
        data: AudioDatasType,
        sample_rate: AudioRatesType = 44100,
        caption: CaptionsType = None,
        step: Optional[int] = None,
    ):
        """
        A syntactic sugar for logging audio data.

        :param key: The key for the audio data.
        :param data: The audio data itself or an Audio object.
        :param sample_rate: Sample rate of the audio (used when data is raw numpy array).
        :param caption: Optional caption for the audio data.
        :param step: Optional step for the audio data.
        """
        normalized_data = normalize_media_input(Audio, data, caption=caption, sample_rate=sample_rate)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_video()")
    def log_video(
        self,
        *,
        key: str,
        data: VideoDatasType,
        caption: CaptionsType = None,
        step: Optional[int] = None,
        fps: Optional[int] = None,
        format: Optional[VideoFormat] = None,
    ):
        """
        A syntactic sugar for logging video data.

        Supports GIF, MP4, WebM and OGG files, bytes, TCHW/BTCHW arrays, objects
        exposing ``numpy()``, and Video objects. Encoded arrays are tiled into a
        canvas capped at 4096 pixels per side; videos larger than
        ``core.media_max_size`` (50 MiB by default) are dropped with a warning.

        :param key: The key for the video data.
        :param data: The video data itself or a Video object.
        :param caption: Optional caption for the video data.
        :param step: Optional step for the video data.
        :param fps: Frame rate used when encoding arrays. Defaults to 4, ignored
            for existing video content.
        :param format: One of 'gif', 'mp4', 'webm', 'ogg'. Required when encoding
            arrays or logging non-GIF bytes; ignored for files.
        """
        normalized_data = normalize_media_input(Video, data, caption=caption, fps=fps, format=format)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_echarts()")
    def log_echarts(
        self, *, key: str, data: EChartsDatasType, caption: CaptionsType = None, step: Optional[int] = None
    ):
        """
        A syntactic sugar for logging ECharts data.

        :param key: The key for the echarts data.
        :param data: The echarts chart object (pyecharts chart) or an ECharts object.
        :param caption: Optional caption for the echarts data.
        :param step: Optional step for the echarts data.
        """
        normalized_data = normalize_media_input(ECharts, data, caption=caption)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_object3d()")
    def log_object3d(
        self, *, key: str, data: Object3DDatasType, caption: CaptionsType = None, step: Optional[int] = None
    ):
        """
        A syntactic sugar for logging 3D object data.

        :param key: The key for the 3D object data.
        :param data: The 3D object data (numpy array, dict, file path, or Object3D object).
        :param caption: Optional caption for the 3D object data.
        :param step: Optional step for the 3D object data.
        """
        normalized_data = normalize_media_input(Object3D, data, caption=caption)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_molecule()")
    def log_molecule(
        self, *, key: str, data: MoleculeDatasType, caption: CaptionsType = None, step: Optional[int] = None
    ):
        """
        A syntactic sugar for logging molecule data.

        :param key: The key for the molecule data.
        :param data: The molecule data (SMILES string, file path, RDKit Mol object, or Molecule object).
        :param caption: Optional caption for the molecule data.
        :param step: Optional step for the molecule data.
        """
        normalized_data = normalize_media_input(Molecule, data, caption=caption)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_html()")
    def log_html(self, *, key: str, data: HtmlDatasType, caption: CaptionsType = None, step: Optional[int] = None):
        """
        A syntactic sugar for logging HTML data.

        :param key: The key for the HTML data.
        :param data: The HTML data (raw HTML string, file path, file object, or Html object).
        :param caption: Optional caption for the HTML data.
        :param step: Optional step for the HTML data.
        """
        normalized_data = normalize_media_input(Html, data, caption=caption)
        self.log({key: normalized_data}, step=step)

    @with_api("run.log_histogram()")
    def log_histogram(
        self,
        *,
        key: str,
        data: HistogramInput,
        bins: Optional[HistogramBins] = None,
        step: Optional[int] = None,
        **kwargs,
    ):
        """
        A syntactic sugar for logging histogram data.

        :param key: The key for the histogram data.
        :param data: The histogram data (sequence, numpy array, or Histogram object).
        :param bins: Number of buckets or explicit bucket edges.
        :param num_bins: wandb-compatible bucket count, accepted via ``**kwargs``; used when bins is None.
        :param step: Optional step for the histogram data.
        """
        num_bins = kwargs.pop("num_bins", None)
        self.log({key: Histogram(data, bins=bins, num_bins=num_bins)}, step=step)

    @with_api("run.watch()")
    def watch(
        self,
        models: WatchModelsType,
        log: Optional[WatchLogType] = "gradients",
        log_freq: int = 1000,
        bins: Optional[int] = None,
        prefix: Optional[str] = None,
        *,
        include: Optional[WatchPatternsType] = None,
        exclude: Optional[WatchPatternsType] = None,
        max_params: Optional[int] = None,
        max_samples: Optional[int] = DEFAULT_MAX_SAMPLES,
        **kwargs: Any,
    ) -> None:
        """Collect weight and gradient histograms of PyTorch models automatically.

        Registers hooks on *models*; nothing is emitted until the next forward / backward.
        Collected histograms are merged into the next ``log()`` event, so they share the
        same step as the user's metrics and never advance the global step themselves.

        Keys follow ``gradients/<prefix><param>`` and ``parameters/<prefix><param>``, so the
        web UI groups them into two sections. A single model has no prefix by default;
        several models get ``model_<n>`` (or the mapping key) to stay distinguishable.

        :param models: One model, a sequence of models, or a ``{name: model}`` mapping.
        :param log: ``"gradients"`` for gradients, ``"parameters"`` for weights, ``"all"`` for
            both, ``None`` to register no histogram hook.
        :param log_freq: Frequency in forward / backward calls, defaults to 1000.
        :param bins: Number of histogram buckets, ``1..512``. ``None`` defaults to ``64``.
        :param prefix: Optional custom prefix placed right after ``gradients/`` /
            ``parameters/``. Leading and trailing ``/`` and whitespace are stripped.
        :param include: Optional glob pattern or sequence of patterns matched against raw
            parameter names (from ``named_parameters()``) before registering hooks.
        :param exclude: Optional glob pattern or sequence of patterns excluded from watching.
            Takes precedence over ``include``.
        :param max_params: Optional maximum number of parameters registered by this ``watch()``
            call. When more parameters match, an evenly spaced subset is selected at registration
            time. ``None`` keeps all matched parameters.
        :param max_samples: Maximum number of elements sampled per tensor before binning,
            defaults to ``262_144``. Pass ``None`` to bin every element without subsampling.
        :param log_graph: wandb-compatible flag. Model topology graphs are not supported yet, so it
            is reported once via ``console.warning`` and ignored.
        :param num_bins: wandb-compatible alias for ``bins``. Used when ``bins`` is ``None``;
            when both are given and differ, ``bins`` wins with a warning.
        :param idx: Starting index for the automatic ``model_<n>`` prefix. Ignored when ``prefix``
            is given.
        :param criterion: Accepted for wandb compatibility and ignored, exactly like wandb itself.
        :param kwargs: Any other keyword is treated as an unsupported collection option: it is
            reported once and ignored, so extra wandb arguments never break training.
        :raises RuntimeError: If called without an active run.
        :raises ValueError: If the model is already watched, its generated model prefix or
            sanitized metric key is invalid or already in use, or ``log`` / ``log_freq`` /
            ``bins`` / ``include`` / ``exclude`` / ``max_params`` / ``max_samples`` is invalid.
        :raises TypeError: If ``models`` is not a ``torch.nn.Module`` or option types are invalid.
        :raises ImportError: If ``torch`` or ``numpy`` is not installed. NumPy is available through
            the ``swanlab[media]`` extra.

        Examples:

            >>> import swanlab, torch
            >>> model = torch.nn.Linear(10, 2)
            >>> run = swanlab.init(mode="offline")
            >>> run.watch(model, log="all", log_freq=100)
            >>> model(torch.randn(4, 10)).sum().backward()
            >>> run.log({"loss": 0.5})
        """
        self._components.watcher.watch(
            models,
            log=log,
            log_freq=log_freq,
            bins=bins,
            prefix=prefix,
            include=include,
            exclude=exclude,
            max_params=max_params,
            max_samples=max_samples,
            **kwargs,
        )

    @with_api("run.unwatch()")
    def unwatch(self, models: Optional[WatchModelsType] = None) -> None:
        """Remove weight / gradient histogram hooks registered by :meth:`watch`.

        :param models: Models to unwatch. ``None`` removes every hook registered by this run
            and clears its model registry. Models that were never watched are a safe no-op.
        :raises RuntimeError: If called without an active run.

        Examples:

            >>> run.unwatch(model)  # one model
            >>> run.unwatch()       # every watched model
        """
        self._components.watcher.unwatch(models)

    @with_api("run.define_metric()")
    def define_metric(
        self,
        key: str,
        *,
        x_axis: Optional[str] = None,
        section_name: Optional[str] = None,
        hidden: Optional[bool] = None,
        step_sync: Optional[bool] = None,
        overwrite: bool = False,
        **kwargs,
    ):
        """Define a metric's display configuration before logging.

        Customizes how an auto-generated chart for ``key`` appears in project Views:
        X-axis, section placement, and visibility. The same ``(class, key)``
        shares one chart across all runs in the project.

        :param key: Metric key. Supports exact match and a single trailing ``*``
            glob (e.g. ``"train/*"``). System keys are never matched.
        :param x_axis: Custom X-axis key. ``None`` (default) means the system
            step. The system axes ``"_step"`` and ``"_relative_time"`` are also
            accepted: they are resolved by the server, and the SDK performs no
            step injection or X dedup for them. Only affects scalar charts;
            media ignores this. The X series is assumed monotonically
            non-decreasing — for a given X value, only the first logged Y is
            kept (consecutive-duplicate X values are dropped). ``step_metric``
            is accepted as a ``**kwargs`` alias for backward compatibility.
        :param section_name: Section name for the auto chart. ``None`` means
            the default section derived from the key.
        :param hidden: If ``True``, place the chart in the HIDDEN section.
            Three states: ``None`` (default) means "not provided" — merge mode
            keeps the previous value; ``True`` hides; ``False`` explicitly
            unhides (also effective in merge mode).
        :param step_sync: Whether this Y key should copy the latest custom X
            value onto the current step when X and Y are logged separately.
            Defaults to ``True`` when ``x_axis`` (or ``step_metric``) is set,
            ``False`` otherwise — without a custom X axis it has no effect.
            ``False`` means this Y will not trigger X injection: the two series
            only align when they share a step (same ``log()`` or the same
            explicit ``step``). Duplicate-X dropping then uses only an X value
            present in this event. Sibling Y keys that keep ``step_sync=True``
            can still inject X for the shared series.
        :param overwrite: If ``False`` (default), merge with previous calls for
            the same ``key`` — unspecified fields reuse the previous value.
            If ``True``, unspecified fields reset to their default, overwriting
            previous values. Only affects rules not yet applied to a logged key.

        .. note::
            Project-wide first-definition-effective. A chart is shared across every run
            in the project under the same ``(class, key)``, and
            ``define_metric`` only shapes it on the **first** run that
            introduces the key to the project. Once the chart exists — created
            by this run's first log or by any earlier run — later
            ``define_metric`` calls (including ``overwrite=True``) have no
            effect, and no warning is raised. To change an existing chart,
            edit it in the UI.

        Examples:

            Custom X-axis with separate logging:

            >>> import swanlab
            >>> swanlab.init(mode="local")
            >>> run = swanlab.get_run()
            >>> run.define_metric("train/loss", x_axis="train/epoch")
            >>> swanlab.log({"train/epoch": 1})    # step=1
            >>> swanlab.log({"train/loss": 0.8})   # step=2, auto-syncs train/epoch=1

            Glob pattern for all validation metrics:

            >>> run.define_metric("val/*", section_name="Validation")

            Disable X injection (X/Y must share a step to align):

            >>> run.define_metric("train/acc", x_axis="train/epoch", step_sync=False)
            >>> swanlab.log({"train/epoch": 1}, step=1)
            >>> swanlab.log({"train/acc": 0.9}, step=2)  # no injected epoch at step=2

            ``step_metric`` alias:

            >>> run.define_metric("loss", step_metric="custom_step")
        """
        # 1. key 校验，完全复用 log 侧的 validate_key（非字符串强转 str、清洗首尾空白与'./'、超长截断）
        # 保证规则与 log 实际产生的规范 key 落在同一形式，避免发出永不匹配的规则
        #
        # 边界情况：>512 的 key 截断可能截掉末尾 glob '*'，glob 退化为 exact 匹配，此时属病态输入且 log 侧同样截断、两边落点一致，暂不特殊处理
        try:
            this_key = fmt.validate_key(key)
        except ValueError as e:
            console.error(f"Invalid key for define_metric: {key!r}, {e}")
            return

        # 2. glob 校验与分类：仅支持末尾单个 '*'（如 train/*），拒绝 *loss、train/*/loss、train/** 等
        star_count = this_key.count("*")
        if star_count > 0 and not (star_count == 1 and this_key.endswith("*")):
            console.error(
                f"Invalid glob pattern for define_metric: {key!r}, "
                f"only a single trailing '*' is supported (e.g. 'train/*')"
            )
            return
        is_glob = star_count == 1

        # 3. step_metric 兼容别名（仅从 kwargs 读取；其余未知 kwargs 静默忽略，与 init 兼容风格一致）
        step_metric = kwargs.pop("step_metric", None)
        if step_metric is not None:
            if x_axis is None:
                x_axis = step_metric
            elif x_axis != step_metric:
                console.warning(
                    f"Conflicting x_axis={x_axis!r} and step_metric={step_metric!r} "
                    f"for key {this_key!r}, using x_axis={x_axis!r}"
                )

        # 4. x_axis / section_name 校验
        if x_axis is not None:
            validated_x = fmt.safe_validate_x_axis(x_axis)
            if validated_x is None:
                console.error(
                    f"Invalid x_axis for define_metric: {x_axis}, must be a valid metric key, "
                    f"'_step', '_relative_time', and must not be a system metric key."
                )
                return
            x_axis = validated_x
        # section_name：非法 / 空串降级为默认 section（不阻断整条 define）
        if section_name is not None:
            validated_section = fmt.safe_validate_name(section_name)
            if validated_section is None or not validated_section.strip():
                console.warning(
                    f"Invalid section_name for define_metric: {section_name!r}, ignored; using default section."
                )
                section_name = None
            else:
                section_name = validated_section

        # 5. 发射事件（三态字段校验后即为 None|str / None|bool，直接透传；is_glob 已在第 2 步分类）
        self._components.emitter.emit(
            MetricDefineEvent(
                key=this_key,
                is_glob=is_glob,
                x_axis=x_axis,
                section_name=section_name,
                hidden=hidden,
                step_sync=step_sync,
                overwrite=overwrite,
            )
        )

    @with_api("run.save()")
    def save(
        self,
        glob_str: Union[str, bytes, Path],
        base_path: Optional[Union[str, Path]] = None,
        policy: Literal["now", "end", "live"] = "live",
    ) -> List[str]:
        """Save files matched by glob into the current run.

        :param glob_str: A glob pattern matching files to save (e.g. ``"checkpoints/*.pt"``).
        :param base_path: Base directory for resolving relative paths. Defaults to cwd.
        :param policy: Save policy:

            - ``"now"`` — upload matched files immediately.
            - ``"end"`` — defer upload until the run finishes.
            - ``"live"`` — watch for file changes and re-upload automatically.
              Unavailable with ``core.skip_store=True``: downgraded to ``"now"``
              with a warning, so later file changes are not uploaded.

        :return: List of matched file paths (relative to base_path).
        """
        if not (this_policy := fmt.safe_validate_save_policy(policy)):
            console.error(f"Invalid save policy: {policy}, allowed values are {get_args(SaveType)}")
            return []

        resolved_paths = fmt.resolve_save_paths(glob_str, base_path)
        if resolved_paths is None:
            return []
        resolved_glob, resolved_base = resolved_paths

        # Glob 匹配文件
        matched = glob.glob(str(resolved_glob), recursive=True)
        if not matched:
            console.warning(f"No files matched by glob pattern: {glob_str}")
            return []

        # 过滤出普通文件，计算相对路径
        core_settings = self._ctx.config.settings.core
        files: List[Tuple[Path, Path]] = []
        for abs_str in matched:
            abs_path = Path(abs_str)
            if not abs_path.is_file():
                continue
            try:
                rel_path = abs_path.relative_to(resolved_base)
            except ValueError:
                continue
            files.append((abs_path, rel_path))

        if not files:
            console.warning(f"No files matched by glob pattern: {glob_str}")
            return []

        # 校验批次大小
        if len(files) > core_settings.save_batch:
            raise ValueError(f"Too many files matched ({len(files)}), limit is {core_settings.save_batch}")

        # skip_store 下文件监听不可用，live 策略统一降级为 now（告警每 Run 只发一次）
        if core_settings.skip_store and this_policy == "live":
            this_policy = "now"
            if not self._skip_store_live_warned:
                self._skip_store_live_warned = True
                console.warning(
                    "File watching is unavailable with core.skip_store=True.",
                    "Using policy='now'; later file changes will NOT be uploaded automatically.",
                )

        # 按 policy 分发事件
        # Core 负责创建 symlink 处理和 end policy 下的延迟上传
        results: List[str] = []
        for source_path, rel_path in files:
            event = FileSaveEvent(
                source_path=str(source_path),
                name=str(rel_path),
                policy=this_policy,
            )
            self._components.emitter.emit(event)
            results.append(str(rel_path))
        return results

    @with_api("run.finish()", must_alive=False)
    def finish(
        self,
        state: FinishType = "success",
        error: Optional[str] = None,
        async_log_timeout: Optional[int] = None,
    ):
        """Finish the current run and wait for all logs to be flushed.

        :param state: Terminal state of the run. Defaults to ``"success"``.
        :param error: Optional error message, required when ``state`` is ``"crashed"``.
        :param async_log_timeout: Optional timeout for async_log tasks. None means no timeout.
        """
        # 1. 状态校验
        if not self.alive:
            console.warning("SwanLab Run has already finished or has not started.")
            return
        state = state.lower()  # type: ignore
        if not (this_state := fmt.safe_validate_state(cast(FinishType, state))):
            console.error(f"Invalid state: {state}, allowed values are {get_args(FinishType)}")
            return
        if state == "crashed" and error is None:
            console.warning("Crashed reason has been set to 'unknown' due to missing error message.")
            error = "unknown"
        self._stop_status_monitor()
        if self.mode == "online" and not self._path:
            self._sync_cloud_status()
        had_cloud_path = bool(self._path)
        greeting.goodbye(self._ctx, self)
        # 2. 先切换状态并关闭 watch（卸载 hook、停止缓冲写入），再上报剩余直方图，最后停止组件
        self._state = this_state
        with safe.block(level="debug", message="watch close failed during run finish"):
            self._components.watcher.close()
        with safe.block(level="debug", message="watch flush failed during run finish"):
            self._flush_watch()
        try:
            # 停止所有内部组件（async_log → terminal → config → consumer）
            self._components.stop(async_log_timeout=async_log_timeout)
            # 停止probe
            self._probe.deliver_probe_finish()
            ts = Timestamp()
            ts.GetCurrentTime()
            # 3. 停止 Core
            finish_request = DeliverRunFinishRequest(
                finish_record=FinishRecord(state=adapter.state[this_state], error=error, finished_at=ts)
            )
            finish_resp = retry_finish_call(self._core, lambda: self._core.deliver_run_finish(finish_request))
            if not finish_resp.success:
                console.error(finish_resp.message)
            # 需要 confirm 完成资源回收的实现，deliver 失败后仍继续。
            if finish_resp.success or self._core.confirm_after_deliver_failure:
                confirm_resp = run_with_progress(
                    stats_fn=self._core.get_operation_stats,
                    blocking_fn=lambda: retry_finish_call(self._core, self._core.confirm_run_finish),
                    on_stats=self._update_cloud_status_from_stats,
                )
                if not had_cloud_path and self._path and self.mode == "online":
                    console.info("♻️ Connected to SwanLab online service.")
                    greeting.print_cloud_link(self)
                if confirm_resp.success and self._upload_degraded and self.mode == "online":
                    self._upload_degraded = False
                    console.info("✅ Upload recovered, resuming normally.")
                if not confirm_resp.success:
                    console.error(confirm_resp.message)
                    self._report_local_recovery(confirm_resp.message)
        finally:
            # 无论 deliver/confirm 是否成功，都必须回收 Core 进程与 channel
            with safe.block(message="core close failed during finish"):
                self._core.close()
        # finish 回调
        self._callbacker.on_run_finished(this_state, error)
        console.debug(f"SwanLab Run has finished with state: {self._state}, cleanup...")
        # 4. 清理副作用
        console.debug("Cleanup system hook...")
        self._cleanup_hooks()
        # 清理全局运行实例
        console.debug("Cleanup global instance...")
        clear_run()
        # [随临时方案删除] online 模式下销毁全局 client 单例，确保下次 init() 重新认证获取新 sid，
        # 避免服务端在实验结束后使 sid 失效导致 401；待 client 生命周期归属 Core 后删除，跟踪 issue: #1742
        if self.mode == "online" and client.exists():
            console.debug("Reset online client...")
            client.reset()
        console.debug("Clean & tidy! ciallo ( ∠・ω< ) ~ ★")
        # 释放日志，本次运行结束
        console.reset()

    def _flush_watch(self) -> None:
        """在 ``finish()`` 时上报剩余的 watch 直方图，step 使用自动自增值。"""
        pending = self._components.watcher.pop_pending()
        if not pending:
            return
        console.debug(f"Flushing {len(pending)} pending watch histogram(s) before finish.")
        self._log_impl(pending, step=None)


_current_run: Optional[Run] = None


def has_run() -> bool:
    """Check if there is an active SwanLab run.

    :return: True if a run is currently active, False otherwise.

    Examples:

        Check before logging:

        >>> import swanlab
        >>> if swanlab.has_run():
        ...     swanlab.log({"metric": 1.0})
        ... else:
        ...     print("No active run")
    """
    return _current_run is not None and _current_run.alive


def get_run() -> Run:
    """Get the current active SwanLab run.

    :return: The active Run instance.

    :raises RuntimeError: If no run is currently active.

    Examples:

        Access run properties:

        >>> import swanlab
        >>> swanlab.init(mode="local")
        >>> run = swanlab.get_run()
        >>> print(run.id)
        >>> swanlab.finish()
    """
    if _current_run is None:
        raise RuntimeError("No active Run. Call swanlab.init() first.")
    return _current_run


def set_run(run: Run) -> None:
    global _current_run
    _current_run = run


def clear_run() -> None:
    global _current_run
    _current_run = None
