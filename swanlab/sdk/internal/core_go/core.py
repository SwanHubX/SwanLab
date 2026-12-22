"""
@author: Nexisato
@file: core.py
@time: 2026/10/27 15:40
@description: CoreProtocol 的 Go core 适配层，负责进程拉起、RPC 转发与生命周期回收。
"""

import threading
from enum import Enum
from pathlib import Path
from typing import Any, Callable, List, Optional, cast
from uuid import uuid4

from swanlab.proto.swanlab.grpc.core.v1.core_pb2 import (
    ConfirmRunFinishResponse,
    DeliverRunFinishRequest,
    DeliverRunFinishResponse,
    DeliverRunStartRequest,
    DeliverRunStartResponse,
    GetOperationStatsResponse,
)
from swanlab.proto.swanlab.metric.column.v1.column_pb2 import ColumnRecord
from swanlab.proto.swanlab.metric.data.v1.data_pb2 import HistogramRecord, MediaRecord, ScalarRecord
from swanlab.proto.swanlab.save.v1.save_pb2 import SaveRecord
from swanlab.proto.swanlab.terminal.v1.log_pb2 import LogRecord
from swanlab.sdk.internal.core_go.base import CoreGoBase
from swanlab.sdk.internal.core_go.config import (
    CHANNEL_READY_TIMEOUT,
    DETACH_IDLE_TIMEOUT,
    CoreGoError,
    ReasonCode,
    Stage,
    classify_start_error,
)
from swanlab.sdk.internal.core_go.launcher import CoreLauncher
from swanlab.sdk.internal.core_go.rpc import Channel, CoreServiceRpc
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.protocol import CoreProtocol, NullCoreProtocol
from swanlab.sdk.typings.run import ModeType

__all__ = ["CoreGo"]


class CoreState(str, Enum):
    NEW = "new"
    STARTING = "starting"
    RUNNING = "running"
    FINISHED = "finished"
    CLOSING = "closing"
    ABORTING = "aborting"
    CLOSED = "closed"


_FORK_MESSAGE = "CoreGo is detached in a forked process; run RPCs are unsupported"


class DetachedCoreGo(NullCoreProtocol):
    """fork child 的本地占位：不持有父进程资源，也不 reconnect / attach / 回收父 Core。"""

    def __init__(self, mode: ModeType, binary: Optional[Path]) -> None:
        super().__init__(mode, message=_FORK_MESSAGE)
        self._binary = binary
        self._last_error = CoreGoError(Stage.FORK, ReasonCode.FORK_UNSUPPORTED, _FORK_MESSAGE)

    @property
    def last_error(self) -> CoreGoError:
        return self._last_error

    @staticmethod
    def _start_when_disabled(start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        return DeliverRunStartResponse(success=False, message=_FORK_MESSAGE)


class CoreGo(CoreGoBase[CoreState], CoreProtocol):
    """CoreProtocol 的 Go core 实现，一次实例只绑定一个 run session。

    状态机：NEW → STARTING → RUNNING → FINISHED → CLOSED；失败走 ABORTING。
    """

    _state_new = CoreState.NEW
    _state_closed = CoreState.CLOSED
    _state_closing = CoreState.CLOSING
    _state_aborting = CoreState.ABORTING
    _close_abort_states = (CoreState.STARTING,)
    _teardown_log_prefix = "core"

    # upsert 失败交给 consumer 分类重试或终结，不在本层吞掉。
    raises_on_upsert_error = True
    # deliver 失败时会话保留在 core 内等待重投，跳过 confirm。
    confirm_after_deliver_failure = False
    reports_runtime_stats = True
    supports_idempotency_keys = True

    def __init__(
        self,
        mode: ModeType,
        *,
        binary: Optional[Path] = None,
        detach: bool = False,
        idle_timeout: float = DETACH_IDLE_TIMEOUT,
        log_dir: Optional[Path] = None,
    ) -> None:
        CoreProtocol.__init__(self, mode)
        if idle_timeout < 0:
            raise ValueError("idle_timeout must be non-negative")
        self._init_lifecycle(binary=binary, detach=detach, initial_state=CoreState.NEW)
        self._idle_timeout = idle_timeout
        self._log_dir = Path(log_dir) if log_dir is not None else None
        self._rpc: Optional[CoreServiceRpc] = None
        self._session_id: Optional[str] = None
        self._resume_token: Optional[str] = None
        self._session_epoch = 0
        self._session_lost = False
        self._recover_lock = threading.Lock()

    def _teardown_rpc_locked(self) -> Optional[CoreServiceRpc]:
        return self._rpc

    def _clear_transport_locked(self) -> None:
        self._rpc = None
        self._session_id = None
        self._resume_token = None
        self._session_epoch = 0

    # ---------------------------------- 实验开始 ----------------------------------

    def _start_when_enabled(self, start_request: DeliverRunStartRequest) -> DeliverRunStartResponse:
        with self._lock:
            if self._state is CoreState.CLOSED:
                return self._fail_start(Stage.LIFECYCLE, ReasonCode.CLOSED, "core is closed")
            if self._state is not CoreState.NEW:
                return self._fail_start(Stage.LIFECYCLE, ReasonCode.ALREADY_STARTED, "run has already been started")
            binary = self._binary
            if binary is None:
                resp = self._fail_start(Stage.SPAWN, ReasonCode.BINARY_NOT_FOUND, "core binary is not configured")
                self._state = CoreState.CLOSED
                return resp
            self._state = CoreState.STARTING

        try:
            rpc = self._connect_and_spinup(binary)
            start_request.supports_session_resume = True
            response = rpc.deliver_run_start(start_request)

            with self._lock:
                if self._state is not CoreState.STARTING:
                    raise CoreGoError(Stage.LIFECYCLE, ReasonCode.CLOSED, "core was closed during startup")
                self._session_id = response.session_id
                self._resume_token = response.resume_token or None
                self._session_epoch = int(response.epoch)
                self._state = CoreState.RUNNING
            return response
        except BaseException as exc:
            error = self._record_error(exc, Stage.LIFECYCLE, abort=True)
            # 清理后原样抛出，避免协议层吞掉 KeyboardInterrupt/SystemExit。
            if not isinstance(exc, Exception):
                raise
            return DeliverRunStartResponse(
                success=False,
                message=str(error),
                error_kind=classify_start_error(error),
            )

    def _connect_and_spinup(self, binary: Path) -> CoreServiceRpc:
        """建立通道并完成 Spinup；复用即将空闲退出的 detached Core 时重试拉起。"""
        max_attempts = 3 if self._detach else 1
        for attempt in range(max_attempts):
            launcher = CoreLauncher(
                binary,
                detach=self._detach,
                idle_timeout=self._idle_timeout,
                log_dir=self._log_dir,
            )
            with self._lock:
                if self._state is not CoreState.STARTING:
                    raise CoreGoError(Stage.LIFECYCLE, ReasonCode.CLOSED, "core was closed during startup")
                self._launcher = launcher
            launcher.start()

            rpc = CoreServiceRpc(launcher.channel)
            with self._lock:
                if self._state is not CoreState.STARTING:
                    raise CoreGoError(Stage.LIFECYCLE, ReasonCode.CLOSED, "core was closed during startup")
                self._rpc = rpc

            try:
                rpc.spinup()
                return rpc
            except CoreGoError as exc:
                retryable_shutdown = (
                    self._detach
                    and not launcher.owns_process
                    and exc.stage is Stage.SPINUP
                    and exc.reason in (ReasonCode.FAILED_PRECONDITION, ReasonCode.RPC_UNAVAILABLE)
                )
                if not retryable_shutdown or attempt == max_attempts - 1:
                    raise
                with self._lock:
                    if self._state is CoreState.STARTING:
                        self._rpc = None
                        self._launcher = None
                launcher.close()
        raise AssertionError("unreachable")

    def _fail_start(self, stage: Stage, reason: ReasonCode, message: str) -> DeliverRunStartResponse:
        """调用方必须持有 self._lock。"""
        error = self._record_start_error(stage, reason, message)
        return DeliverRunStartResponse(
            success=False,
            message=str(error),
            error_kind=classify_start_error(error),
        )

    # ---------------------------------- 数据上报 ----------------------------------

    def upsert_batch(self, kind: str, records: List[Any], *, idempotency_key: str) -> None:
        """BackgroundConsumer 专用的带 Idempotency-Key 批上报入口。

        公共 upsert_* API 仍由 CoreProtocol 按 mode 分派；启用模式下 consumer 才会调用本方法。
        """
        handlers = {
            "columns": self._upsert_columns_when_enabled,
            "scalars": self._upsert_scalars_when_enabled,
            "media": self._upsert_media_when_enabled,
            "histograms": self._upsert_histograms_when_enabled,
            "logs": self._upsert_logs_when_enabled,
            "saves": self._upsert_saves_when_enabled,
        }
        handler = handlers.get(kind)
        if handler is None:
            raise ValueError(f"unsupported upsert batch kind: {kind!r}")
        handler(records, batch_id=idempotency_key)

    def _upsert_columns_when_enabled(self, columns: List[ColumnRecord], *, batch_id: Optional[str] = None) -> None:
        self._forward_upsert(
            "columns",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_columns(columns, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_columns(columns, session_id)
            ),
        )

    def _upsert_scalars_when_enabled(self, scalars: List[ScalarRecord], *, batch_id: Optional[str] = None) -> None:
        self._forward_upsert(
            "scalars",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_scalars(scalars, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_scalars(scalars, session_id)
            ),
        )

    def _upsert_media_when_enabled(self, media: List[MediaRecord], *, batch_id: Optional[str] = None) -> None:
        self._forward_upsert(
            "media",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_media(media, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_media(media, session_id)
            ),
        )

    # 直方图与标量走同一 upsert 路由，失败同样由 consumer 分类重试或终结。
    def _upsert_histograms_when_enabled(
        self, histograms: List[HistogramRecord], *, batch_id: Optional[str] = None
    ) -> None:
        self._forward_upsert(
            "histograms",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_histograms(histograms, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_histograms(histograms, session_id)
            ),
        )

    def _upsert_logs_when_enabled(self, logs: List[LogRecord], *, batch_id: Optional[str] = None) -> None:
        self._forward_upsert(
            "logs",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_logs(logs, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_logs(logs, session_id)
            ),
        )

    def _upsert_saves_when_enabled(self, saves: List[SaveRecord], *, batch_id: Optional[str] = None) -> None:
        self._forward_upsert(
            "saves",
            batch_id,
            lambda rpc, session_id, epoch, key: (
                rpc.upsert_saves(saves, session_id, epoch=epoch, batch_id=key)
                if epoch > 0
                else rpc.upsert_saves(saves, session_id)
            ),
        )

    def _forward_upsert(
        self,
        name: str,
        batch_id: Optional[str],
        call: Callable[[CoreServiceRpc, str, int, str], None],
    ) -> None:
        """转发一次 upsert；只恢复连接/session，业务重试由 consumer 使用同一 Idempotency-Key 驱动。"""
        idempotency_key = batch_id or uuid4().hex
        rpc: Optional[CoreServiceRpc] = None
        session_id: Optional[str] = None
        epoch = 0
        recoverable = False
        with self._lock:
            if self._session_lost:
                return
            if self._state is CoreState.CLOSED:
                error: Optional[CoreGoError] = CoreGoError(
                    Stage.LIFECYCLE, ReasonCode.CLOSED, f"core is closed; refusing to upsert {name}"
                )
            elif self._state is not CoreState.RUNNING or self._session_id is None:
                error = CoreGoError(
                    Stage.LIFECYCLE, ReasonCode.NOT_STARTED, f"run is not running; refusing to upsert {name}"
                )
            else:
                error = None
                rpc = self._rpc
                session_id = self._session_id
                epoch = self._session_epoch
                recoverable = bool(self._resume_token)
            if error is not None:
                self._last_error = error

        if error is not None:
            raise error

        assert rpc is not None
        assert session_id is not None

        # 本地已知控制连接已损坏时先恢复，再用新 epoch 发数据，避免必然被 detached 拒绝。
        if recoverable and getattr(getattr(rpc, "_channel", None), "_control_conn", None) is None:
            try:
                recovered = self._recover_session(epoch)
            except CoreGoError as recover_error:
                if not recover_error.retryable:
                    self._mark_session_lost(recover_error)
                    return
                raise
            if recovered:
                rpc, session_id, epoch = self._session_snapshot()

        try:
            call(rpc, session_id, epoch, idempotency_key)
        except Exception as exc:
            failure = self._as_core_error(exc, Stage.RPC)
            if failure.retryable and self._owner_process_exited():
                failure = CoreGoError(
                    failure.stage,
                    failure.reason,
                    f"{failure.message}; owned core process exited",
                    status_name=failure.status_name,
                    status_code=failure.status_code,
                    detail=failure.detail,
                    cause=failure,
                    retryable=False,
                )
            elif recoverable and failure.reason in (ReasonCode.RPC_UNAVAILABLE, ReasonCode.SESSION_NOT_FOUND):
                # 只恢复连接/session，不在这里隐式重发业务请求；成功后用新 epoch 重试当前批一次。
                try:
                    recovered = self._recover_session(epoch)
                except CoreGoError as recover_error:
                    if not recover_error.retryable:
                        self._mark_session_lost(recover_error)
                        return
                    with self._lock:
                        if not self._session_lost:
                            self._last_error = recover_error
                    raise recover_error from exc
                if recovered:
                    rpc, session_id, epoch = self._session_snapshot()
                    try:
                        call(rpc, session_id, epoch, idempotency_key)
                    except Exception as retry_exc:
                        retry_failure = self._as_core_error(retry_exc, Stage.RPC)
                        if retry_failure.reason is ReasonCode.SESSION_NOT_FOUND:
                            self._mark_session_lost(retry_failure)
                            return
                        with self._lock:
                            if not self._session_lost:
                                self._last_error = retry_failure
                        raise retry_failure from retry_exc
                    with self._lock:
                        if not self._session_lost:
                            self._last_error = None
                    return
                if failure.reason is ReasonCode.SESSION_NOT_FOUND:
                    self._mark_session_lost(failure)
                    return
            if failure.reason is ReasonCode.SESSION_NOT_FOUND:
                self._mark_session_lost(failure)
                return
            with self._lock:
                if not self._session_lost:
                    self._last_error = failure
            raise failure from exc

        with self._lock:
            if not self._session_lost:
                self._last_error = None

    def _mark_session_lost(self, error: CoreGoError) -> None:
        """Core 会话已释放或过期：记录错误并在本层终止后续 upsert，不再向 Run/consumer 抛错。"""
        with self._lock:
            first = not self._session_lost
            self._session_lost = True
            self._last_error = error
        if first:
            with console.skip_capture():
                console.warning(f"Core session lost; ignoring further records: {error}")

    def _session_snapshot(self) -> tuple[CoreServiceRpc, str, int]:
        with self._lock:
            if self._state is not CoreState.RUNNING or self._rpc is None or self._session_id is None:
                raise CoreGoError(Stage.LIFECYCLE, ReasonCode.CLOSED, "run session is not available")
            return self._rpc, self._session_id, self._session_epoch

    def _recover_session(self, failed_epoch: int, *, allow_released: bool = False) -> bool:
        """重建控制连接并在同一 core 上重新附着 session。

        成功返回 True；旧请求已由其他线程完成恢复时也返回 True。
        allow_released=True 时允许 FINISHED 状态恢复，并把 NOT_FOUND 视为 session 已释放返回 False，
        由调用方回退到幂等 Confirm；其他不可恢复错误仍抛 terminal CoreGoError。
        """
        with self._recover_lock:
            with self._lock:
                allowed_states = (CoreState.RUNNING, CoreState.FINISHED) if allow_released else (CoreState.RUNNING,)
                if self._state not in allowed_states or self._session_id is None or self._rpc is None:
                    return False
                if self._session_epoch != failed_epoch and self._session_epoch > 0:
                    return True
                session_id = self._session_id
                resume_token = self._resume_token
                old_rpc = self._rpc
                old_channel = cast(Channel, old_rpc._channel)

            if not resume_token:
                return False

            new_channel: Optional[Channel] = None
            try:
                new_channel = Channel.open(old_channel._endpoint, timeout=CHANNEL_READY_TIMEOUT)
                new_rpc = CoreServiceRpc(new_channel)
                response = new_rpc.resume_run_session(session_id, resume_token)
            except Exception as exc:
                if new_channel is not None:
                    new_channel.close()
                error = self._as_core_error(exc, Stage.RPC)
                if allow_released and error.reason is ReasonCode.SESSION_NOT_FOUND:
                    return False
                with self._lock:
                    self._last_error = error
                raise error from exc

            with self._lock:
                allowed_states = (CoreState.RUNNING, CoreState.FINISHED) if allow_released else (CoreState.RUNNING,)
                if self._state not in allowed_states or self._session_id != session_id or self._rpc is not old_rpc:
                    new_channel.close()
                    return True
                self._rpc = new_rpc
                self._session_epoch = int(response.epoch) or failed_epoch + 1
                self._last_error = None

            old_channel.close()
            return True

    def _reopen_control_channel(self) -> CoreServiceRpc:
        """仅重建控制传输并替换 RPC 句柄，不调用 ResumeRunSession。

        用于 FINISHED 后的 Confirm 重试：session 可能已成功释放，重复 confirm 由 Go 的
        released 缓存保证幂等；此时不能要求服务端仍保留一个可恢复的活跃 session。
        """
        with self._recover_lock:
            with self._lock:
                if self._state in (CoreState.CLOSED, CoreState.CLOSING, CoreState.ABORTING) or self._rpc is None:
                    raise CoreGoError(
                        Stage.LIFECYCLE, ReasonCode.CLOSED, "core is closed; cannot reopen control channel"
                    )
                old_rpc = self._rpc
                old_channel = cast(Channel, old_rpc._channel)

            new_channel: Optional[Channel] = None
            try:
                new_channel = Channel.open(old_channel._endpoint, timeout=CHANNEL_READY_TIMEOUT)
                new_rpc = CoreServiceRpc(new_channel)
            except Exception as exc:
                if new_channel is not None:
                    new_channel.close()
                error = self._as_core_error(exc, Stage.RPC)
                with self._lock:
                    self._last_error = error
                raise error from exc

            with self._lock:
                if self._rpc is not old_rpc or self._state in (CoreState.CLOSED, CoreState.CLOSING, CoreState.ABORTING):
                    new_channel.close()
                    raise CoreGoError(
                        Stage.LIFECYCLE, ReasonCode.CLOSED, "core changed while reopening control channel"
                    )
                self._rpc = new_rpc

            old_channel.close()
            return new_rpc

    def _owner_process_exited(self) -> bool:
        with self._lock:
            launcher = self._launcher
        return launcher is not None and launcher.process_exited

    # ---------------------------------- 通知运行结束 ----------------------------------

    def _finish_when_enabled(self, finish_request: DeliverRunFinishRequest) -> DeliverRunFinishResponse:
        with self._lock:
            if self._state is not CoreState.RUNNING or self._session_id is None:
                error = CoreGoError(Stage.LIFECYCLE, ReasonCode.NOT_STARTED, "run is not running; refusing to finish")
                self._last_error = error
                return DeliverRunFinishResponse(success=False, message=str(error))
            rpc = self._rpc
            session_id = self._session_id
            epoch = self._session_epoch
            recoverable = bool(self._resume_token)

        assert rpc is not None
        try:
            if recoverable and getattr(getattr(rpc, "_channel", None), "_control_conn", None) is None:
                self._recover_session(epoch)
                rpc, session_id, epoch = self._session_snapshot()
            response = (
                rpc.deliver_run_finish(finish_request, session_id, epoch=epoch)
                if epoch > 0
                else rpc.deliver_run_finish(finish_request, session_id)
            )
        except Exception as exc:
            error = self._as_core_error(exc, Stage.RPC)
            with self._lock:
                self._last_error = error
            return DeliverRunFinishResponse(success=False, message=str(error))

        with self._lock:
            if self._state is CoreState.RUNNING and self._session_id == session_id:
                self._state = CoreState.FINISHED
            self._last_error = None
        return response

    # ---------------------------------- 进度查询 ----------------------------------

    def _get_operation_when_online(self) -> GetOperationStatsResponse:
        with self._lock:
            session_id = self._session_id
            rpc = self._rpc
            state = self._state
        if session_id is None or rpc is None:
            reason = ReasonCode.CLOSED if state is CoreState.CLOSED else ReasonCode.NOT_STARTED
            error = CoreGoError(Stage.LIFECYCLE, reason, "run session is not bound")
            with self._lock:
                self._last_error = error
            return GetOperationStatsResponse(success=False, message=str(error))

        try:
            return rpc.get_operation_stats(session_id)
        except Exception as exc:
            error = self._as_core_error(exc, Stage.RPC)
            with self._lock:
                self._last_error = error
            return GetOperationStatsResponse(success=False, message=str(error))

    # ---------------------------------- 确认完成 ----------------------------------

    def _confirm_finish_when_enabled(self) -> ConfirmRunFinishResponse:
        with self._lock:
            self._last_error = None
            if self._state is not CoreState.FINISHED or self._session_id is None:
                reason = ReasonCode.CLOSED if self._state is CoreState.CLOSED else ReasonCode.NOT_STARTED
                error = CoreGoError(Stage.LIFECYCLE, reason, "run is not finished; refusing to confirm")
                self._last_error = error
                return ConfirmRunFinishResponse(success=False, message=str(error))
            rpc = self._rpc
            session_id = self._session_id
            epoch = self._session_epoch

        assert rpc is not None
        try:
            channel = getattr(rpc, "_channel", None)
            if channel is not None and getattr(channel, "_control_conn", None) is None:
                resumed = self._recover_session(epoch, allow_released=True) if self._resume_token else False
                if resumed:
                    with self._lock:
                        rpc = self._rpc
                        session_id = self._session_id
                        epoch = self._session_epoch
                    assert rpc is not None and session_id is not None
                else:
                    # Resume 返回 NOT_FOUND 说明 session 已经释放；此时只需重开传输，
                    # Confirm 将命中 Go 的 released 缓存并幂等返回。
                    rpc = self._reopen_control_channel()
            response = (
                rpc.confirm_run_finish(session_id, epoch=epoch) if epoch > 0 else rpc.confirm_run_finish(session_id)
            )
        except Exception as exc:
            error = self._as_core_error(exc, Stage.RPC)
            with self._lock:
                self._last_error = error
            return ConfirmRunFinishResponse(success=False, message=str(error))

        with self._lock:
            if self._session_id == session_id:
                self._session_id = None
            self._last_error = None
        return response

    # ---------------------------------- 进程 fork ----------------------------------

    def fork(self) -> "CoreProtocol":
        # 不取锁：fork 时锁可能由子进程不存在的线程持有。
        return DetachedCoreGo(cast(ModeType, self._mode), self._binary)
