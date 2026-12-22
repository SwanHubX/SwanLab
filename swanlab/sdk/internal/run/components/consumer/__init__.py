"""
@author: cunyue
@file: consumer.py
@time: 2026/3/13
@description: 后台消费者组件，用于消费运行事件
"""

import math
import queue
import threading
import time
from abc import ABC
from collections import deque
from typing import Any, Callable, Dict, List, Optional, Tuple, Union
from uuid import uuid4

from swanlab.proto.swanlab.metric.column.v1.column_pb2 import ColumnRecord
from swanlab.proto.swanlab.metric.data.v1.data_pb2 import HistogramRecord, MediaRecord, ScalarRecord, ScalarValue
from swanlab.proto.swanlab.save.v1.save_pb2 import SaveRecord
from swanlab.proto.swanlab.terminal.v1.log_pb2 import LogRecord
from swanlab.sdk.internal.bus.emitter import RunQueue
from swanlab.sdk.internal.bus.events import (
    ConfigEvent,
    FileSaveEvent,
    LogEvent,
    MetricDefineEvent,
    MetricLogEvent,
)
from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.pkg import console, helper, safe, throttle
from swanlab.sdk.internal.run.transforms import Scalar

from .builder import RecordBuilder, is_scalar_value
from .resolver import DefinitionResolver

LogBatch = List[LogRecord]
ColumnBatch = List[ColumnRecord]
ScalarBatch = List[ScalarRecord]
MediaBatch = List[MediaRecord]
HistogramBatch = List[HistogramRecord]
SaveBatch = List[SaveRecord]
BatchTuple = Tuple[LogBatch, ColumnBatch, ScalarBatch, MediaBatch, HistogramBatch, SaveBatch]

# 消费者触发刷盘的默认批次阈值
DEFAULT_RECORD_BATCH: int = 100
# 标量与列定义单次 gRPC 提交的最大切片数，在不触及 4 MiB 上限的前提下降低高频日志往返次数
DEFAULT_RPC_BATCH: int = 2_000
# 退出阶段默认阻塞等待直到积压记录全部被 Core 接收（None 表示不设上限，对齐 core_python finish(timeout=None)）
DEFAULT_STOP_FLUSH_TIMEOUT: Optional[float] = None
# 重试期间允许在内存中滞留的最大记录数与 protobuf 字节数
DEFAULT_MAX_BUFFERED_RECORDS: int = 500_000
DEFAULT_MAX_BUFFERED_BYTES: int = 512 << 20
# 可重试失败的退避：base 起翻倍，封顶 max；失败期间不阻塞事件循环。
DEFAULT_RETRY_BASE_DELAY: float = 0.1
DEFAULT_RETRY_MAX_DELAY: float = 2.0
# 同类告警的最小间隔（秒）
_DROP_WARNING_INTERVAL: float = 10.0
# stop() 投递停止哨兵时的短轮询间隔，避免消费线程退出且队列满时卡死 finish()
_STOP_PUT_POLL_INTERVAL: float = 0.5
# 幂运算上限，避免连续失败时把指数算爆。
_MAX_BACKOFF_EXPONENT: int = 16


def _is_retryable(exc: BaseException) -> bool:
    """只有实现显式标记 retryable=True 的异常才重试；未知异常按确定性失败丢弃。"""
    return getattr(exc, "retryable", False) is True


def _is_too_large(exc: BaseException) -> bool:
    """单次请求超过传输上限：拆小或丢弃，重试无意义。"""
    return getattr(exc, "too_large", False) is True


def _record_label(record: Any) -> str:
    """取记录里能定位问题的标识：指标 key、列 key、文件名或日志行首。"""
    for attr in ("key", "column_key", "name"):
        value = getattr(record, attr, "")
        if value:
            return str(value)
    line = str(getattr(record, "line", "") or "")
    return line[:40] if line else "?"


class ConsumerProtocol(ABC):
    """消费者协议"""

    def __init__(
        self,
        ctx: RunContext,
        event_queue: RunQueue,
        flush_timeout: float = 0.5,
        batch_size: int = DEFAULT_RECORD_BATCH,
        rpc_batch_size: Optional[int] = None,
        stop_timeout: Optional[float] = 0.0,
        retry_base_delay: float = DEFAULT_RETRY_BASE_DELAY,
        retry_max_delay: float = DEFAULT_RETRY_MAX_DELAY,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
        max_buffered_records: int = DEFAULT_MAX_BUFFERED_RECORDS,
        max_buffered_bytes: int = DEFAULT_MAX_BUFFERED_BYTES,
    ):
        _ = (
            ctx,
            event_queue,
            flush_timeout,
            batch_size,
            rpc_batch_size,
            stop_timeout,
            retry_base_delay,
            retry_max_delay,
            clock,
            sleep,
            max_buffered_records,
            max_buffered_bytes,
        )

    def start(self) -> None: ...

    def stop(self) -> None: ...

    def join(self) -> None: ...

    def flush(self) -> None: ...


class _StopEvent:
    pass


_STOP = _StopEvent()


class _FlushRequest:
    """消费者 flush 屏障：完成前阻塞调用线程，携带终态错误。"""

    def __init__(self):
        self.done = threading.Event()
        self.error: Optional[BaseException] = None


class BackgroundConsumer(ConsumerProtocol):
    def __init__(
        self,
        ctx: RunContext,
        event_queue: RunQueue,
        flush_timeout: float = 0.5,
        batch_size: int = DEFAULT_RECORD_BATCH,
        rpc_batch_size: Optional[int] = None,
        stop_timeout: Optional[float] = 0.0,
        retry_base_delay: float = DEFAULT_RETRY_BASE_DELAY,
        retry_max_delay: float = DEFAULT_RETRY_MAX_DELAY,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
        max_buffered_records: int = DEFAULT_MAX_BUFFERED_RECORDS,
        max_buffered_bytes: int = DEFAULT_MAX_BUFFERED_BYTES,
    ):
        super().__init__(
            ctx,
            event_queue,
            flush_timeout,
            batch_size,
            rpc_batch_size,
            stop_timeout,
            retry_base_delay,
            retry_max_delay,
            clock,
            sleep,
            max_buffered_records,
            max_buffered_bytes,
        )
        self._ctx = ctx
        self._queue = event_queue
        # builder / resolver 均由 consumer 独占创建与维护，所有状态访问都发生在本线程内
        self._builder = RecordBuilder(ctx)
        self._resolver = DefinitionResolver()
        self._core = ctx.core
        self._flush_timeout = flush_timeout
        self._batch_size = batch_size
        self._rpc_batch_size = max(batch_size, rpc_batch_size) if rpc_batch_size is not None else batch_size
        self._stop_timeout: Optional[float] = None if stop_timeout is None else max(0.0, stop_timeout)
        # 重试调度：_retry_at 为空表示可以立即 flush
        self._retry_base_delay = retry_base_delay
        self._retry_max_delay = retry_max_delay
        self._clock = clock
        self._sleep = sleep
        self._retry_at: Optional[float] = None
        self._retry_attempt = 0
        self._thread = threading.Thread(target=self._run, name="SwanLab·Specter", daemon=True)
        self._started = False
        # 回调器，负责触发回调
        self._callbacker = self._ctx.callbacker
        self._max_buffered_records = max_buffered_records
        self._max_buffered_bytes = max_buffered_bytes
        self._buffered_bytes = 0
        # 会话永久丢失属于不可恢复的终态错误：保留未确认批次并阻止后续静默丢弃。
        self._fatal_error: Optional[BaseException] = None
        # Idempotency-Key 绑定到逻辑批次中的记录对象；重试/reattach 保留同一 key，成功确认后清理。
        self._batch_keys: Dict[int, Tuple[Any, str]] = {}
        self._drop_throttle = throttle.WarningThrottle(_DROP_WARNING_INTERVAL, clock=self._clock)

        self._log_batch: LogBatch = []
        self._column_batch: ColumnBatch = []
        self._media_batch: MediaBatch = []
        self._scalar_batch: ScalarBatch = []
        self._histogram_batch: HistogramBatch = []
        self._save_batch: SaveBatch = []

    def start(self) -> None:
        self._thread.start()
        # 必须在 start() 返回（子线程已进入 alive 状态）后再置位，避免并发 emit 误判为已退出。
        self._started = True

    def join(self) -> None:
        if self._thread.is_alive():
            self._thread.join()

    def stop(self) -> None:
        while self.accepting_events:
            try:
                self._queue.put(_STOP, timeout=_STOP_PUT_POLL_INTERVAL)  # type: ignore[arg-type]
                return
            except queue.Full:
                continue

    def flush(self) -> None:
        """阻塞直到调用前入队的所有事件被消费并尝试提交给 Core。

        若 Core 返回可重试错误会持续按退避重试；确定性拒绝沿用 drop-with-warning 语义；
        遇到终态错误时抛出该异常。
        """
        fatal = self._fatal_error
        if fatal is not None:
            raise fatal
        if not self._thread.is_alive():
            raise RuntimeError("SwanLab background consumer is not running")
        if threading.current_thread() is self._thread:
            raise RuntimeError("Cannot flush SwanLab logs from the background consumer thread")
        request = _FlushRequest()
        while True:
            if not self._thread.is_alive():
                fatal = self._fatal_error
                if fatal is not None:
                    raise fatal
                raise RuntimeError("SwanLab background consumer stopped before flush completed")
            try:
                self._queue.put(request, timeout=_STOP_PUT_POLL_INTERVAL)  # type: ignore[arg-type]
                break
            except queue.Full:
                continue
        while not request.done.wait(_STOP_PUT_POLL_INTERVAL):
            if self._thread.is_alive():
                continue
            if request.done.is_set():
                break
            fatal = self._fatal_error
            if fatal is not None:
                raise fatal
            raise RuntimeError("SwanLab background consumer stopped before flush completed")
        if request.error is not None:
            if isinstance(request.error, Exception):
                raise request.error
            raise RuntimeError(f"SwanLab background flush failed: {request.error!r}") from request.error

    @property
    def accepting_events(self) -> bool:
        """启动前和运行中返回 True；线程退出后 emitter 快速丢弃新事件。"""
        return not self._started or self._thread.is_alive()

    @property
    def fatal_error(self) -> Optional[BaseException]:
        """会话永久丢失时记录的首个终态错误；非 None 表示调用方必须显式处理。"""
        return self._fatal_error

    @property
    def _batch_len(self) -> int:
        return (
            len(self._log_batch)
            + len(self._column_batch)
            + len(self._scalar_batch)
            + len(self._media_batch)
            + len(self._histogram_batch)
            + len(self._save_batch)
        )

    @property
    def _batch_full(self) -> bool:
        return self._batch_len >= self._batch_size

    @property
    def _batch_empty(self) -> bool:
        return self._batch_len == 0

    def _take_batches(self) -> BatchTuple:
        batches = (
            self._log_batch,
            self._column_batch,
            self._scalar_batch,
            self._media_batch,
            self._histogram_batch,
            self._save_batch,
        )
        self._log_batch = []
        self._column_batch = []
        self._scalar_batch = []
        self._media_batch = []
        self._histogram_batch = []
        self._save_batch = []
        self._buffered_bytes = 0
        return batches

    def _restore_group(self, name: str, records: list) -> None:
        # 失败的旧数据插回队头，优先于 flush 期间新进来的数据重试
        if name == "logs":
            self._log_batch[:0] = records
        elif name == "columns":
            self._column_batch[:0] = records
        elif name == "scalars":
            self._scalar_batch[:0] = records
        elif name == "media":
            self._media_batch[:0] = records
        elif name == "histograms":
            self._histogram_batch[:0] = records
        else:
            self._save_batch[:0] = records
        self._buffered_bytes += sum(record.ByteSize() for record in records)

    def _append(self, batch: list, record: Any) -> None:
        """统一维护缓冲上限；超限时丢弃新记录，避免训练线程被 RPC 故障阻塞。"""
        size = record.ByteSize()
        if self._batch_len + 1 > self._max_buffered_records or self._buffered_bytes + size > self._max_buffered_bytes:
            dropped = self._drop_throttle.record()
            if dropped > 0:
                with console.skip_capture():
                    console.warning(
                        f"Dropping {dropped} buffered record(s): "
                        f"consumer backlog exceeds {self._max_buffered_records} records "
                        f"or {self._max_buffered_bytes} bytes"
                    )
            return
        batch.append(record)
        self._buffered_bytes += size

    def _record_batch_id(self, record: Any) -> Optional[str]:
        entry = self._batch_keys.get(id(record))
        if entry is None:
            return None
        if entry[0] is not record:
            self._batch_keys.pop(id(record), None)
            return None
        return entry[1]

    def _assign_batch_id(self, records: list) -> str:
        batch_id = uuid4().hex
        for record in records:
            self._batch_keys[id(record)] = (record, batch_id)
        return batch_id

    def _forget_batch_keys(self, records: list) -> None:
        for record in records:
            entry = self._batch_keys.get(id(record))
            if entry is not None and entry[0] is record:
                self._batch_keys.pop(id(record), None)

    def _chunk_batches(self, records: list, limit: int) -> list[Tuple[list, str]]:
        """切分新记录并复用以 Idempotency-Key 标识的待重试逻辑批次，禁止把两者混进同一请求。"""
        chunks: list[Tuple[list, str]] = []
        index = 0
        total = len(records)
        while index < total:
            existing = self._record_batch_id(records[index])
            if existing is not None:
                end = index + 1
                while end < total and end - index < limit and self._record_batch_id(records[end]) == existing:
                    end += 1
                chunks.append((records[index:end], existing))
                index = end
                continue
            end = index + 1
            while end < total and end - index < limit and self._record_batch_id(records[end]) is None:
                end += 1
            chunk = records[index:end]
            chunks.append((chunk, self._assign_batch_id(chunk)))
            index = end
        return chunks

    def _send_to_core(self, kind: str, records: list, batch_id: Optional[str]) -> None:
        if batch_id and getattr(self._core, "supports_idempotency_keys", False) is True:
            self._core.upsert_batch(kind, records, idempotency_key=batch_id)
            return
        getattr(self._core, f"upsert_{kind}")(records)

    def _queue_timeout(self) -> float:
        """把下一次 flush 时间折算成 queue.get 的等待上限，避免 sleep 轮询。"""
        if self._retry_at is None:
            return self._flush_timeout
        remaining = self._retry_at - self._clock()
        return max(0.0, min(self._flush_timeout, remaining))

    def _retry_due(self) -> bool:
        return self._retry_at is None or self._clock() >= self._retry_at

    def _schedule_retry(self, exc: Exception) -> None:
        self._retry_attempt += 1
        exponent = min(self._retry_attempt - 1, _MAX_BACKOFF_EXPONENT)
        delay = min(self._retry_max_delay, self._retry_base_delay * (2**exponent))
        self._retry_at = self._clock() + delay
        console.debug(f"Core upsert failed; retrying in {delay:.2f}s: {exc}", write_to_tty=False)

    def _drain_before_stop(self) -> None:
        # 退出前忽略退避；stop_timeout=None 时持续阻塞重试直到排空或遇确定性拒绝
        self._retry_at = None
        self._retry_attempt = 0
        if self._fatal_error is not None:
            return
        stall_deadline = None if self._stop_timeout is None else self._clock() + self._stop_timeout
        while not self._batch_empty:
            before = self._batch_len
            self._flush()
            if self._batch_empty:
                break
            if self._retry_at is None:
                # 确定性失败丢弃了部分分片但同组仍有剩余片未发：继续推进直到排空或零进展
                if self._batch_len < before:
                    continue
                break
            if self._stop_timeout is not None and self._stop_timeout <= 0:
                break
            if self._batch_len < before:
                if stall_deadline is not None and self._stop_timeout is not None:
                    stall_deadline = self._clock() + self._stop_timeout
                # Core 已恢复接收：下一轮从最小退避继续，避免单次大积压拖慢排空
                self._retry_attempt = 0
                self._retry_at = self._clock() + self._retry_base_delay
            now = self._clock()
            if stall_deadline is not None:
                remaining = stall_deadline - now
                if remaining <= 0:
                    break
                wait_for = min(max(0.0, self._retry_at - now), remaining)
            else:
                wait_for = max(0.0, self._retry_at - now)
            if wait_for > 0:
                self._sleep(wait_for)

    def _run(self) -> None:
        stopping = False
        while True:
            with safe.block(message="SwanLab background logger thread error"):
                flush_request: Optional[_FlushRequest] = None
                try:
                    event = self._queue.get(timeout=self._queue_timeout())
                except queue.Empty:
                    # 队列空闲：退避到期且仍有积压时刷盘
                    if not self._batch_empty and self._retry_due():
                        self._flush()
                    continue
                if event is _STOP:
                    stopping = True
                elif isinstance(event, _FlushRequest):
                    flush_request = event
                else:
                    self._handle_event(event)
                    # 突发写入时一次聚拢待消费事件，降低高频小包 RPC 往返
                    while self._batch_len < self._rpc_batch_size:
                        try:
                            next_event = self._queue.get_nowait()
                        except queue.Empty:
                            break
                        if next_event is _STOP:
                            stopping = True
                            break
                        if isinstance(next_event, _FlushRequest):
                            flush_request = next_event
                            break
                        self._handle_event(next_event)
                if stopping:
                    self._drain_before_stop()
                    break
                if flush_request is not None:
                    self._serve_flush_request(flush_request)
                if self._fatal_error is not None:
                    break
                if self._batch_full and self._retry_due():
                    self._flush()
        if not self._batch_empty:
            with console.skip_capture():
                console.warning(f"Core did not accept {self._batch_len} buffered record(s) before shutdown")
        # 线程退出时清理状态
        self._resolver.clear()

    def _serve_flush_request(self, request: _FlushRequest) -> None:
        """消费 flush 屏障：排空当前批次（可重试失败会持续退避重试）后唤醒调用方。"""
        try:
            while not self._batch_empty:
                if self._fatal_error is not None:
                    request.error = self._fatal_error
                    break
                before = self._batch_len
                self._flush()
                if self._fatal_error is not None:
                    request.error = self._fatal_error
                    break
                if self._batch_empty:
                    break
                if self._retry_at is None:
                    # 确定性失败会丢弃失败分片并推进剩余分片；无进展时避免死循环。
                    if self._batch_len < before:
                        continue
                    request.error = RuntimeError("SwanLab failed to flush buffered records to Core")
                    break
                wait_for = max(0.0, self._retry_at - self._clock())
                if wait_for > 0:
                    self._sleep(wait_for)
        except BaseException as exc:
            request.error = exc
        finally:
            request.done.set()

    def _handle_event(self, event) -> None:
        if isinstance(event, MetricLogEvent):
            self._handle_metric_log(event)
        elif isinstance(event, MetricDefineEvent):
            self._resolver.handle_define(event)
        elif isinstance(event, ConfigEvent):
            self._append(self._save_batch, self._builder.build_config(event))
        elif isinstance(event, LogEvent):
            self._append(self._log_batch, self._builder.build_log(event))
            console.debug(f"Buffered terminal log record: pending={len(self._log_batch)}", write_to_tty=False)
        elif isinstance(event, FileSaveEvent):
            self._append(self._save_batch, self._builder.build_save(event))

    def _handle_metric_log(self, event: MetricLogEvent) -> None:
        """处理指标日志事件：构建 scalar/media 记录；调用过 define_metric 时额外物化列定义，
        并为 custom X 轴指标做跨 step 的 X/Y 对齐。

        按是否登记过 define rule 分流：
        - 未调用过 define_metric → _log_plain：纯构建，列由 core 收到数据后自动创建；
        - 存在 define rule → _log_define：物化 define 过的列 + custom X 对齐机制。
        """
        # 1. 过滤用户伪造的系统前缀 key
        raw_data = event.data
        data: Dict[str, Any] = {}
        for key, value in raw_data.items():
            if helper.is_system_key(key):
                # 系统列名不允许用户伪造，避免覆盖 swanlab 内部列定义
                # 这种情况比较少见，并且通常为有意为之，因此打印warning而非debug
                console.warning(f"Metric '{key}' at step {event.step} is a system key, skipped")
                continue
            data[key] = value

        if self._resolver.has_rules:
            self._log_define(event, data)
        else:
            self._log_plain(event, data)

    def _log_plain(self, event: MetricLogEvent, data: Dict[str, Any]) -> None:
        """无 define 路径：纯构建 data record，不产出任何 ColumnRecord——列由 core
        收到数据后自动创建（与未引入 define_metric 时的行为一致）。

        仍调用 resolve_concrete 登记 automatic 状态：钉住 "key 首次 log 后 define
        不再生效" 的契约，之后到达的 define 无法认领已 log 过的 key。
        """
        for key, value in data.items():
            with safe.block(message=f"Error when parsing metric '{key}'"):
                data_record, _ = self._builder.build_scalar_or_media(value, key, event.timestamp, event.step)
                if data_record is None:
                    console.warning(f"Metric '{key}' at step {event.step} returned no data, skipped")
                    continue
                metric_class = self._metric_class_of(data_record)
                self._resolver.resolve_concrete(key, metric_class)  # 仅登记钉住，不物化
                self._append_data_record(data_record)

    @staticmethod
    def _metric_class_of(data_record: Union[ScalarRecord, MediaRecord, HistogramRecord]) -> str:
        if isinstance(data_record, ScalarRecord):
            return "SCALAR"
        if isinstance(data_record, HistogramRecord):
            return "HISTOGRAM"
        return "MEDIA"

    def _log_define(self, event: MetricLogEvent, data: Dict[str, Any]) -> None:
        """有 define 路径：预扫描/候选注入（存在 custom X 规则时）→ 构建 + 物化 define
        过的列 + custom X 的 Y 按 X 值去重 → 提交注入。
        """
        # 2. 预扫描，仅在登记过 custom X 规则时执行：收集显式 scalar 值并更新 custom X 缓存
        explicit_scalars: dict[str, float] = {}
        scalar_values: dict[str, ScalarValue] = {}
        if self._resolver.has_custom_x:
            for key, value in data.items():
                if not is_scalar_value(value):
                    continue
                # 预扫描失败不单独报 error：第 3 步 build 时同一值会再次 transform，
                # 届时以完整上下文上报；此处仅留 debug 级别
                with safe.block(message=f"Error when pre-scanning scalar '{key}'", level="debug", write_to_tty=False):
                    scalar_value = Scalar.transform(value)
                    # transform 结果（含 nan）缓存供第 4 步复用，避免 build 时二次提取 tensor/numpy
                    scalar_values[key] = scalar_value
                    val = scalar_value.number
                    if math.isfinite(val):
                        explicit_scalars[key] = val
            # 收集完毕，更新 custom X 缓存，此时搜集仅显式标量值，避免 media/nan 注入
            for key, val in explicit_scalars.items():
                self._resolver.update_custom_x_cache(key, val, event.step)

        # 3. 计算候选注入，为 custom X 且 event 未含 X 的 Y 生成最近真实 X 值
        # candidate_x 将是最终上报的注入 X 值
        candidate_x: dict[str, float] = {}
        for key in explicit_scalars:
            concrete = self._resolver.resolve_concrete(key, "SCALAR")
            # 3.1 显式 step_sync=False 的 Y 不参与注入
            if not concrete.effective.step_sync:
                continue
            # 3.2 如果x轴为系统内部step，则不参与注入
            x_axis = concrete.effective.x_axis
            if not helper.is_custom_x(x_axis):
                continue
            # 3.3 如果用户在本次 event 里显式 log 了 X 值，则不注入
            if x_axis in data or x_axis in candidate_x:
                continue
            # 3.4 从 cache 取最近真实 X 值；X 尚无任何真实值时注入默认 0，
            # 使 X 序列从首个绑定 Y 的 step 起出现，而非等到 X 自身首次 log
            cached_x = self._resolver.get_custom_x(x_axis)
            if cached_x is None:
                cached_x = 0.0
            candidate_x[x_axis] = cached_x

        # 4. 把本次 log 的每个 key 变成 record，包括：
        # - 首次物化 ColumnRecord
        # - 构建 ScalarRecord / MediaRecord
        # - custom X 标量按 X 值去重，记录被存活 Y 消费的候选 X
        consumed_candidate_x: set[str] = set()
        for key, value in data.items():
            with safe.block(message=f"Error when parsing metric '{key}'"):
                # 4.1 复用预扫描的 transform 结果构建 record，避免对 tensor/numpy 的二次 .item() 提取
                cached = scalar_values.get(key)
                if cached is not None:
                    data_record = Scalar.build_data_record(
                        key=key, step=event.step, timestamp=event.timestamp, data=cached
                    )
                else:
                    data_record, _ = self._builder.build_scalar_or_media(value, key, event.timestamp, event.step)
                if data_record is None:
                    console.warning(f"Metric '{key}' at step {event.step} returned no data, skipped")
                    continue

                # 4.2 物化 ColumnRecord，resolver侧保证仅对define过的 key 物化一次，后续 log 不再重复发 ColumnRecord
                # 对于未define的key，物化行为依旧交给core自动处理
                is_scalar = isinstance(data_record, ScalarRecord)
                metric_class = self._metric_class_of(data_record)
                concrete = self._resolver.resolve_concrete(key, metric_class)
                col = self._resolver.materialize_column(key, metric_class, data_record.type)
                if col is not None:
                    self._append(self._column_batch, col)

                # 4.3 custom X 轴 first-writer-wins：同一 X 值上首次 Y 值为准
                x_axis = concrete.effective.x_axis
                if is_scalar and helper.is_custom_x(x_axis):
                    x_value = explicit_scalars.get(x_axis)
                    used_candidate = False
                    # 进行 step 对齐，如果当前log没有显式 log X 值，则尝试从候选注入中取最近的真实 X 值
                    if x_value is None and concrete.effective.step_sync:
                        x_value = candidate_x.get(x_axis)
                        used_candidate = x_value is not None
                    # 对本次提交的(x, y)进行x轴值的去重，比如(1,2)、(1,3)，仅保留第一条(1,2)，第二条(1,3)会被丢弃
                    if x_value is not None and not self._resolver.try_accept_x_value(key, x_value):
                        console.debug(
                            f"Skipping '{key}': duplicate X value {x_value} for '{x_axis}'",
                            write_to_tty=False,
                            write_to_file=True,
                        )
                        continue
                    if used_candidate:
                        consumed_candidate_x.add(x_axis)

                self._append_data_record(data_record)

        # 5. 提交注入X值：只有当某个 Y 真正用上了缓存 X 值、且该 Y 没被去重丢弃时，才为这个 X 构建 record 并标记本 step 已注入。
        for x_axis in candidate_x:
            if x_axis not in consumed_candidate_x:
                continue
            if not self._resolver.try_inject_x(x_axis, event.step):
                continue
            with safe.block(message=f"Error when injecting custom X '{x_axis}'"):
                injected_record, _ = self._builder.build_scalar_or_media(
                    candidate_x[x_axis], x_axis, event.timestamp, event.step
                )
                # 注入值恒为标量（来自 cache 的 float）；isinstance 同时收窄 pyright 类型
                if isinstance(injected_record, ScalarRecord):
                    self._append(self._scalar_batch, injected_record)

    def _append_data_record(self, data_record: Union[ScalarRecord, MediaRecord, HistogramRecord]) -> None:
        """按类型把 data record 追加到对应批次。"""
        if isinstance(data_record, ScalarRecord):
            self._append(self._scalar_batch, data_record)
        elif isinstance(data_record, HistogramRecord):
            self._append(self._histogram_batch, data_record)
        else:
            self._append(self._media_batch, data_record)

    def _flush(self) -> None:
        if self._batch_empty:
            return
        if self._fatal_error is not None:
            return
        self._retry_at = None
        log_batch, column_batch, scalar_batch, media_batch, histogram_batch, save_batch = self._take_batches()

        restored: List[Tuple[str, list]] = []
        retryable_error: Optional[Exception] = None
        sent_any = False
        small_chunk_size = max(1, self._batch_size)
        bulk_chunk_size = max(small_chunk_size, self._rpc_batch_size)

        def send(name: str, records: list, call: Callable[[list, str], None], *, limit: int = small_chunk_size) -> None:
            """按分片上限提交，失败只回塞未成功的部分；超限分片对半拆开重发。"""
            nonlocal retryable_error, sent_any
            if not records:
                return
            if self._fatal_error is not None:
                restored.append((name, records))
                return
            pending = deque(self._chunk_batches(records, limit))
            while pending:
                chunk, batch_id = pending.popleft()
                try:
                    call(chunk, batch_id)
                except Exception as exc:
                    if _is_too_large(exc):
                        self._forget_batch_keys(chunk)
                        if len(chunk) > 1:
                            # 单次请求超过传输上限：对半拆开重发，别让一条超限记录带走同片其它记录
                            half = len(chunk) // 2
                            right = chunk[half:]
                            left = chunk[:half]
                            right_id = self._assign_batch_id(right)
                            left_id = self._assign_batch_id(left)
                            pending.appendleft((right, right_id))
                            pending.appendleft((left, left_id))
                        else:
                            with console.skip_capture():
                                console.warning(
                                    f"Dropping {name} record '{_record_label(chunk[0])}': "
                                    f"single record exceeds the transport limit: {exc}"
                                )
                        continue
                    remaining = [record for group, _ in pending for record in group]
                    if _is_retryable(exc):
                        if retryable_error is None:
                            retryable_error = exc
                        restored.append((name, chunk + remaining))
                    elif getattr(exc, "session_lost", False):
                        # 不复用旧 session 的确定性失败：保留记录并上报终态，不再打印 Dropping 后丢弃。
                        retained = chunk + remaining
                        self._fatal_error = exc
                        restored.append((name, retained))
                        with console.skip_capture():
                            console.error(
                                f"Core session lost; retaining {len(retained)} {name} record(s) "
                                f"without acknowledgement: {exc}"
                            )
                    else:
                        # 确定性拒绝：只丢弃被拒绝的分片，剩余记录继续回塞
                        self._forget_batch_keys(chunk)
                        with console.skip_capture():
                            console.warning(
                                f"Dropping {name} records after terminal failure: count={len(chunk)}: {exc}"
                            )
                        if remaining:
                            restored.append((name, remaining))
                    return
                self._forget_batch_keys(chunk)
                sent_any = True

        # 分片前先 coalesce，避免同一列跨片重复上报
        coalesced_columns: dict[tuple[str, int], ColumnRecord] = {}
        for col in column_batch:
            coalesced_columns[(col.column_key, col.column_type)] = col

        send("logs", log_batch, self._send_logs)
        send("columns", list(coalesced_columns.values()), self._send_columns, limit=bulk_chunk_size)
        send("scalars", scalar_batch, self._send_scalars, limit=bulk_chunk_size)
        send("media", media_batch, self._send_media)
        send("histograms", histogram_batch, self._send_histograms)
        send("saves", save_batch, self._send_saves)

        for name, records in restored:
            self._restore_group(name, records)

        if retryable_error is not None and self._fatal_error is None:
            if sent_any:
                # 已有分片成功说明 Core 仍在吞吐，重置退避计数避免部分推进却退避拉满
                self._retry_attempt = 0
            self._schedule_retry(retryable_error)
        else:
            self._retry_attempt = 0

    def _send_logs(self, log_batch: LogBatch, batch_id: Optional[str] = None) -> None:
        console.debug(f"Flushing log records to core: count={len(log_batch)}", write_to_tty=False)
        self._send_to_core("logs", log_batch, batch_id)
        console.debug(f"Core log call completed: count={len(log_batch)}", write_to_tty=False)
        with safe.block(message="log flush callback error"):
            self._callbacker.on_log_flush(log_batch)

    def _send_columns(self, column_batch: ColumnBatch, batch_id: Optional[str] = None) -> None:
        console.debug(f"Flushing column records to core: count={len(column_batch)}", write_to_tty=False)
        self._send_to_core("columns", column_batch, batch_id)

    def _send_scalars(self, scalar_batch: ScalarBatch, batch_id: Optional[str] = None) -> None:
        self._send_to_core("scalars", scalar_batch, batch_id)
        with safe.block(message="scalar flush callback error"):
            self._callbacker.on_scalar_flush(scalar_batch)

    def _send_media(self, media_batch: MediaBatch, batch_id: Optional[str] = None) -> None:
        self._send_to_core("media", media_batch, batch_id)
        with safe.block(message="media flush callback error"):
            self._callbacker.on_media_flush(media_batch)

    def _send_histograms(self, histogram_batch: HistogramBatch, batch_id: Optional[str] = None) -> None:
        self._send_to_core("histograms", histogram_batch, batch_id)
        with safe.block(message="histogram flush callback error"):
            self._callbacker.on_histogram_flush(histogram_batch)

    def _send_saves(self, save_batch: SaveBatch, batch_id: Optional[str] = None) -> None:
        self._send_to_core("saves", save_batch, batch_id)
