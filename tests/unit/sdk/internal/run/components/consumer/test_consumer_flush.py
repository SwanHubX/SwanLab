"""BackgroundConsumer flush 屏障与 Run.log(flush=...) 测试。"""

import threading
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from google.protobuf.timestamp_pb2 import Timestamp

from swanlab.proto.swanlab.metric.data.v1.data_pb2 import MediaRecord, ScalarRecord
from swanlab.sdk.internal.bus.events import MetricLogEvent
from swanlab.sdk.internal.core_go.config import CoreGoError, ReasonCode, Stage
from swanlab.sdk.internal.pkg import console as pkg_console
from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.run import Run
from swanlab.sdk.protocol import CoreProtocolError


def _metric_event(step: int = 1) -> MetricLogEvent:
    return MetricLogEvent(data={"loss": 1.0}, step=step, timestamp=Timestamp(seconds=step))


def test_flush_blocks_until_prior_records_submitted(make_retry_consumer):
    consumer, core, _ = make_retry_consumer()
    submitted = threading.Event()
    release = threading.Event()

    def upsert(_records):
        submitted.set()
        release.wait(timeout=2)

    core.upsert_scalars.side_effect = upsert
    consumer.start()
    try:
        consumer._queue.put(_metric_event())
        assert submitted.wait(timeout=2)

        finished = threading.Event()

        def call_flush():
            consumer.flush()
            finished.set()

        thread = threading.Thread(target=call_flush)
        thread.start()
        assert not finished.wait(timeout=0.1)
        release.set()
        assert finished.wait(timeout=2)
        thread.join(timeout=2)
        assert core.upsert_scalars.call_count == 1
    finally:
        release.set()
        consumer.stop()
        consumer.join()


def test_flush_returns_on_retryable_failure_and_retries_in_background(make_retry_consumer):
    consumer, core, clock = make_retry_consumer(retry_base_delay=0.05, retry_max_delay=0.05)
    retried = threading.Event()
    calls = 0

    def upsert(_records):
        nonlocal calls
        calls += 1
        if calls == 1:
            raise CoreProtocolError("busy", retryable=True)
        retried.set()

    core.upsert_scalars.side_effect = upsert
    consumer.start()
    try:
        consumer._queue.put(_metric_event())
        consumer.flush()
        assert calls == 1
        assert len(consumer._scalar_batch) == 1
        clock.advance(0.05)
        assert retried.wait(timeout=2)
        assert calls == 2
        assert consumer._scalar_batch == []
    finally:
        consumer.stop()
        consumer.join()


def test_flush_does_not_bypass_retry_backoff(make_retry_consumer):
    consumer, core, clock = make_retry_consumer(retry_base_delay=0.5, retry_max_delay=0.5)
    retried = threading.Event()
    calls = 0

    def upsert(_records):
        nonlocal calls
        calls += 1
        if calls == 1:
            raise CoreProtocolError("busy", retryable=True)
        retried.set()

    core.upsert_scalars.side_effect = upsert
    consumer.start()
    try:
        consumer._queue.put(_metric_event())
        consumer.flush()
        assert calls == 1

        consumer._queue.put(_metric_event(step=2))
        consumer.flush()
        assert calls == 1

        clock.advance(0.5)
        assert retried.wait(timeout=2)
        assert calls == 3
        assert consumer._scalar_batch == []
    finally:
        consumer.stop()
        consumer.join()


def test_flush_stops_after_retryable_error_without_calling_other_channels(make_retry_consumer):
    consumer, core, _ = make_retry_consumer()
    core.upsert_scalars.side_effect = CoreProtocolError("busy", retryable=True)
    consumer._scalar_batch.append(ScalarRecord(key="loss", step=1))
    consumer._media_batch.append(MediaRecord(key="image", step=1))
    consumer.start()
    try:
        consumer.flush()
        assert core.upsert_scalars.call_count == 1
        core.upsert_media.assert_not_called()
        assert len(consumer._scalar_batch) == 1
        assert len(consumer._media_batch) == 1
    finally:
        consumer.stop()
        consumer.join()


def test_flush_raises_when_consumer_not_running(make_retry_consumer):
    consumer, _, _ = make_retry_consumer()
    with pytest.raises(RuntimeError, match="not running"):
        consumer.flush()


def test_flush_returns_after_deterministic_rejection(monkeypatch, make_retry_consumer):
    monkeypatch.setattr(pkg_console, "warning", lambda *args, **kwargs: None)
    consumer, core, _ = make_retry_consumer()
    core.upsert_scalars.side_effect = CoreProtocolError("bad record", retryable=False)
    consumer.start()
    try:
        consumer._queue.put(_metric_event())
        consumer.flush()
        assert core.upsert_scalars.call_count == 1
        assert consumer._scalar_batch == []
    finally:
        consumer.stop()
        consumer.join()


def test_run_log_flush_uses_settings_and_override():
    consumer = MagicMock()
    settings = SimpleNamespace(flush=True)
    run = SimpleNamespace(
        _api_lock=threading.RLock(),
        _init_pid=fork.current_pid(),
        alive=True,
        _components=SimpleNamespace(consumer=consumer),
        _ctx=SimpleNamespace(config=SimpleNamespace(settings=settings)),
        _log_impl=MagicMock(),
    )

    Run.log(run, {"loss": 1.0})  # type: ignore[arg-type]
    consumer.flush.assert_called_once()
    run._log_impl.assert_called_once_with({"loss": 1.0}, None)

    Run.log(run, {"loss": 2.0}, flush=False)  # type: ignore[arg-type]
    consumer.flush.assert_called_once()

    settings.flush = False
    Run.log(run, {"loss": 3.0})  # type: ignore[arg-type]
    consumer.flush.assert_called_once()

    Run.log(run, {"loss": 4.0}, flush=True)  # type: ignore[arg-type]
    assert consumer.flush.call_count == 2


def test_run_log_never_raises_on_flush_failure():
    consumer = MagicMock()
    consumer.flush.side_effect = CoreGoError(Stage.RPC, ReasonCode.SESSION_NOT_FOUND, "gone")
    run = SimpleNamespace(
        _api_lock=threading.RLock(),
        _init_pid=fork.current_pid(),
        alive=True,
        _components=SimpleNamespace(consumer=consumer),
        _ctx=SimpleNamespace(config=SimpleNamespace(settings=SimpleNamespace(flush=True))),
        _log_impl=MagicMock(),
    )

    assert Run.log(run, {"loss": 1.0}) is None  # type: ignore[arg-type]
    consumer.flush.assert_called_once()


def test_flush_wraps_consumer_base_exception(make_retry_consumer):
    consumer, core, _ = make_retry_consumer()
    core.upsert_scalars.side_effect = SystemExit("boom")
    consumer.start()
    try:
        consumer._queue.put(_metric_event())
        with pytest.raises(RuntimeError, match="background flush failed"):
            consumer.flush()
    finally:
        consumer.stop()
        consumer.join()
