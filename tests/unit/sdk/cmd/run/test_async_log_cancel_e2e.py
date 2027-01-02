"""通过 SDK 取消异步日志，重新初始化后检查两个 Run 的真实离线记录。"""

import asyncio
import threading
from pathlib import Path

import pytest

import swanlab
from swanlab.proto.swanlab.record.v1.record_pb2 import Record
from swanlab.sdk.internal.store import DataStoreReader


@pytest.fixture(params=["core_python", "core"], autouse=True)
def offline_backend(request):
    if request.param == "core":
        request.getfixturevalue("require_core_binary")
    swanlab.require(request.param)


def _start_run():
    settings = swanlab.Settings.model_validate(
        {"probe": {"hardware": False, "monitor": False, "git": False, "requirements": False}}
    )
    return swanlab.init(mode="offline", project="async-cancel", settings=settings)


def _scalar_keys(directory: Path) -> list[str]:
    (path,) = directory.glob("run-*.swanlab")
    reader = DataStoreReader()
    reader.open(path)
    try:
        records = [Record.FromString(data) for data in reader]
    finally:
        reader.close()
    assert records[-1].HasField("finish")
    return sorted(record.scalar.key for record in records if record.HasField("scalar"))


def test_cancel_queued_thread_log_then_start_new_run():
    # 占满默认的 4 个工作线程，使下一个任务确定处于排队状态。
    ready = threading.Barrier(5, timeout=10)
    release = threading.Event()

    def compute(index):
        ready.wait()
        assert release.wait(10)
        return {f"worker_{index}": index}

    with _start_run() as first:
        tasks = [swanlab.async_log(compute, i) for i in range(4)]
        try:
            ready.wait()
            assert not tasks[0].cancel()
            queued = swanlab.async_log(lambda: {"cancelled": 1})
            assert queued.cancel()
        finally:
            release.set()
    with _start_run() as second:
        swanlab.log({"next": 1})
    assert queued.cancelled()
    assert _scalar_keys(first.dir) == [f"worker_{i}" for i in range(4)]
    assert _scalar_keys(second.dir) == ["next"]


def test_cancel_running_coroutine_then_start_new_run():
    async def exercise():
        started, release, cleaned = asyncio.Event(), asyncio.Event(), asyncio.Event()

        async def compute():
            started.set()
            try:
                await asyncio.wait_for(release.wait(), timeout=10)
                swanlab.log({"late": 1})
                return {"cancelled": 1}
            finally:
                cleaned.set()

        first = _start_run()
        swanlab.log({"initial": 1})
        job = swanlab.async_log(compute, mode="asyncio")
        await asyncio.wait_for(started.wait(), timeout=5)
        assert job.cancel()
        await asyncio.to_thread(first.finish)
        cleaned_before_restart = cleaned.is_set()
        with _start_run() as second:
            release.set()
            await asyncio.wait_for(cleaned.wait(), timeout=5)
            swanlab.log({"next": 1})
        assert _scalar_keys(first.dir) == ["initial"]
        assert _scalar_keys(second.dir) == ["next"]
        assert cleaned_before_restart and job.cancelled()

    asyncio.run(exercise())
