"""启动成功前的可见范围、回调兼容和失败回滚。"""

import threading
from concurrent.futures import ThreadPoolExecutor

import pytest

import swanlab
from swanlab.proto.swanlab.record.v1.record_pb2 import Record
from swanlab.sdk.internal.store import DataStoreReader


@pytest.fixture(params=["core_python", "core"])
def offline_settings(request):
    if request.param == "core":
        request.getfixturevalue("require_core_binary")
    swanlab.require(request.param)
    return swanlab.Settings.model_validate(
        {
            "probe": {"hardware": False, "monitor": False, "git": False, "requirements": False},
            "terminal": {"proxy_type": "none"},
        }
    )


@pytest.mark.parametrize("fail", [False, True])
def test_config_must_commit_before_publishing_run(fail, offline_settings):
    entered = threading.Event()
    release = threading.Event()

    class Config(dict):
        def __bool__(self):
            with pytest.raises(RuntimeError, match="initializing"):
                swanlab.finish()
            entered.set()
            assert release.wait(5)
            if fail:
                raise ValueError("invalid config")
            return True

    with ThreadPoolExecutor(max_workers=1) as pool:
        future = pool.submit(
            swanlab.init, mode="offline", project="startup", settings=offline_settings, config=Config(batch_size=8)
        )
        try:
            if not entered.wait(10):
                future.result(timeout=1)
                pytest.fail("init skipped the configuration step")
            assert not swanlab.has_run()
            assert swanlab.run is None
            with pytest.raises(RuntimeError, match="requires an active Run"):
                swanlab.log({"early": 1}, flush=True)
        finally:
            release.set()
        if fail:
            with pytest.raises(ValueError, match="invalid config"):
                future.result(timeout=5)
            assert swanlab.run is None
        else:
            with future.result(timeout=5) as run:
                assert swanlab.run is run
                assert run.config["batch_size"] == 8


def test_init_callback_can_prepare_metrics_and_files_only_on_its_thread(tmp_path, offline_settings):
    checkpoint = tmp_path / "checkpoint.txt"
    checkpoint.write_text("ready")
    metadata = tmp_path / "metadata.txt"
    metadata.write_text("info")
    saved = []
    observed = []

    class Prepare(swanlab.Callback):
        @property
        def name(self):
            return "prepare"

        def on_run_initialized(self, *args, **kwargs):
            run = swanlab.get_run()
            with ThreadPoolExecutor(max_workers=1) as pool:
                observed.append(pool.submit(lambda: swanlab.run).result(timeout=5))
                with pytest.raises(RuntimeError, match="requires an active Run"):
                    pool.submit(run.define_metric, "too_early").result(timeout=5)
            run.config.update({"framework": "demo"})
            run.define_metric("loss", hidden=True)
            swanlab.define_metric("acc", hidden=True)
            saved.extend(run.save(checkpoint, base_path=tmp_path, policy="now"))
            saved.extend(swanlab.save(metadata, base_path=tmp_path, policy="now"))
            observed.append(run)

    with swanlab.init(mode="offline", project="startup", settings=offline_settings, callbacks=[Prepare()]) as run:
        assert observed == [None, run]
        assert saved == ["checkpoint.txt", "metadata.txt"]
        assert run.config["framework"] == "demo"
        run.log({"loss": 0.1, "acc": 0.9}, flush=True)

    reader = DataStoreReader()
    reader.open(next(run.dir.glob("run-*.swanlab")))
    try:
        records = [Record.FromString(data) for data in reader]
    finally:
        reader.close()
    columns = {record.column.column_key: record.column for record in records if record.HasField("column")}
    assert columns["loss"].hidden and columns["acc"].hidden
    assert set(saved) <= {record.save.name for record in records if record.HasField("save")}
