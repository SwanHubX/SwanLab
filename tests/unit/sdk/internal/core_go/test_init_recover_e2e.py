"""跨进程 Python SDK <-> Go Core 断网恢复端到端测试。"""

from __future__ import annotations

import socket
import time
from contextlib import closing
from pathlib import Path
from typing import Any, Dict, Optional

import pytest

import swanlab
from swanlab.exceptions import AuthenticationError
from swanlab.proto.swanlab.operation.v1.operation_pb2 import CLOUD_STATE_FAILED
from swanlab.proto.swanlab.record.v1.record_pb2 import Record
from swanlab.sdk.internal.core_python import client as py_client
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.settings import Settings, set_global_settings
from swanlab.sdk.internal.store import DataStoreReader


@pytest.fixture(autouse=True)
def _enable_go_core():
    swanlab.require("core")


def _base_settings(
    url: str,
    log_dir: Path,
    *,
    skip_store: bool = False,
    enable_probes: bool = False,
    extra: Optional[Dict[str, Any]] = None,
) -> Settings:
    data: Dict[str, Any] = {
        "api_key": "test-api-key",
        "api_host": url,
        "web_host": url,
        "log_dir": str(log_dir),
        "core": {
            "skip_store": skip_store,
            "health_probe_interval": 0.2,
            "health_probe_timeout": 0.5,
            "health_degrade_threshold": 1,
            "health_recover_threshold": 1,
        },
        "probe": {
            "hardware": enable_probes,
            "requirements": enable_probes,
            "conda": enable_probes,
            "git": enable_probes,
            "swanlab": enable_probes,
            "monitor": enable_probes,
        },
    }
    if extra:
        data.update(extra)
    return Settings.model_validate(data)


def _wait_for_cloud_resolution(run: Any, timeout: float = 8.0) -> None:
    """等待后台接入成功或明确失败，避免在前端状态仍未同步时下结论。"""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        run._sync_cloud_status()
        if run._path or run._cloud_state == CLOUD_STATE_FAILED:
            return
        time.sleep(0.05)
    pytest.fail(f"run {run.id} did not resolve cloud status within {timeout}s")


def _wait_for_cloud_attach(run: Any, timeout: float = 8.0) -> None:
    _wait_for_cloud_resolution(run, timeout)
    assert run._path, f"run {run.id} failed to attach: {run._cloud_error}"


def test_online_init_502_recovers_and_keeps_url_after_context_exit(
    tmp_path: Path, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """init 时后端返回 502，训练继续写入本地；训练期间恢复建实验，退出 with 后保留可读的 run.url。"""
    if py_client.exists():
        py_client.reset()
    with start_mock_cloud(server_status=502, house_status=502) as cloud:
        state = cloud.state
        with swanlab.init(
            mode="online",
            on_online_error="offline",
            project="recover-e2e",
            settings=_base_settings(cloud.url, tmp_path / "logs"),
        ) as run:
            assert run.mode == "online"
            with pytest.raises(ValueError, match="has not connected to SwanLab online service yet"):
                _ = run.path
            for step in range(1, 11):
                run.log({"loss": round(1.0 / step, 4)}, step=step)
            with state.lock:
                state.server_status = 200
                state.house_status = 200
            _wait_for_cloud_attach(run)

        assert run.path == f"/@alice/recover-e2e/{run.id}"
        assert run.url == f"{cloud.url}/@alice/recover-e2e/runs/{run.id}"

    assert_no_owned_core_process()
    assert state.exp_creates == 1
    assert sorted(state.scalar_steps) == list(range(1, 11))
    assert state.stop_states == ["FINISHED"]


@pytest.mark.parametrize("status", [400, 408, 422])
def test_online_startup_server_status_enters_recovery(
    tmp_path: Path, status, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """正常启动时项目接口返回非认证 4xx，Go core 应进入恢复而非抛错中断训练。"""
    if py_client.exists():
        py_client.reset()
    # 登录与 /api/auth/verify 正常，项目接口返回服务端状态
    with start_mock_cloud(server_status=status, house_status=200, login_status=200) as cloud:
        state = cloud.state
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="server-status-recover",
            settings=_base_settings(cloud.url, tmp_path / "logs"),
        )
        assert run.mode == "online"
        run.log({"loss": 0.5}, step=1)
        started = time.monotonic()
        run.finish()
        assert time.monotonic() - started < 3.0
        run_files = list(Path(run.dir).glob("run-*.swanlab"))
        assert run_files and run_files[0].stat().st_size > 0

    assert_no_owned_core_process()
    assert state.exp_creates == 0


@pytest.mark.parametrize(
    "cloud_kwargs",
    [
        pytest.param({"server_status": 502, "house_status": 502}, id="waiting_for_health_recovery"),
        pytest.param(
            {"server_status": 200, "house_status": 200, "login_status": 500},
            id="retrying_cloud_attach",
        ),
        pytest.param({"server_status": 400, "house_status": 400}, id="login_4xx_enters_recovery"),
    ],
)
def test_online_finish_abandons_pending_cloud_recovery(
    tmp_path: Path, monkeypatch, cloud_kwargs, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """训练结束时仍处于云端恢复中状态：无论卡在探针还是接入重试，finish 都应放弃并保留本地数据。"""
    if py_client.exists():
        py_client.reset()
    warnings: list[str] = []
    errors: list[str] = []
    monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))
    monkeypatch.setattr(console, "error", lambda *args, **kwargs: errors.append(" ".join(map(str, args))))

    with start_mock_cloud(**cloud_kwargs) as cloud:
        state = cloud.state
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="abandon-unrecovered",
            settings=_base_settings(cloud.url, tmp_path / "logs"),
        )
        run.log({"loss": 0.5}, step=1)
        started = time.monotonic()
        run.finish()
        assert time.monotonic() - started < 3.0, "finish must not wait for cloud recovery"

        assert run._cloud_state == CLOUD_STATE_FAILED
        assert any("saved locally" in message for message in errors)
        assert any("swanlab sync" in message for message in warnings)
        run_files = list(Path(run.dir).glob("run-*.swanlab"))
        assert run_files and run_files[0].stat().st_size > 0

        # 放弃之后后端恢复，也不应再补建实验或上传；当前会话已经结束。
        with state.lock:
            state.server_status = 200
            state.house_status = 200
            state.login_status = 200

    assert_no_owned_core_process()
    assert state.exp_creates == 0
    assert state.stop_states == []


def test_online_skip_store_disabled_during_outage_recovery(
    tmp_path: Path, monkeypatch, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """skip_store=True 遇到恢复场景时应自动落盘并在云端恢复后补传媒体文件。"""
    if py_client.exists():
        py_client.reset()
    warnings: list[str] = []
    monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))

    artifact = tmp_path / "ckpt.txt"
    artifact.write_text("checkpoint-payload", encoding="utf-8")

    with start_mock_cloud(server_status=502, house_status=502) as cloud:
        state = cloud.state
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="skip-store-recover",
            settings=_base_settings(cloud.url, tmp_path / "logs", skip_store=True),
        )
        run.log({"acc": 0.9}, step=1)
        run.save(str(artifact), policy="now")
        assert list(run.dir.glob("run-*.swanlab")) != []
        with state.lock:
            state.server_status = 200
            state.house_status = 200
        _wait_for_cloud_attach(run)
        run.finish()

    assert_no_owned_core_process()
    assert any("skip_store" in w for w in warnings)
    assert state.exp_creates == 1
    assert state.uploaded_files >= 1
    assert state.stop_states == ["FINISHED"]


def test_explicit_offline_never_contacts_healthy_cloud(
    tmp_path: Path, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """显式 offline 模式即使后端健康也绝不访问云端。"""
    with start_mock_cloud(server_status=200, house_status=200) as cloud:
        state = cloud.state
        run = swanlab.init(
            mode="offline",
            project="strict-offline",
            settings=_base_settings(cloud.url, tmp_path / "logs"),
        )
        run.log({"loss": 0.5}, step=1)
        run.finish()

    assert_no_owned_core_process()
    assert state.total_http_requests == 0
    assert state.exp_creates == 0


def test_auth_401_degrades_offline_and_attach_three_401_reports_sync(
    tmp_path: Path, monkeypatch, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """init 直遇 401 时按策略降级 offline（raise 时抛错）；先 502 后连续 3 次 401 时提示 swanlab sync。"""
    if py_client.exists():
        py_client.reset()

    warnings: list[str] = []
    errors: list[str] = []
    monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))
    monkeypatch.setattr(console, "error", lambda *args, **kwargs: errors.append(" ".join(map(str, args))))

    # 子场景 1a：init 直接遇 401，默认降级为 offline 继续记录并在 finish 打印原因与 sync 提示。
    with start_mock_cloud(server_status=200, login_status=401) as cloud1:
        state1 = cloud1.state
        run1 = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="auth-fallback",
            settings=_base_settings(cloud1.url, tmp_path / "logs1"),
        )
        assert run1.mode == "offline"
        run1.log({"loss": 0.4}, step=1)
        run1.finish()
    assert state1.exp_creates == 0
    assert any("Authentication with SwanLab online service failed" in msg for msg in warnings)
    assert any("Authentication with SwanLab online service failed" in msg for msg in errors)
    assert_no_owned_core_process()

    # 子场景 1b：显式配置 on_online_error="raise" 时，401 立即抛 AuthenticationError。
    if py_client.exists():
        py_client.reset()
    with start_mock_cloud(server_status=200, login_status=401) as cloud1b:
        state1b = cloud1b.state
        with pytest.raises(AuthenticationError):
            swanlab.init(
                mode="online",
                on_online_error="raise",
                project="auth-raise",
                settings=_base_settings(cloud1b.url, tmp_path / "logs1b"),
            )
    assert state1b.exp_creates == 0
    assert_no_owned_core_process()

    # 子场景 2：init 时 502 进入恢复，随后健康探测 200 但认证持续 401 达 3 次，转为永久失败并提示 sync。
    if py_client.exists():
        py_client.reset()
    warnings.clear()
    errors.clear()

    with start_mock_cloud(server_status=502, house_status=502) as cloud2:
        state2 = cloud2.state
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="auth-perm-fail",
            settings=_base_settings(cloud2.url, tmp_path / "logs2"),
        )
        with state2.lock:
            state2.server_status = 200
            state2.house_status = 200
            state2.login_status = 401

        # verify 返回 401 后还会尝试 Cookie 登录，等 Core 处理完最后一次登录失败再结束 Run。
        deadline = time.monotonic() + 8.0
        while time.monotonic() < deadline:
            run._sync_cloud_status()
            if run._cloud_state == CLOUD_STATE_FAILED:
                break
            time.sleep(0.05)
        assert run._cloud_state == CLOUD_STATE_FAILED
        assert state2.auth_verify_calls >= 3
        assert state2.exp_creates == 0

        run.log({"loss": 0.3}, step=1)
        run.finish()
        with pytest.raises(ValueError, match="login status 401") as exc_info:
            _ = run.path
        assert "probe_status=401" in str(exc_info.value)

    assert_no_owned_core_process()
    assert any("swanlab sync" in msg for msg in warnings)
    assert errors != []


def test_resume_without_local_file_falls_back_to_offline(
    tmp_path: Path, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """resume='allow' 但目录无既有本地 run 文件时退回 offline，不进入在线恢复等待。"""
    if py_client.exists():
        py_client.reset()
    with start_mock_cloud(server_status=502, house_status=502) as cloud:
        state = cloud.state
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            resume="allow",
            id="missing-local-run",
            project="resume-no-file",
            settings=_base_settings(cloud.url, tmp_path / "logs"),
        )
        assert run.mode == "offline"
        with state.lock:
            state.server_status = 200
            state.house_status = 200
        run.log({"loss": 0.2}, step=1)
        run.finish()

    assert_no_owned_core_process()
    assert state.exp_creates == 0


def _seed_unfinished_run(
    log_dir: Path, url: Optional[str] = None, *, steps: tuple[int, ...] = (1, 2, 3)
) -> tuple[str, Path]:
    """模拟训练中断，保留指定步数的本地实验。"""
    seed_run = swanlab.init(
        mode="online" if url else "offline",
        project="resume-recover",
        settings=_base_settings(url, log_dir)
        if url
        else Settings.model_validate({"log_dir": str(log_dir), "probe": {"monitor": False}}),
    )
    if url:
        assert seed_run.path == f"/@alice/resume-recover/{seed_run.id}"
    run_dir = Path(seed_run.dir)
    for step in steps:
        swanlab.log({"loss": float(step)}, step=step)
    # 排空前端消费线程并中止 Core，不写 finish 记录。
    seed_run._abort_init()
    return seed_run.id, run_dir


@pytest.mark.parametrize("policy", ["offline", "disabled", "raise"])
def test_duplicate_cloud_summary_obeys_startup_policy(
    tmp_path, require_core_binary, start_mock_cloud, assert_no_owned_core_process, policy
):
    """云端摘要重复定义同一指标是服务端响应错误，本地没有记录时按用户策略处理。"""
    with start_mock_cloud(
        existing_cuids={"existing": "existing"},
        summary={"scalar": [{"key": "loss", "step": 1}, {"key": "loss", "step": 2}]},
    ) as cloud:

        def start():
            return swanlab.init(
                mode="online",
                project="resume-recover",
                resume="allow",
                id="existing",
                on_online_error=policy,
                settings=_base_settings(cloud.url, tmp_path / "logs"),
            )

        if policy == "raise":
            with pytest.raises(RuntimeError, match="metric already defined"):
                start()
        else:
            with start() as run:
                assert run.mode == policy
                run.log({"loss": 1.0})

        assert cloud.state.scalar_steps == []
    assert_no_owned_core_process()


@pytest.mark.parametrize(
    "scenario", ["normal", "invalid_timestamp", "cloud_ahead", "outage", "kind_conflict", "error_body"]
)
def test_existing_run_resume_respects_cloud_steps(
    tmp_path, require_core_binary, start_mock_cloud, assert_no_owned_core_process, scenario
):
    """正常续跑采用云端水位。断网时沿用本地工作区和步数，历史无法核实时只能写入本地。"""
    log_dir = tmp_path / "logs"
    if scenario in {"outage", "kind_conflict", "error_body"}:
        # 模拟已在线建档的进程崩溃。重启请求不显式指定 workspace。
        with start_mock_cloud() as seed:
            run_id, run_dir = _seed_unfinished_run(log_dir, seed.url)
        if py_client.exists():
            py_client.reset()
        set_global_settings(Settings())
    else:
        run_id, run_dir = _seed_unfinished_run(log_dir)
    run_file = run_dir / f"run-{run_id}.swanlab"
    initial_size = run_file.stat().st_size
    outage = scenario in {"cloud_ahead", "outage"}
    with start_mock_cloud(
        server_status=502 if outage else 200,
        existing_cuids={run_id: run_id},
        summary={"scalar": [{"key": "loss", "step": 3 if scenario == "outage" else 100}]},
    ) as cloud:
        state = cloud.state
        if scenario == "invalid_timestamp":
            state.experiment_created_at = "invalid-timestamp"
        elif scenario == "kind_conflict":
            state.summary = {"media": [{"key": "loss", "step": 1}]}
        elif scenario == "error_body":
            state.summary = {"code": "server_error", "message": "summary unavailable"}
        with swanlab.init(
            mode="online",
            on_online_error="offline",
            resume="allow",
            id=run_id,
            project="resume-recover",
            settings=_base_settings(cloud.url, log_dir, extra={"run": {"dir": run_dir.name}}),
        ) as run:
            run.log({"loss": 4.0})
            if outage:
                assert not run._path
                with state.lock:
                    state.server_status = 200
            if scenario == "outage":
                _wait_for_cloud_attach(run)
                assert run.path == f"/@alice/resume-recover/{run_id}"
            elif scenario == "normal":
                assert run.path.endswith("/" + run_id)
            else:
                _wait_for_cloud_resolution(run)
                assert run._cloud_state == CLOUD_STATE_FAILED
                assert not run._path
        if scenario in {"normal", "outage"}:
            assert max(state.scalar_steps) == (101 if scenario == "normal" else 4)
            assert state.stop_states == ["FINISHED"]
        else:
            assert state.scalar_steps == []
            assert not state.stop_states
            assert run_file.stat().st_size > initial_size
    assert_no_owned_core_process()


@pytest.mark.parametrize("restart_offline", [False, True], ids=["online", "background-recovery"])
@pytest.mark.parametrize(
    "steps, cloud_step, pending_step, conflict",
    [
        ((1, 2, 3), 4, 4, "cloud step 4 exceeds local step 3"),
        ((1, 3), 3, 2, "pending step 2 overlaps cloud history through step 3"),
    ],
    ids=["cloud-ahead", "sparse-overlap"],
)
def test_resume_conflict_survives_restart(
    tmp_path,
    require_core_binary,
    start_mock_cloud,
    assert_no_owned_core_process,
    restart_offline,
    steps,
    cloud_step,
    pending_step,
    conflict,
):
    """重启后仍按首次断网前的逐列水位拒绝冲突，禁止把断网写入当成已核验的历史。"""
    log_dir = tmp_path / "logs"
    run_id, run_dir = _seed_unfinished_run(log_dir, steps=steps)
    with start_mock_cloud(
        server_status=502,
        existing_cuids={run_id: run_id},
        summary={"scalar": [{"key": "loss", "step": cloud_step}]},
    ) as cloud:
        state = cloud.state

        def resume():
            return swanlab.init(
                mode="online",
                on_online_error="offline",
                resume="allow",
                id=run_id,
                project="resume-recover",
                settings=_base_settings(cloud.url, log_dir, extra={"run": {"dir": run_dir.name}}),
            )

        interrupted = resume()
        try:
            assert not interrupted._path
            interrupted.log({"loss": float(pending_step)}, step=pending_step, flush=True)
            with state.lock:
                state.server_status = 200
            _wait_for_cloud_resolution(interrupted)
            assert interrupted._cloud_state == CLOUD_STATE_FAILED
            assert conflict in (interrupted._cloud_error or "")
            assert not interrupted._path
        finally:
            interrupted._abort_init()

        assert state.scalar_steps == []
        if restart_offline:
            with state.lock:
                state.server_status = 502
        with resume() as restarted:
            if restart_offline:
                assert not restarted._path
                with state.lock:
                    state.server_status = 200
            _wait_for_cloud_resolution(restarted)
            restarted.log({"loss": 5.0}, step=5)

        assert state.scalar_steps == []
        assert state.series_keys == []
        assert state.uploaded_files == 0
        assert state.stop_states == []
        assert restarted._cloud_state == CLOUD_STATE_FAILED
        assert not restarted._path
        assert conflict in (restarted._cloud_error or "")
    assert_no_owned_core_process()
    with closing(DataStoreReader()) as reader:
        reader.open(run_dir / f"run-{run_id}.swanlab")
        records = (Record.FromString(data) for data in reader)
        local_steps = [r.scalar.step for r in records if r.HasField("scalar") and r.scalar.key == "loss"]
        assert local_steps == [*steps, pending_step, 5]


def test_resume_with_existing_local_run_recovers_online_and_disables_probes(
    tmp_path: Path, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """已有未完成本地记录且后端暂不可达时，以 resume 恢复在线并在恢复后禁用探针采集。"""
    if py_client.exists():
        py_client.reset()

    log_dir = tmp_path / "logs"
    run_id, run_dir = _seed_unfinished_run(log_dir)

    with start_mock_cloud(server_status=502, house_status=502) as cloud:
        state = cloud.state
        resumed = swanlab.init(
            mode="online",
            on_online_error="offline",
            resume="allow",
            id=run_id,
            project="resume-recover",
            settings=_base_settings(
                cloud.url,
                log_dir,
                enable_probes=True,
                extra={"run": {"dir": run_dir.name}},
            ),
        )
        assert resumed.mode == "online"
        # 既有本地未完成记录在启动恢复时 new_experiment=False，应禁用重复硬件探针
        assert resumed._ctx.config.settings.probe.hardware is False
        assert resumed._ctx.config.settings.probe.monitor is False

        with state.lock:
            state.server_status = 200
            state.house_status = 200
        _wait_for_cloud_attach(resumed)
        resumed.log({"loss": 4.0}, step=4)
        resumed.finish()

    assert_no_owned_core_process()
    assert state.exp_creates == 1
    assert sorted(state.scalar_steps) == [1, 2, 3, 4]
    assert state.stop_states == ["FINISHED"]


def test_explicit_login_outage_then_init_recovers_online(
    tmp_path: Path, require_core_binary, start_mock_cloud, assert_no_owned_core_process
):
    """先调用 swanlab.login() 且端口拒绝连接，不阻塞脚本；随后 init 进入后台恢复并在后端上线后完成补传。"""
    if py_client.exists():
        py_client.reset()

    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe_sock:
        probe_sock.bind(("127.0.0.1", 0))
        free_port = int(probe_sock.getsockname()[1])
    target_url = f"http://127.0.0.1:{free_port}"

    cloud = None
    try:
        # 1. 目标服务未监听，显式 swanlab.login() 不抛错，返回 False 并保留目标凭证/地址
        logged_in = swanlab.login(api_key="test-api-key", host=target_url, relogin=True, timeout=1)
        assert logged_in is False

        # 2. init 在未连接状态下启动 Go Core 并进入后台恢复（直接沿用 login 写入全局配置的凭证与 host）
        run = swanlab.init(
            mode="online",
            on_online_error="offline",
            project="booter-recover",
            log_dir=str(tmp_path / "logs"),
            settings=Settings.model_validate(
                {
                    "probe": {
                        "hardware": False,
                        "requirements": False,
                        "conda": False,
                        "git": False,
                        "swanlab": False,
                        "monitor": False,
                    },
                    "core": {
                        "health_probe_interval": 0.2,
                        "health_probe_timeout": 0.5,
                        "health_degrade_threshold": 1,
                        "health_recover_threshold": 1,
                    },
                }
            ),
        )
        assert run.mode == "online"
        run.log({"loss": 0.5}, step=1)

        # 3. 后端恢复上线，等待 Go Core 完成附着与补传
        cloud = start_mock_cloud(server_status=200, house_status=200, port=free_port)
        state = cloud.state
        _wait_for_cloud_attach(run)
        run.log({"loss": 0.2}, step=2)
        run.finish()

        assert state.exp_creates == 1
        assert sorted(state.scalar_steps) == [1, 2]
        assert state.stop_states == ["FINISHED"]
        assert run.path == f"/@alice/booter-recover/{run.id}"
        assert run.url == f"{target_url}/@alice/booter-recover/runs/{run.id}"
    finally:
        if cloud is not None:
            cloud.close()
        if py_client.exists():
            py_client.reset()
        set_global_settings(Settings())

    assert_no_owned_core_process()
