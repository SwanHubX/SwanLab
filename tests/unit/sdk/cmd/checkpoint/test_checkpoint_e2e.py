"""
@author: Zirui Cai
@file: test_checkpoint_e2e.py
@time: 2026/11/25
@description: swanlab.checkpoint() 端到端测试
"""

import json
from typing import cast

import pytest
import responses as responses_lib

from swanlab.sdk.cmd.checkpoint import checkpoint
from swanlab.sdk.cmd.init import init
from swanlab.sdk.cmd.login import login_cli
from swanlab.sdk.cmd.merge_settings import merge_settings
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.run import get_run, has_run
from swanlab.sdk.internal.settings import create_settings

# ============================================================
# 常量
# ============================================================

API_HOST = "https://api.fake.swanlab.cn"
WEB_HOST = "https://test.swanlab.cn"
USERNAME = "test-user"
PROJECT = "test-project"
RUN_ID = "test-run-id"
EXPERIMENT_CUID = "test-experiment-cuid"
API_KEY = "test-api-key"
CHECKPOINT_CUID = "test-checkpoint-cuid"
URI = "s3://my-bucket/run-a/checkpoint-1000"
CHECKPOINT_PATH = f"/api/checkpoint/{USERNAME}/{PROJECT}/create"


# ============================================================
# 响应体工厂
# ============================================================


def make_login_resp(**overrides) -> dict:
    return {
        "sid": "mock-sid",
        "expiredAt": "2099-12-31T23:59:59.000Z",
        "userInfo": {"username": USERNAME, "name": "Test User"},
        **overrides,
    }


def make_project_detail_resp(**overrides) -> dict:
    return {
        "cuid": "test-project-cuid",
        "name": PROJECT,
        "version": 1,
        "group": {"username": USERNAME},
        "username": USERNAME,
        "path": f"/{USERNAME}/{PROJECT}",
        "visibility": "PRIVATE",
        "_count": {"experiments": 0, "contributors": 1, "collaborators": 0, "clones": 0},
        **overrides,
    }


def make_experiment_resp(**overrides) -> dict:
    return {"cuid": EXPERIMENT_CUID, "slug": RUN_ID, "name": "test-experiment", **overrides}


def make_ok_resp(**overrides) -> dict:
    return {"message": "ok", **overrides}


# ============================================================
# HTTP Mock Fixtures
# ============================================================


@pytest.fixture
def rsps():
    with responses_lib.RequestsMock() as r:
        yield r
        if has_run():
            get_run().finish()


@pytest.fixture
def mock_online_settings():
    merge_settings({"api_key": API_KEY, "api_host": API_HOST, "web_host": WEB_HOST, "probe": {"monitor": False}})


@pytest.fixture
def mock_login_api(rsps):
    rsps.add(responses_lib.POST, f"{API_HOST}/api/login/api_key", json=make_login_resp(), status=200)
    return rsps


@pytest.fixture
def mock_project_get_api(rsps):
    rsps.add(
        responses_lib.GET,
        f"{API_HOST}/api/project/{USERNAME}/{PROJECT}",
        json=make_project_detail_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_experiment_create_api(rsps):
    rsps.add(
        responses_lib.POST,
        f"{API_HOST}/api/project/{USERNAME}/{PROJECT}/experiment",
        json=make_experiment_resp(),
        status=201,
    )
    return rsps


@pytest.fixture
def mock_experiment_stop_api(rsps):
    rsps.add(
        responses_lib.PUT,
        f"{API_HOST}/api/project/{USERNAME}/{PROJECT}/runs/{EXPERIMENT_CUID}/state",
        json=make_ok_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_profile_api(rsps):
    rsps.add(
        responses_lib.PUT,
        f"{API_HOST}/api/project/{USERNAME}/{PROJECT}/runs/{EXPERIMENT_CUID}/profile",
        json=make_ok_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_columns_api(rsps):
    rsps.add(
        responses_lib.POST,
        f"{API_HOST}/api/projects/{USERNAME}/{PROJECT}/series",
        json=make_ok_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_metrics_api(rsps):
    rsps.add(
        responses_lib.POST,
        f"{API_HOST}/api/house/metrics",
        json=make_ok_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_heartbeat_api(rsps):
    rsps.add(
        responses_lib.POST,
        f"{API_HOST}/api/house/experiments/{EXPERIMENT_CUID}/heartbeat",
        json=make_ok_resp(),
        status=200,
    )
    return rsps


@pytest.fixture
def mock_checkpoint_api(rsps):
    rsps.add(
        responses_lib.POST,
        f"{API_HOST}{CHECKPOINT_PATH}",
        json={"cuid": CHECKPOINT_CUID},
        status=201,
    )
    return rsps


@pytest.fixture
def logged_in_client(mock_login_api, mock_online_settings):
    login_cli(api_key=API_KEY, host=create_settings().api_host)
    yield


@pytest.fixture
def mock_online_init_apis(
    logged_in_client,
    mock_project_get_api,
    mock_experiment_create_api,
    mock_experiment_stop_api,
    mock_profile_api,
    mock_metrics_api,
    mock_heartbeat_api,
):
    pass


@pytest.fixture
def mock_online_checkpoint_apis(mock_online_init_apis, mock_checkpoint_api):
    pass


@pytest.fixture
def mock_online_checkpoint_apis_with_log(mock_online_init_apis, mock_columns_api, mock_checkpoint_api):
    """含 run.log() 的测试用：同时注册 series 端点"""
    pass


# ============================================================
# 非 online 模式：直接用 mode= 参数，不需要任何 HTTP mock
# ============================================================


class TestCheckpointNonOnlineMode:
    def test_disabled_returns_none_and_warns(self, monkeypatch):
        """disabled 模式：warning + 返回 None"""
        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        with init(mode="disabled"):
            result = checkpoint(uri=URI)
        assert result is None
        assert any("online mode" in w for w in warnings)

    def test_local_returns_none_and_warns(self, monkeypatch):
        """local 模式：warning + 返回 None"""
        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        with init(mode="local"):
            result = checkpoint(uri=URI)
        assert result is None
        assert any("online mode" in w for w in warnings)

    def test_offline_returns_none(self):
        """offline 模式：返回 None"""
        with init(mode="offline"):
            assert checkpoint(uri=URI) is None

    def test_no_run_no_client_returns_none(self, monkeypatch):
        """无活跃 run 且无 client：返回 None"""
        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        result = checkpoint(uri=URI)
        assert result is None
        assert any("run" in w for w in warnings)

    def test_does_not_raise_in_any_non_online_mode(self):
        """任何非 online 场景下不抛出异常"""
        with init(mode="disabled"):
            try:
                checkpoint(uri=URI, step=None, tags=["best"], metadata={"lr": 0.01})
            except Exception as e:
                pytest.fail(f"checkpoint() raised: {e}")


# ============================================================
# 独立使用：无活跃 run，显式传入 api_key 和 run_id
# ============================================================


class TestCheckpointStandalone:
    def test_standalone_with_api_key(self, mock_online_settings, mock_checkpoint_api, rsps):
        """无活跃 run 时，凭 api_key + run_id + username + project 直接登记"""
        assert (
            checkpoint(
                uri=URI,
                api_key=API_KEY,
                run_id=EXPERIMENT_CUID,
                username=USERNAME,
                project=PROJECT,
            )
            == CHECKPOINT_CUID
        )

        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        assert len(calls) == 1
        assert calls[0].request.headers["Authorization"] == f"ApiKey {API_KEY}"
        body = json.loads(cast(bytes, calls[0].request.body))
        assert body["experimentId"] == EXPERIMENT_CUID
        assert "step" not in body

    def test_standalone_without_project_warns(self, monkeypatch):
        """无活跃 run 且缺 username/project：返回 None 并告警"""
        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        assert checkpoint(uri=URI, api_key=API_KEY, run_id=EXPERIMENT_CUID) is None
        assert any("username" in w and "project" in w for w in warnings)

    def test_standalone_without_run_id_warns(self, monkeypatch):
        """无活跃 run 且未传 run_id：返回 None 并告警"""
        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        assert checkpoint(uri=URI, api_key=API_KEY) is None
        assert any("run_id" in w for w in warnings)

    def test_standalone_without_api_key_warns(self, monkeypatch):
        """无活跃 run 且无可用 api_key：返回 None 并告警"""
        import swanlab.sdk.cmd.checkpoint as checkpoint_module

        warnings = []
        monkeypatch.setattr(console, "warning", lambda *a, **kw: warnings.append(str(a)))
        monkeypatch.setattr(
            checkpoint_module,
            "create_settings",
            lambda: type("S", (), {"api_key": None, "api_host": API_HOST})(),
        )
        assert checkpoint(uri=URI, run_id=EXPERIMENT_CUID, username=USERNAME, project=PROJECT) is None
        assert any("api_key" in w for w in warnings)

    def test_explicit_api_host_overrides_settings(self, mock_online_settings, rsps):
        """显式传入 api_host 时优先使用，不被 settings / client 覆盖"""
        other_host = "https://other.api.host"
        rsps.add(
            responses_lib.POST,
            f"{other_host}{CHECKPOINT_PATH}",
            json={"cuid": CHECKPOINT_CUID},
            status=201,
        )
        assert (
            checkpoint(
                uri=URI,
                api_key=API_KEY,
                api_host=other_host,
                run_id=EXPERIMENT_CUID,
                username=USERNAME,
                project=PROJECT,
            )
            == CHECKPOINT_CUID
        )
        assert any(c.request.url == f"{other_host}{CHECKPOINT_PATH}" for c in rsps.calls)


# ============================================================
# Online 模式
# ============================================================


class TestCheckpointOnlineMode:
    def test_returns_cuid_on_success(self, mock_online_checkpoint_apis):
        """同步模式下正常登记返回平台分配的 cuid"""
        init(mode="online", project=PROJECT)
        assert checkpoint(uri=URI, mode="sync") == CHECKPOINT_CUID

    def test_payload_contains_run_id_and_uri(self, mock_online_checkpoint_apis, rsps):
        """请求 body 包含 experimentId（取自 run.id）和 uri"""
        run = init(mode="online", project=PROJECT)
        checkpoint(uri=URI, name="best", step=1000, mode="sync")

        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        assert len(calls) == 1
        assert calls[0].request.headers["Authorization"] == f"ApiKey {API_KEY}"
        body = json.loads(cast(bytes, calls[0].request.body))
        assert body["experimentId"] == run.id
        assert body["uri"] == URI
        assert body["name"] == "best"
        assert body["step"] == 1000

    def test_metadata_and_tags_forwarded(self, mock_online_checkpoint_apis, rsps):
        """metadata 和 tags 正确传递"""
        init(mode="online", project=PROJECT)
        checkpoint(uri=URI, metadata={"optimizer": "AdamW"}, tags=["best", "ready"], mode="sync")

        body = json.loads(
            cast(bytes, [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)][0].request.body)
        )
        assert body["metadata"] == {"optimizer": "AdamW"}
        assert body["tags"] == ["best", "ready"]

    def test_uses_client_credentials_when_client_exists(self, mock_online_checkpoint_apis, rsps, monkeypatch):
        """存在 client 时，key 与 host 直接取自 client，而不是 settings"""
        import swanlab.sdk.cmd.checkpoint as checkpoint_module

        monkeypatch.setattr(
            checkpoint_module,
            "create_settings",
            lambda: type("S", (), {"api_key": "settings-key", "api_host": "https://wrong.host"})(),
        )
        init(mode="online", project=PROJECT)
        assert checkpoint(uri=URI, mode="sync") == CHECKPOINT_CUID

        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        assert len(calls) == 1
        assert calls[0].request.headers["Authorization"] == f"ApiKey {API_KEY}"

    def test_server_error_returns_none(self, mock_online_init_apis, rsps):
        """后端 4xx 返回 None，不抛异常"""
        rsps.add(
            responses_lib.POST,
            f"{API_HOST}{CHECKPOINT_PATH}",
            json={"message": "bad request"},
            status=400,
        )
        init(mode="online", project=PROJECT)
        assert checkpoint(uri=URI, mode="sync") is None

    def test_falls_back_to_sync_when_submit_fails(self, mock_online_checkpoint_apis, rsps, monkeypatch):
        """异步提交失败（如线程池已关闭）时退化为同步，仍能拿到 cuid"""
        run = init(mode="online", project=PROJECT)

        def boom(*args, **kwargs):
            raise RuntimeError("pool is shut down")

        monkeypatch.setattr(run, "submit_background", boom)
        assert checkpoint(uri=URI) == CHECKPOINT_CUID

        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        assert len(calls) == 1

    def test_async_default_submits_and_finish_waits(self, mock_online_checkpoint_apis_with_log, rsps):
        """默认异步：立即返回空字符串，finish() 等待请求完成"""
        run = init(mode="online", project=PROJECT)
        run.log({"loss": 0.5})  # step 0
        assert checkpoint(uri=URI, name="best") == ""

        run.finish()

        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        assert len(calls) == 1
        body = json.loads(cast(bytes, calls[0].request.body))
        assert body["name"] == "best"
        assert body["step"] == 0


# ============================================================
# Step 解析
# ============================================================


class TestCheckpointStepResolution:
    def _get_checkpoint_body(self, rsps) -> dict:
        calls = [c for c in rsps.calls if c.request.url.endswith(CHECKPOINT_PATH)]
        return json.loads(cast(bytes, calls[0].request.body))

    def test_auto_step_from_active_run(self, mock_online_checkpoint_apis_with_log, rsps):
        """未传 step：从 active run 的 global_step 取"""
        run = init(mode="online", project=PROJECT)
        run.log({"loss": 0.5})  # step 0
        run.log({"loss": 0.4})  # step 1
        checkpoint(uri=URI, mode="sync")
        assert self._get_checkpoint_body(rsps)["step"] == 1

    def test_explicit_step_overrides_auto(self, mock_online_checkpoint_apis_with_log, rsps):
        """显式传 step 时使用传入值"""
        run = init(mode="online", project=PROJECT)
        run.log({"loss": 0.5})
        checkpoint(uri=URI, step=500, mode="sync")
        assert self._get_checkpoint_body(rsps)["step"] == 500

    def test_explicit_none_step_falls_back_to_global_step(self, mock_online_checkpoint_apis_with_log, rsps):
        """step=None 等同于未传：取 active run 的 global_step"""
        run = init(mode="online", project=PROJECT)
        run.log({"loss": 0.5})  # step 0
        run.log({"loss": 0.4})  # step 1
        checkpoint(uri=URI, step=None, mode="sync")
        assert self._get_checkpoint_body(rsps)["step"] == 1

    def test_no_log_step_is_none(self, mock_online_checkpoint_apis, rsps):
        """run 从未 log（global_step=-1）时 step 为 null"""
        init(mode="online", project=PROJECT)
        checkpoint(uri=URI, mode="sync")
        assert self._get_checkpoint_body(rsps).get("step") is None
