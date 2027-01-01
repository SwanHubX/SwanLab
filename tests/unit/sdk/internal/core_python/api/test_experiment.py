from datetime import datetime, timezone
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from google.protobuf.timestamp_pb2 import Timestamp

from swanlab.exceptions import ApiError
from swanlab.proto.swanlab.run.v1.run_pb2 import RUN_STATE_ABORTED, RUN_STATE_FINISHED
from swanlab.sdk.internal.core_python.api import experiment as experiment_api
from swanlab.sdk.typings.run import ResumeType


def _created_at() -> Timestamp:
    ts = Timestamp()
    ts.FromDatetime(datetime(2024, 8, 1))
    return ts


def _post_resp(data: dict, status_code: int) -> SimpleNamespace:
    return SimpleNamespace(data=data, raw=SimpleNamespace(status_code=status_code))


def _experiment_data(**extra) -> dict:
    data = {"cuid": "experiment-id", "slug": "run-id", "name": "test-run"}
    data.update(extra)
    return data


def _call_create_or_resume(retries=None, *, resume: ResumeType = "allow"):
    return experiment_api.create_or_resume_experiment(
        "alice",
        "demo",
        name="test-run",
        resume=resume,
        run_id="experiment-id" if resume == "must" else None,
        color="#abcdef",
        description=None,
        job_type=None,
        group=None,
        tags=None,
        created_at=_created_at(),
        retries=retries,
    )


def test_create_new_experiment_reports_current_created_at(monkeypatch):
    # createdAt 上报的是指标开始上报的时刻（当前时间），而非本地记录的创建时间
    post = MagicMock(return_value=_post_resp(_experiment_data(), 201))
    get = MagicMock()
    monkeypatch.setattr(experiment_api.client, "post", post)
    monkeypatch.setattr(experiment_api.client, "get", get)

    before = datetime.now(timezone.utc)
    experiment, is_new = _call_create_or_resume()

    assert is_new is True
    assert post.call_args.args[0] == "/project/alice/demo/experiment"
    reported_created_at = post.call_args.args[1]["createdAt"]
    assert reported_created_at != "2024-08-01T00:00:00Z"
    # 新建实验直接复用上报的 createdAt，不做额外请求
    get.assert_not_called()
    assert experiment["createdAt"] == reported_created_at
    parsed = datetime.fromisoformat(reported_created_at.replace("Z", "+00:00"))
    assert before <= parsed <= datetime.now(timezone.utc)


def test_resume_skips_get_when_post_response_contains_created_at(monkeypatch):
    # 后端已按 SwanLab-Server#1090 在 POST 响应中携带 createdAt
    post = MagicMock(return_value=_post_resp(_experiment_data(createdAt="2024-07-01T00:00:00Z"), 200))
    get = MagicMock()
    monkeypatch.setattr(experiment_api.client, "post", post)
    monkeypatch.setattr(experiment_api.client, "get", get)

    experiment, is_new = _call_create_or_resume()

    assert is_new is False
    assert experiment["createdAt"] == "2024-07-01T00:00:00Z"
    get.assert_not_called()


def test_resume_falls_back_to_get_when_created_at_missing(monkeypatch):
    # 旧后端 POST 响应未携带 createdAt，回退到 GET 获取
    post = MagicMock(return_value=_post_resp(_experiment_data(), 200))
    get = MagicMock(return_value=SimpleNamespace(data=_experiment_data(createdAt="2024-07-01T00:00:00Z")))
    monkeypatch.setattr(experiment_api.client, "post", post)
    monkeypatch.setattr(experiment_api.client, "get", get)

    experiment, is_new = _call_create_or_resume()

    assert is_new is False
    assert experiment["createdAt"] == "2024-07-01T00:00:00Z"
    get.assert_called_once_with("/project/alice/demo/runs/experiment-id", retries=None)


def test_resume_raises_when_get_also_missing_created_at(monkeypatch):
    post = MagicMock(return_value=_post_resp(_experiment_data(), 200))
    get = MagicMock(return_value=SimpleNamespace(data=_experiment_data()))
    monkeypatch.setattr(experiment_api.client, "post", post)
    monkeypatch.setattr(experiment_api.client, "get", get)

    with pytest.raises(ApiError, match="upgrade your SwanLab deployment") as exc_info:
        _call_create_or_resume()
    assert exc_info.value.code == "invalid_experiment"

    get.assert_called_once_with("/project/alice/demo/runs/experiment-id", retries=None)


@pytest.mark.parametrize("data", ["<html>bad gateway</html>", [], None])
@pytest.mark.parametrize("stage", ["post", "detail", "must"])
def test_malformed_experiment_response_raises_api_error(monkeypatch, data, stage):
    post = MagicMock(return_value=_post_resp(data if stage == "post" else _experiment_data(), 200))
    get = MagicMock(return_value=SimpleNamespace(data=data))
    monkeypatch.setattr(experiment_api.client, "post", post)
    monkeypatch.setattr(experiment_api.client, "get", get)

    with pytest.raises(ApiError) as exc_info:
        _call_create_or_resume(resume="must" if stage == "must" else "allow")

    assert exc_info.value.code == "invalid_experiment"
    assert not exc_info.value.retryable
    if stage == "must":
        post.assert_not_called()
    elif stage == "post":
        get.assert_not_called()


@pytest.mark.parametrize("data", [{}, {"code": "not_found", "message": "no run"}, {"cuid": 42}, {"ok": True}])
def test_resume_must_rejects_invalid_lookup_before_post(monkeypatch, data):
    post = MagicMock()
    monkeypatch.setattr(experiment_api.client, "get", MagicMock(return_value=SimpleNamespace(data=data)))
    monkeypatch.setattr(experiment_api.client, "post", post)
    with pytest.raises(ApiError, match="existing experiment"):
        _call_create_or_resume(resume="must")
    post.assert_not_called()


@pytest.mark.parametrize(
    "lookup", [{"cuid": "experiment-id"}, {"name": "legacy"}, {"createdAt": "2024-07-01T00:00:00Z"}]
)
def test_resume_must_accepts_partial_lookup_but_rejects_creation(monkeypatch, lookup):
    monkeypatch.setattr(experiment_api.client, "get", MagicMock(return_value=SimpleNamespace(data=lookup)))
    data = _experiment_data(createdAt="2024-07-01T00:00:00Z")
    post = MagicMock(side_effect=[_post_resp(data, 200), _post_resp({}, 201)])
    monkeypatch.setattr(experiment_api.client, "post", post)
    assert _call_create_or_resume(resume="must") == (data, False)
    with pytest.raises(RuntimeError, match="resume=must"):
        _call_create_or_resume(resume="must")
    assert post.call_count == 2


def test_missing_experiment_cuid_does_not_request_detail(monkeypatch):
    get = MagicMock()
    monkeypatch.setattr(experiment_api.client, "post", MagicMock(return_value=_post_resp({"name": "test"}, 200)))
    monkeypatch.setattr(experiment_api.client, "get", get)

    with pytest.raises(ApiError, match="cuid"):
        _call_create_or_resume()

    get.assert_not_called()


def test_resume_must_not_found_keeps_server_api_error(monkeypatch):
    """resume=must 查不到实验时保留服务端 ApiError，由启动阶段决定降级而非中断训练。"""
    response = SimpleNamespace(status_code=404, reason="Not Found", url="https://api.test/runs/experiment-id")
    get = MagicMock(side_effect=ApiError(response, method="GET", code="not_found", message="not found"))
    monkeypatch.setattr(experiment_api.client, "get", get)

    with pytest.raises(ApiError) as exc_info:
        _call_create_or_resume(resume="must")

    assert exc_info.value.response.status_code == 404


def test_create_or_resume_experiment_forwards_retries(monkeypatch):
    """启动路径显式传入的重试次数应透传到实验请求。"""
    post = MagicMock(return_value=_post_resp(_experiment_data(), 201))
    monkeypatch.setattr(experiment_api.client, "post", post)

    _call_create_or_resume(retries=1)

    assert post.call_args.kwargs["retries"] == 1


def test_get_experiment_summary_forwards_retries(monkeypatch):
    get = MagicMock(return_value=SimpleNamespace(data={}))
    monkeypatch.setattr(experiment_api.client, "get", get)

    experiment_api.get_experiment_summary("project-id", "experiment-id", "2024-07-01T00:00:00Z", retries=1)

    assert get.call_args.kwargs["retries"] == 1


@pytest.mark.parametrize(
    "data",
    [
        "<html>bad gateway</html>",
        [],
        None,
        {"code": "server_error", "message": "summary unavailable"},
        {"media": {}},
        {"log": [{"step": "not a number"}]},
        {"log": [{"step": 0, "key": 42}]},
        {"log": [{"step": -1}]},
        {"log": [{"step": 1 << 63}]},
        {"histogram": [{"key": "hist"}]},
        {"scalar": [{"key": "loss", "step": -1}]},
        {"media": [{"key": "", "step": 0}]},
        {"scalar": [{"key": "loss", "step": (1 << 48) + 1}]},
        {"scalar": [{"key": None, "step": 1}]},
        {"scalar": [{"key": "loss", "step": 1}], "media": [{"key": "loss", "step": 2}]},
    ],
)
def test_invalid_experiment_summary_raises_api_error(monkeypatch, data):
    monkeypatch.setattr(experiment_api.client, "get", MagicMock(return_value=SimpleNamespace(data=data)))
    with pytest.raises(ApiError) as exc_info:
        experiment_api.get_experiment_summary("project-id", "experiment-id", "2024-07-01T00:00:00Z")
    assert exc_info.value.code == "invalid_summary"


@pytest.mark.parametrize(
    "data",
    [
        {},
        {"scalar": None},
        {"code": 0, "message": "ok", "scalar": []},
        {"log": [{"step": 0}], "media": None, "scalar": [{"key": "loss", "step": 1 << 48}]},
    ],
)
def test_legacy_experiment_summary_allows_missing_and_null_groups(monkeypatch, data):
    monkeypatch.setattr(experiment_api.client, "get", MagicMock(return_value=SimpleNamespace(data=data)))
    assert experiment_api.get_experiment_summary("project-id", "experiment-id", "2024-07-01T00:00:00Z") == data


def _stale_timestamp() -> Timestamp:
    ts = Timestamp()
    ts.FromDatetime(datetime(2024, 8, 1, tzinfo=timezone.utc))
    return ts


def _stop_experiment(monkeypatch) -> MagicMock:
    put = MagicMock()
    monkeypatch.setattr(experiment_api.client, "put", put)
    return put


def test_stop_experiment_reports_current_time_as_finished_at(monkeypatch):
    # finishedAt 上报的是指标结束上报的时刻（当前时间），而非本地记录的结束时间
    put = _stop_experiment(monkeypatch)
    before = datetime.now(timezone.utc)

    experiment_api.stop_experiment(
        "alice", "demo", "experiment-id", state=RUN_STATE_FINISHED, finished_at=_stale_timestamp()
    )

    body = put.call_args.args[1]
    assert body["state"] == "FINISHED"
    assert body["from"] == "sdk"
    finished_at = datetime.fromisoformat(body["finishedAt"].replace("Z", "+00:00"))
    assert finished_at != datetime(2024, 8, 1, tzinfo=timezone.utc)
    assert before <= finished_at <= datetime.now(timezone.utc)


def test_stop_experiment_maps_crashed_and_aborted_states(monkeypatch):
    put = _stop_experiment(monkeypatch)

    experiment_api.stop_experiment(
        "alice", "demo", "experiment-id", state=RUN_STATE_ABORTED, finished_at=_stale_timestamp()
    )

    assert put.call_args.args[1]["state"] == "ABORTED"
