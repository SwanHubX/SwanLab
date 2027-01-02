"""Evaluation CLI shares the API connection and standard JSON envelope."""

from types import SimpleNamespace
from unittest.mock import Mock

import orjson
import pytest
import requests
from click.testing import CliRunner

from swanlab.cli.api import api_cli
from swanlab.exceptions import ApiError

UID = "a" * 32
PATH = "team/demo/ 加法 "
BASE = "/projects/team/demo"


@pytest.fixture
def client(monkeypatch):
    client = Mock()
    factory = Mock(return_value=client)
    monkeypatch.setattr("swanlab.api.Client", factory)
    row = dict(
        evalId=UID,
        slug=" 加法 ",
        runId=None,
        step=None,
        metrics=["acc"],
        status="FINISHED",
        datasetName="test",
        datasetCuid="d",
        checkpointId=None,
    )
    sample = dict(evalId=UID, sampleId="q1", metric="acc", value=1, judged="correct")
    responses = {
        "evals/%20%E5%8A%A0%E6%B3%95%20": row,
        "evals": dict(page=1, size=20, total=1, list=[row]),
        f"evals/{UID}/summary": [],
        f"evals/{UID}/samples": dict(evalId=UID, size=1, total=1, list=[sample]),
        f"evals/{UID}/sample": sample,
        "datasets/d": dict(datasetCuid="d", datasetName="test"),
        "checkpoints/w": dict(checkpointId="w", name="model", runId="run", step=3),
        "lineage": dict(projectId="p", nodes=[], edges=[], returnedEvals=0, evalsTotal=0, truncated=False),
    }

    def get(path, **kwargs):
        assert path.startswith(BASE + "/")
        return SimpleNamespace(data=responses[path[len(BASE) + 1 :]])

    client.get.side_effect = get
    yield client
    factory.assert_called_once_with(api_key="test-key", base_url="https://private.invalid")
    assert all(call[0] == "get" for call in client.method_calls)


def invoke(args):
    return CliRunner().invoke(api_cli, [*args, "--host", "https://private.invalid", "--api-key", "test-key"])


@pytest.mark.parametrize(
    ("command", "endpoint", "expected"),
    [
        (["eval", "info", PATH], "evals/%20%E5%8A%A0%E6%B3%95%20", {"evalId": UID}),
        (
            ["eval", "list", "team/demo", "--standalone", "--status", "FINISHED", "--search", "abc"],
            "evals",
            {"total": 1},
        ),
        (["eval", "summary", PATH], f"evals/{UID}/summary", {}),
        (
            ["eval", "samples", PATH, "--metric", "acc", "--judged", "correct", "-s", "1"],
            f"evals/{UID}/samples",
            {"size": 1, "total": 1},
        ),
        (
            ["eval", "sample", PATH, "--sample-id", "q1", "--metric", "acc"],
            f"evals/{UID}/sample",
            {"sample_id": "q1", "value": 1},
        ),
        (["dataset", "info", "team/demo/d"], "datasets/d", {"datasetCuid": "d"}),
        (["checkpoint", "info", "team/demo/w"], "checkpoints/w", {"step": 3}),
        (["project", "lineage", "team/demo", "--limit", "50"], "lineage", {"nodes": []}),
    ],
)
def test_resource_queries(client, command, endpoint, expected):
    result = invoke(command)
    assert result.exit_code == 0, result.output
    response = orjson.loads(result.output)
    assert response["ok"] and not response["errmsg"]
    assert client.get.call_args.args[0] == f"{BASE}/{endpoint}"
    data = response["data"]
    assert all(data[key] == value for key, value in expected.items())
    params = client.get.call_args.kwargs["params"]
    if endpoint == "evals":
        assert params == dict(scope="project", standalone="true", status="FINISHED", q="abc", page=1, size=20)
    elif endpoint.endswith("samples"):
        assert params == dict(metric="acc", judged="correct", page=1, size=1)
        assert data["list"][0]["sample_id"] == "q1"
    elif endpoint.endswith("summary"):
        assert data == {}
    elif endpoint == "lineage":
        assert params == {"limit": 50}


def test_sample_error_is_saved_without_response_text(client, tmp_path):
    target = tmp_path / "err.json"
    response = requests.Response()
    response.status_code = 404
    response.url = "https://private.invalid/api"
    get_info = client.get.side_effect
    client.get.side_effect = [
        get_info(f"{BASE}/evals/%20%E5%8A%A0%E6%B3%95%20"),
        ApiError(response, method="GET", message="sensitive"),
    ]
    result = invoke(["eval", "sample", PATH, "--sample-id", "private", "--metric", "acc", "--save", str(target)])
    assert result.exit_code == 0 and "Request failed" in result.output
    saved = orjson.loads(target.read_bytes())
    assert not saved["ok"] and saved["data"] is None and "404" in saved["errmsg"]
    assert "sensitive" not in result.output + saved["errmsg"] and "private" not in saved["errmsg"]


def test_invalid_scope_is_rejected_before_read(client):
    result = invoke(["eval", "list", "team/demo", "--run-id", "abc", "--standalone"])
    assert result.exit_code == 0 and not orjson.loads(result.output)["ok"]
    client.get.assert_not_called()


@pytest.mark.parametrize("body", ["", {}, "<html>private</html>", [{}]])
def test_malformed_summary_is_not_an_empty_result(client, body):
    get_info = client.get.side_effect
    client.get.side_effect = [get_info(f"{BASE}/evals/%20%E5%8A%A0%E6%B3%95%20"), SimpleNamespace(data=body)]
    result = invoke(["eval", "summary", PATH])
    assert result.exit_code == 0 and "private" not in result.output
    assert not orjson.loads(result.output)["ok"]


def test_late_page_error_is_inside_response_envelope(client):
    first = client.get.side_effect(f"{BASE}/evals").data
    first["total"] = 21
    client.get.side_effect = [SimpleNamespace(data=first), requests.Timeout("private")]
    result = invoke(["eval", "list", "team/demo", "--all"])
    assert result.exit_code == 0 and "private" not in result.output
    assert not orjson.loads(result.output)["ok"]
