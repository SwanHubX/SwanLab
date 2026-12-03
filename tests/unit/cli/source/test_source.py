"""Source CLI 参数、项目作用域与 JSON 输出测试。"""

from typing import Any, Dict, List, Optional

import orjson
import pytest
from click.testing import CliRunner

from swanlab.api.typings.common import ApiResponseType
from swanlab.cli.api import helper
from swanlab.cli.source import source_cli
from swanlab.exceptions import ApiError
from swanlab.sdk.source import SourceVersion
from swanlab.sdk.source.api import parse_source_ref


def _version_payload(version: int = 0) -> Dict[str, Any]:
    return {
        "source": {"name": "imagenet", "type": "dataset"},
        "version": {
            "version": version,
            "uris": ["s3://a", "s3://b"],
            "metadata": {"split": "train"},
            "contentHash": "hash-0",
        },
        "aliases": [{"name": "raw", "version": version}],
    }


class _FakeApi:
    def __init__(self, **kwargs: Any):
        self.init_kwargs = kwargs
        self.log_call: Optional[Dict[str, Any]] = None
        self.list_call: Optional[Dict[str, Any]] = None
        self.get_call: Optional[Dict[str, Any]] = None
        self.error: Optional[BaseException] = None
        self.log_error: Optional[BaseException] = None

    def log_source(self, source: Any, aliases: Optional[List[str]] = None):
        self.log_call = {"source": source, "aliases": aliases}
        if self.log_error is not None:
            raise self.log_error
        return SourceVersion(_version_payload())

    def list_sources(self, **kwargs: Any):
        self.list_call = kwargs
        return {
            "total": 1,
            "sources": [
                {
                    "name": "imagenet",
                    "type": "dataset",
                    "latestVersion": 0,
                    "versionCount": 1,
                    "aliases": [{"name": "raw"}],
                }
            ],
        }

    def get_source(self, ref: str, type: Optional[str] = None):
        parse_source_ref(ref)
        self.get_call = {"ref": ref, "type": type}
        if self.error is not None:
            raise self.error
        return SourceVersion(_version_payload(version=2))


@pytest.fixture
def fake_api(monkeypatch):
    api = _FakeApi()

    def factory(**kwargs: Any):
        api.init_kwargs = kwargs
        return api

    monkeypatch.setattr(helper, "Api", factory)
    return api


def _json(output: str) -> Dict[str, Any]:
    return orjson.loads(output.encode())


def test_source_help_lists_log_list_get():
    result = CliRunner().invoke(source_cli, ["--help"])

    assert result.exit_code == 0
    assert "log" in result.output
    assert "list" in result.output
    assert "get" in result.output


def test_log_passes_project_workspace_and_source_fields(fake_api):
    result = CliRunner().invoke(
        source_cli,
        [
            "log",
            "imagenet",
            "--type",
            "dataset",
            "--uri",
            "s3://a",
            "--uri",
            "s3://b",
            "--metadata",
            '{"split": "train"}',
            "--alias",
            "raw",
            "--project",
            "my-project",
            "--workspace",
            "my-name",
            "--json",
        ],
    )

    assert result.exit_code == 0, result.output
    assert fake_api.init_kwargs["project"] == "my-project"
    assert fake_api.init_kwargs["workspace"] == "my-name"
    assert fake_api.log_call is not None
    source = fake_api.log_call["source"]
    assert source.name == "imagenet"
    assert source.type == "dataset"
    assert source.uris == ["s3://a", "s3://b"]
    assert source.metadata == {"split": "train"}
    assert fake_api.log_call["aliases"] == ["raw"]

    payload = _json(result.output)
    assert payload["ok"] is True
    assert payload["data"]["version"] == 0
    assert payload["data"]["uris"] == ["s3://a", "s3://b"]


def test_list_passes_filters_and_project(fake_api):
    result = CliRunner().invoke(
        source_cli,
        [
            "list",
            "--type",
            "dataset",
            "--search",
            "imag",
            "--page",
            "2",
            "--size",
            "50",
            "--project",
            "my-project",
            "--workspace",
            "my-name",
            "--json",
        ],
    )

    assert result.exit_code == 0, result.output
    assert fake_api.init_kwargs["project"] == "my-project"
    assert fake_api.init_kwargs["workspace"] == "my-name"
    assert fake_api.list_call == {"type": "dataset", "search": "imag", "page": 2, "size": 50}
    payload = _json(result.output)
    assert payload["ok"] is True
    assert payload["data"]["total"] == 1


def test_get_reads_explicit_ref_and_type(fake_api):
    result = CliRunner().invoke(
        source_cli,
        ["get", "imagenet:raw", "--type", "dataset", "--project", "my-project", "--json"],
    )

    assert result.exit_code == 0, result.output
    assert fake_api.init_kwargs["project"] == "my-project"
    assert fake_api.get_call == {"ref": "imagenet:raw", "type": "dataset"}
    payload = _json(result.output)
    assert payload["ok"] is True
    assert payload["data"]["version"] == 2
    assert payload["data"]["aliases"] == ["raw"]


def test_get_missing_source_exits_non_zero(fake_api):
    response = type("Response", (), {"status_code": 404, "url": "http://test/sources/imagenet"})()
    fake_api.error = ApiError(response, method="GET", code="Not_Found", message="source not found")

    result = CliRunner().invoke(source_cli, ["get", "imagenet:raw", "--project", "my-project"])

    assert result.exit_code == 1
    assert "source not found" in result.output


def test_invalid_metadata_exits_non_zero(fake_api):
    result = CliRunner().invoke(
        source_cli,
        ["log", "imagenet", "--type", "dataset", "--uri", "s3://a", "--metadata", "not-json"],
    )

    assert result.exit_code == 2
    assert "metadata must be a JSON object" in result.output


def test_source_commands_use_api_command_envelope(fake_api):
    """--json 输出必须能直接解析为 ApiResponseType 信封。"""
    result = CliRunner().invoke(source_cli, ["list", "--project", "p", "--json"])

    assert result.exit_code == 0
    payload = _json(result.output)
    assert set(payload) == {"ok", "errmsg", "data"}
    assert isinstance(payload["ok"], bool)
    assert ApiResponseType(ok=True).json()["errmsg"] == ""


def test_log_default_output_is_human_readable(fake_api):
    result = CliRunner().invoke(
        source_cli,
        ["log", "imagenet", "--type", "dataset", "--uri", "s3://a"],
    )

    assert result.exit_code == 0, result.output
    assert result.output.strip() == "registered imagenet:v0"
    assert '"ok"' not in result.output


def test_list_default_output_is_human_readable(fake_api):
    result = CliRunner().invoke(source_cli, ["list", "--project", "p"])

    assert result.exit_code == 0, result.output
    lines = result.output.strip().splitlines()
    assert lines[0].split() == ["NAME", "TYPE", "LATEST", "VERSIONS", "ALIASES"]
    assert lines[1].split() == ["imagenet", "dataset", "v0", "1", "raw"]
    assert '"ok"' not in result.output


def test_get_default_output_is_human_readable(fake_api):
    result = CliRunner().invoke(source_cli, ["get", "imagenet:raw", "--project", "p"])

    assert result.exit_code == 0, result.output
    assert "imagenet:v2" in result.output
    assert "type: dataset" in result.output
    assert "s3://a" in result.output
    assert "s3://b" in result.output
    assert 'metadata: {"split":"train"}' in result.output
    assert '"ok"' not in result.output


@pytest.mark.parametrize("status", [403, 409])
def test_log_api_errors_exit_non_zero_without_traceback(fake_api, status):
    response = type("Response", (), {"status_code": status, "url": "http://test/sources"})()
    fake_api.log_error = ApiError(response, method="POST", code="Conflict", message=f"http {status}")

    result = CliRunner().invoke(
        source_cli,
        ["log", "imagenet", "--type", "dataset", "--uri", "s3://a"],
    )

    assert result.exit_code == 1
    assert "Error:" in result.output
    assert f"http {status}" in result.output
    assert "Traceback" not in result.output


def test_invalid_source_name_exits_non_zero(fake_api):
    result = CliRunner().invoke(
        source_cli,
        ["log", "bad/name", "--type", "dataset", "--uri", "s3://a"],
    )

    assert result.exit_code == 1
    assert "Source name" in result.output
    assert "Traceback" not in result.output


def test_invalid_source_ref_exits_non_zero(fake_api):
    result = CliRunner().invoke(source_cli, ["get", "imagenet", "--project", "p"])

    assert result.exit_code == 1
    assert "name:alias" in result.output
    assert "Traceback" not in result.output
