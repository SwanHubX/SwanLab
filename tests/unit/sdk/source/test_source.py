"""Source 公共对象、四个入口、Api.get_source 与 CLI 底层接口测试。"""

import threading
from types import SimpleNamespace
from typing import Any, Dict, List, Optional, cast
from unittest.mock import MagicMock

import pytest

import swanlab
from swanlab.api import Api
from swanlab.api.base import ApiClientContext, BaseEntity
from swanlab.exceptions import ApiError
from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.pkg import scope as scope_mod
from swanlab.sdk.internal.run import Run, clear_run, set_run
from swanlab.sdk.source import Source, SourceVersion
from swanlab.sdk.source import api as source_api


def _version_payload(
    *,
    version: int = 0,
    uris: Optional[List[str]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    aliases: Optional[List[str]] = None,
) -> Dict[str, Any]:
    return {
        "source": {"id": 1, "name": "imagenet", "type": "dataset"},
        "version": {
            "version": version,
            "uris": uris or ["s3://bucket/imagenet/train"],
            "metadata": metadata if metadata is not None else {"split": "train"},
            "contentHash": "hash-0",
            "createdAt": "2026-12-02T00:00:00Z",
        },
        "aliases": [{"name": name, "version": version} for name in aliases or ["latest"]],
    }


def _make_run(*, mode: str = "online", path: Optional[str] = "/alice/proj/exp-slug"):
    run = Run.__new__(Run)
    settings = SimpleNamespace(mode=mode, web_host="https://swanlab.cn")
    ctx = SimpleNamespace(config=SimpleNamespace(settings=settings))
    run._ctx = cast(Any, ctx)
    run._path = path
    run._state = "running"
    run._init_pid = fork.current_pid()
    run._api_lock = threading.RLock()
    return run


class _FakeClient:
    def __init__(
        self,
        data: Optional[Dict[str, Any]] = None,
        error: Optional[BaseException] = None,
        username: str = "alice",
    ):
        self.calls: List[Dict[str, Any]] = []
        self.username = username
        self._data = data or _version_payload()
        self._error = error

    def post(self, url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
        self.calls.append({"url": url, "data": data})
        if self._error is not None:
            raise self._error
        return SimpleNamespace(data=self._data)

    def get(self, url: str, params: Optional[Dict[str, Any]] = None, **_kwargs: Any):
        self.calls.append({"url": url, "params": params})
        if self._error is not None:
            raise self._error
        return SimpleNamespace(data=self._data)


def _api_with_client(client: Any) -> Api:
    ctx = ApiClientContext(
        client=cast(Any, client),
        web_host="https://swanlab.cn",
        api_host="https://api.swanlab.cn",
        username="alice",
        name="Alice",
    )
    api = Api.__new__(Api)
    BaseEntity.__init__(api, ctx)
    return api


class TestSourceEntity:
    def test_single_uri_is_normalized_to_list(self):
        source = Source("imagenet", type="dataset", uri=" s3://bucket/train ")
        assert source.uris == ["s3://bucket/train"]
        assert source.metadata is None

    def test_uri_list_and_metadata_are_copied(self):
        metadata = {"split": "train"}
        source = Source("imagenet", type="dataset", uri=["s3://a", "s3://b"], metadata=metadata)
        metadata["split"] = "changed"

        assert source.uris == ["s3://a", "s3://b"]
        assert source.metadata == {"split": "train"}

    @pytest.mark.parametrize(
        "uri",
        [[], [""], ["s3://a", ""], [1], ["s3://a", None], 123, None, ("s3://a",)],
    )
    def test_invalid_uri_rejected(self, uri):
        with pytest.raises(ValueError, match="uri"):
            Source("imagenet", type="dataset", uri=uri)

    def test_too_many_uris_rejected(self):
        with pytest.raises(ValueError, match="512"):
            Source("imagenet", type="dataset", uri=[f"s3://{i}" for i in range(513)])

    def test_max_uris_accepted(self):
        source = Source("imagenet", type="dataset", uri=[f"s3://{i}" for i in range(512)])
        assert len(source.uris) == 512

    @pytest.mark.parametrize("name", ["", " ", "imagenet/train", ".imagenet", "a" * 129])
    def test_invalid_name_rejected(self, name):
        with pytest.raises(ValueError, match="Source name"):
            Source(name, type="dataset", uri="s3://a")

    @pytest.mark.parametrize("type_", ["", "dataset/train", ".dataset", "a" * 65])
    def test_invalid_type_rejected(self, type_):
        with pytest.raises(ValueError, match="Source type"):
            Source("imagenet", type=type_, uri="s3://a")

    def test_version_parses_nested_response(self):
        version = SourceVersion(_version_payload(version=2, aliases=["raw", "latest"]))

        assert version.name == "imagenet"
        assert version.type == "dataset"
        assert version.version == 2
        assert version.uris() == ["s3://bucket/imagenet/train"]
        assert version.metadata == {"split": "train"}
        assert version.aliases == ["raw", "latest"]
        assert version.content_hash == "hash-0"
        assert version.created_at == "2026-12-02T00:00:00Z"

    def test_version_parses_flat_response_and_string_aliases(self):
        version = SourceVersion(
            {
                "name": "imagenet",
                "type": "dataset",
                "version": 1,
                "uris": ["s3://a"],
                "metadata": {"split": "val"},
                "aliases": ["best"],
            }
        )

        assert version.name == "imagenet"
        assert version.type == "dataset"
        assert version.version == 1
        assert version.uris() == ["s3://a"]
        assert version.aliases == ["best"]

    def test_metadata_and_aliases_are_read_only_copies(self):
        version = SourceVersion(_version_payload(version=0, aliases=["raw"]))
        metadata = version.metadata
        aliases = version.aliases
        assert metadata is not None
        metadata["split"] = "changed"
        aliases.append("other")

        assert version.metadata == {"split": "train"}
        assert version.aliases == ["raw"]

    def test_version_json_is_machine_readable(self):
        payload = SourceVersion(_version_payload(version=2, aliases=["raw"])).json()

        assert payload["name"] == "imagenet"
        assert payload["type"] == "dataset"
        assert payload["version"] == 2
        assert payload["uris"] == ["s3://bucket/imagenet/train"]
        assert payload["metadata"] == {"split": "train"}
        assert payload["aliases"] == ["raw"]


class TestFourEntryPoints:
    def test_module_log_source_equals_run_method(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)
        run = _make_run()
        source = Source("imagenet", type="dataset", uri="s3://a")

        set_run(run)
        try:
            module_version = swanlab.log_source(source, aliases=["raw"])
            run_version = run.log_source(source, aliases=["raw"])
        finally:
            clear_run()

        assert module_version is not None and run_version is not None
        assert len(client.calls) == 2
        assert client.calls[0] == client.calls[1]

    def test_module_use_source_object_equals_run_method(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)
        run = _make_run()
        source = Source("imagenet", type="dataset", uri="s3://a", metadata={"split": "train"})

        set_run(run)
        try:
            module_version = swanlab.use_source(source, aliases=["best"])
            run_version = run.use_source(source, aliases=["best"])
        finally:
            clear_run()

        assert module_version is not None and run_version is not None
        assert len(client.calls) == 2
        assert client.calls[0] == client.calls[1]

    def test_module_use_source_ref_equals_run_method(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)
        run = _make_run()

        set_run(run)
        try:
            module_version = swanlab.use_source("imagenet:latest", type="dataset")
            run_version = run.use_source("imagenet:latest", type="dataset")
        finally:
            clear_run()

        assert module_version is not None and run_version is not None
        assert len(client.calls) == 2
        assert client.calls[0] == client.calls[1]


class TestNoRunOrNonOnline:
    def test_no_run_warns_without_request(self, monkeypatch):
        called: List[str] = []
        warnings: List[str] = []
        clear_run()
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        source = Source("imagenet", type="dataset", uri="s3://a")
        assert swanlab.log_source(source) is None
        assert swanlab.use_source(source) is None
        assert swanlab.use_source("imagenet:latest") is None
        assert called == []
        assert any("requires an active Run" in warning for warning in warnings)

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_run_non_online_warns_without_request(self, monkeypatch, mode):
        called: List[str] = []
        warnings: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        run = _make_run(mode=mode)
        source = Source("imagenet", type="dataset", uri="s3://a")
        assert run.log_source(source) is None
        assert run.use_source(source) is None
        assert run.use_source("imagenet:latest") is None
        assert called == []
        assert any("online mode" in warning for warning in warnings)


class TestRunLogSource:
    def test_writes_expid_and_output_version(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run()
        source = Source("imagenet", type="dataset", uri="s3://a", metadata={"split": "train"})
        version = run.log_source(source, aliases=["best"])

        assert isinstance(version, SourceVersion)
        assert client.calls == [
            {
                "url": "/project/alice/proj/sources",
                "data": {
                    "name": "imagenet",
                    "type": "dataset",
                    "uris": ["s3://a"],
                    "aliases": ["best"],
                    "expid": "exp-slug",
                    "metadata": {"split": "train"},
                },
            }
        ]

    def test_cuid_path_still_resolves_expid(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run(path="/alice/proj/zpmwv0fyqbgv0l12vdpzn")
        run.log_source(Source("imagenet", type="dataset", uri="s3://a"))

        assert client.calls[0]["data"]["expid"] == "zpmwv0fyqbgv0l12vdpzn"

    def test_repeated_logs_are_sent_every_time(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run()
        source = Source("imagenet", type="dataset", uri="s3://a")
        run.log_source(source)
        run.log_source(source)

        assert len(client.calls) == 2
        assert client.calls[0]["data"] == client.calls[1]["data"]
        assert "clientKey" not in client.calls[0]["data"]

    def test_rejects_non_source_object(self, monkeypatch):
        called: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        run = _make_run()
        with pytest.raises(TypeError, match="swanlab.Source"):
            run.log_source(cast(Any, "imagenet"))
        assert called == []


class TestRunUseSource:
    def test_source_object_upserts_and_writes_input(self, monkeypatch):
        client = _FakeClient(_version_payload(version=3, aliases=["best"]))
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run()
        source = Source("imagenet", type="dataset", uri=["s3://a", "s3://b"], metadata={"split": "train"})
        version = run.use_source(source, aliases=["best"])

        assert version is not None and version.version == 3
        assert client.calls == [
            {
                "url": "/project/alice/proj/sources/imagenet/use",
                "data": {
                    "expid": "exp-slug",
                    "type": "dataset",
                    "uris": ["s3://a", "s3://b"],
                    "aliases": ["best"],
                    "metadata": {"split": "train"},
                },
            }
        ]
        assert "version" not in client.calls[0]["data"]
        assert "name" not in client.calls[0]["data"]

    @pytest.mark.parametrize(
        ("ref", "expected_version"), [("imagenet:latest", "latest"), ("imagenet:v3", "v3"), ("imagenet:3", "3")]
    )
    def test_alias_vn_and_number_versions(self, monkeypatch, ref, expected_version):
        client = _FakeClient(_version_payload(version=3, aliases=[expected_version]))
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run()
        version = run.use_source(ref, type="dataset")

        assert version is not None
        assert version.version == 3
        assert client.calls == [
            {
                "url": "/project/alice/proj/sources/imagenet/use",
                "data": {"expid": "exp-slug", "version": expected_version, "type": "dataset"},
            }
        ]

    def test_missing_source_returns_none_with_warning(self, monkeypatch):
        response = SimpleNamespace(status_code=404, url="http://test/sources/imagenet")
        client = _FakeClient(error=ApiError(response, method="POST", code="Not_Found", message="not found"))
        warnings: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        run = _make_run()
        assert run.use_source("imagenet:latest", type="dataset") is None
        assert any("not found" in warning for warning in warnings)

    def test_other_api_errors_propagate(self, monkeypatch):
        response = SimpleNamespace(status_code=409, url="http://test/sources/imagenet")
        client = _FakeClient(error=ApiError(response, method="POST", code="Conflict", message="conflict"))
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)

        run = _make_run()
        with pytest.raises(ApiError) as exc_info:
            run.use_source("imagenet:latest", type="dataset")
        assert exc_info.value.code == "Conflict"

    @pytest.mark.parametrize("ref", ["imagenet", "imagenet:", "imagenet: ", ":latest"])
    def test_rejects_invalid_reference(self, monkeypatch, ref):
        called: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        run = _make_run()
        with pytest.raises(ValueError, match="name:alias"):
            run.use_source(ref)
        assert called == []

    def test_string_ref_rejects_aliases(self, monkeypatch):
        called: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        run = _make_run()
        with pytest.raises(TypeError, match="aliases are only supported"):
            run.use_source("imagenet:latest", aliases=["best"])
        assert called == []

    def test_source_type_mismatch_raises(self, monkeypatch):
        called: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        run = _make_run()
        with pytest.raises(ValueError, match="type"):
            run.use_source(Source("imagenet", type="dataset", uri="s3://a"), type="model")
        assert called == []

    def test_vn_is_passed_through_unchanged(self):
        assert source_api.parse_source_ref("imagenet:v3") == ("imagenet", "v3")


class TestApiSource:
    def test_fetches_version_from_default_project(self, monkeypatch):
        client = _FakeClient(_version_payload(version=4, aliases=["latest"]))
        api = _api_with_client(client)
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace=None)),
        )

        version = api.get_source("imagenet:latest", type="dataset")

        assert version.version == 4
        assert version.uris() == ["s3://bucket/imagenet/train"]
        assert client.calls == [{"url": "/project/alice/proj/sources/imagenet/versions/latest", "params": None}]

    def test_explicit_project_and_workspace_override_settings(self, monkeypatch):
        client = _FakeClient()
        api = _api_with_client(client)
        api._project = "explicit-project"
        api._workspace = "explicit-workspace"
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace="team")),
        )

        api.get_source("imagenet:v1")

        assert client.calls == [
            {"url": "/project/explicit-workspace/explicit-project/sources/imagenet/versions/v1", "params": None}
        ]

    def test_constructor_stores_project_and_workspace(self, monkeypatch):
        def fake_client(api_key, base_url):
            scope_mod.set_context("login_resp", {"userInfo": {"username": "alice"}})
            return MagicMock()

        monkeypatch.setattr("swanlab.api.Client", fake_client)
        monkeypatch.setattr(
            Api,
            "_resolve_credentials",
            staticmethod(lambda api_key, host: ("key", "https://api.test", "https://web.test")),
        )

        api = Api(project="p", workspace="w")

        assert api._project == "p"
        assert api._workspace == "w"

    def test_type_mismatch_raises(self, monkeypatch):
        client = _FakeClient(_version_payload())
        api = _api_with_client(client)
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace=None)),
        )

        with pytest.raises(ValueError, match="type"):
            api.get_source("imagenet:latest", type="model")

    def test_api_log_source_uses_explicit_project(self, monkeypatch):
        client = _FakeClient()
        api = _api_with_client(client)
        api._project = "p"
        api._workspace = "w"

        api.log_source(Source("imagenet", type="dataset", uri="s3://a"), aliases=["raw"])

        assert client.calls == [
            {
                "url": "/project/w/p/sources",
                "data": {
                    "name": "imagenet",
                    "type": "dataset",
                    "uris": ["s3://a"],
                    "aliases": ["raw"],
                },
            }
        ]

    def test_api_list_sources_uses_explicit_project(self):
        client = _FakeClient({"total": 1, "sources": [{"name": "imagenet", "type": "dataset"}]})
        api = _api_with_client(client)
        api._project = "p"
        api._workspace = "w"

        data = api.list_sources(type="dataset", search="imag", page=2, size=50)

        assert data["total"] == 1
        assert client.calls == [
            {
                "url": "/project/w/p/sources",
                "params": {"page": 2, "size": 50, "type": "dataset", "search": "imag"},
            }
        ]

    @pytest.mark.parametrize("ref", ["imagenet", "imagenet:", "imagenet: ", ":latest"])
    def test_rejects_invalid_reference(self, ref):
        api = Api.__new__(Api)
        with pytest.raises(ValueError, match="name:alias"):
            api.get_source(ref)


def test_top_level_source_symbols_are_runtime_types():
    source: swanlab.Source = swanlab.Source("imagenet", type="dataset", uri="s3://a")
    entity_source: Source = source
    assert entity_source is source

    version: swanlab.SourceVersion = swanlab.SourceVersion(_version_payload())
    entity_version: SourceVersion = version
    assert entity_version is version
    assert callable(swanlab.log_source)
    assert callable(swanlab.use_source)
