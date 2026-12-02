"""Source 公共对象、standalone log_source、run 接入与 Api.get_source 测试。"""

import threading
from types import SimpleNamespace
from typing import Any, Dict, List, Optional, cast

import pytest

from swanlab.api import Api
from swanlab.api.base import ApiClientContext, BaseEntity
from swanlab.exceptions import ApiError
from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.run import Run
from swanlab.sdk.source import Source, SourceVersion, log_source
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

    def get(self, url: str, **_kwargs: Any):
        self.calls.append({"url": url, "data": None})
        if self._error is not None:
            raise self._error
        return SimpleNamespace(data=self._data)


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


class TestStandaloneLogSource:
    def test_logs_without_run(self, monkeypatch):
        client = _FakeClient()
        monkeypatch.setattr(source_api, "_current_mode", lambda: "online")
        monkeypatch.setattr(source_api, "get_online_client", lambda: client)
        monkeypatch.setattr(source_api, "_standalone_scope", lambda _client: ("alice", "proj"))

        source = Source("imagenet", type="dataset", uri=["s3://a", "s3://b"], metadata={"split": "train"})
        version = log_source(source, aliases=["raw"])

        assert isinstance(version, SourceVersion)
        assert version.version == 0
        assert client.calls == [
            {
                "url": "/project/alice/proj/sources",
                "data": {
                    "name": "imagenet",
                    "type": "dataset",
                    "uris": ["s3://a", "s3://b"],
                    "aliases": ["raw"],
                    "metadata": {"split": "train"},
                },
            }
        ]

    def test_uses_username_after_login_before_init(self, monkeypatch):
        client = _FakeClient(username="alice")
        monkeypatch.setattr(source_api, "_current_mode", lambda: "online")
        monkeypatch.setattr(source_api.http, "exists", lambda: True)
        monkeypatch.setattr(source_api.http, "_get_client", lambda: client)
        monkeypatch.setattr(
            source_api,
            "create_settings",
            lambda: SimpleNamespace(
                project=SimpleNamespace(name="proj", workspace=None),
                api_key="key",
                api_host="http://test",
            ),
        )

        log_source(Source("imagenet", type="dataset", uri="s3://a"))

        assert client.calls[0]["url"] == "/project/alice/proj/sources"

    def test_uses_username_from_new_client_instance(self, monkeypatch):
        client = _FakeClient(username="bob")
        monkeypatch.setattr(source_api, "_current_mode", lambda: "online")
        monkeypatch.setattr(source_api.http, "exists", lambda: False)
        monkeypatch.setattr(source_api, "Client", lambda **_kwargs: client)
        monkeypatch.setattr(
            source_api,
            "create_settings",
            lambda: SimpleNamespace(
                project=SimpleNamespace(name="proj", workspace=None),
                api_key="key",
                api_host="http://test",
            ),
        )

        log_source(Source("imagenet", type="dataset", uri="s3://a"))

        assert client.calls[0]["url"] == "/project/bob/proj/sources"

    def test_scope_handles_module_client_username_callable(self, monkeypatch):
        monkeypatch.setattr(source_api.http, "username", lambda: "carol")
        monkeypatch.setattr(
            source_api,
            "create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace=None)),
        )

        username, project = source_api._standalone_scope(cast(Any, source_api.http))

        assert username == "carol"
        assert project == "proj"

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_non_online_warns_without_request(self, monkeypatch, mode):
        called = []
        warnings: List[str] = []
        monkeypatch.setattr(source_api, "_current_mode", lambda: mode)
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        result = log_source(Source("imagenet", type="dataset", uri="s3://a"))

        assert result is None
        assert called == []
        assert any("online mode" in warning for warning in warnings)

    def test_rejects_non_source_object(self, monkeypatch):
        called = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        with pytest.raises(TypeError, match="swanlab.Source"):
            log_source(cast(Any, "imagenet"))
        assert called == []

    def test_rejects_string_aliases(self, monkeypatch):
        called = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        with pytest.raises(TypeError, match="not a single string"):
            log_source(Source("imagenet", type="dataset", uri="s3://a"), aliases=cast(Any, "raw"))
        assert called == []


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

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_non_online_warns_without_request(self, monkeypatch, mode):
        called = []
        warnings: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        run = _make_run(mode=mode)
        assert run.log_source(Source("imagenet", type="dataset", uri="s3://a")) is None
        assert called == []
        assert any("online mode" in warning for warning in warnings)


class TestRunUseSource:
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
        called = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))

        run = _make_run()
        with pytest.raises(ValueError, match="name:alias"):
            run.use_source(ref)
        assert called == []

    def test_vn_is_passed_through_unchanged(self):
        assert source_api.parse_source_ref("imagenet:v3") == ("imagenet", "v3")

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_non_online_warns_without_request(self, monkeypatch, mode):
        called = []
        warnings: List[str] = []
        monkeypatch.setattr(source_api, "get_online_client", lambda: called.append("client"))
        monkeypatch.setattr(
            source_api.console,
            "warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        run = _make_run(mode=mode)
        assert run.use_source("imagenet:latest") is None
        assert called == []
        assert any("online mode" in warning for warning in warnings)


class TestApiGetSource:
    def test_fetches_version_from_default_project(self, monkeypatch):
        client = _FakeClient(_version_payload(version=4, aliases=["latest"]))
        ctx = ApiClientContext(
            client=cast(Any, client),
            web_host="https://swanlab.cn",
            api_host="https://api.swanlab.cn",
            username="alice",
            name="Alice",
        )
        api = Api.__new__(Api)
        BaseEntity.__init__(api, ctx)
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace=None)),
        )

        version = api.get_source("imagenet:latest", type="dataset")

        assert version.version == 4
        assert version.uris() == ["s3://bucket/imagenet/train"]
        assert client.calls == [{"url": "/project/alice/proj/sources/imagenet/versions/latest", "data": None}]

    def test_workspace_setting_overrides_username(self, monkeypatch):
        client = _FakeClient()
        ctx = ApiClientContext(
            client=cast(Any, client),
            web_host="https://swanlab.cn",
            api_host="https://api.swanlab.cn",
            username="alice",
            name="Alice",
        )
        api = Api.__new__(Api)
        BaseEntity.__init__(api, ctx)
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace="team")),
        )

        api.get_source("imagenet:v1")

        assert client.calls == [{"url": "/project/team/proj/sources/imagenet/versions/v1", "data": None}]

    def test_type_mismatch_raises(self, monkeypatch):
        client = _FakeClient(_version_payload())
        ctx = ApiClientContext(
            client=cast(Any, client),
            web_host="https://swanlab.cn",
            api_host="https://api.swanlab.cn",
            username="alice",
            name="Alice",
        )
        api = Api.__new__(Api)
        BaseEntity.__init__(api, ctx)
        monkeypatch.setattr(
            "swanlab.api.create_settings",
            lambda: SimpleNamespace(project=SimpleNamespace(name="proj", workspace=None)),
        )

        with pytest.raises(ValueError, match="type"):
            api.get_source("imagenet:latest", type="model")

    @pytest.mark.parametrize("ref", ["imagenet", "imagenet:", "imagenet: ", ":latest"])
    def test_rejects_invalid_reference(self, ref):
        api = Api.__new__(Api)
        with pytest.raises(ValueError, match="name:alias"):
            api.get_source(ref)


def test_top_level_source_symbols_are_runtime_types():
    import swanlab

    source: swanlab.Source = swanlab.Source("imagenet", type="dataset", uri="s3://a")
    entity_source: Source = source
    assert entity_source is source

    version: swanlab.SourceVersion = swanlab.SourceVersion(_version_payload())
    entity_version: SourceVersion = version
    assert entity_version is version
    assert callable(swanlab.log_source)
