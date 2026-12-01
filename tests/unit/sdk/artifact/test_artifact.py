"""Artifact 公共对象与 run 接入测试。"""

import threading
import uuid
from types import SimpleNamespace
from typing import Any, Dict, List, Optional, cast

import pytest

from swanlab.exceptions import ApiError
from swanlab.sdk.artifact import Artifact, ArtifactVersion
from swanlab.sdk.artifact.api import resolve_run_expid
from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.internal.run import Run


def _make_run(
    *, mode: str = "online", path: str = "/alice/proj/exp-slug", workspace: str = "alice", project: str = "proj"
):
    run = Run.__new__(Run)
    settings = SimpleNamespace(
        mode=mode,
        project=SimpleNamespace(workspace=workspace, name=project),
    )
    ctx = SimpleNamespace(config=SimpleNamespace(settings=settings))
    run._ctx = cast(Any, ctx)
    run._path = path
    run._state = "running"
    run._init_pid = fork.current_pid()
    run._api_lock = threading.RLock()
    return run


def _version_payload(*, version: int = 0, files: Optional[List[Dict[str, Any]]] = None) -> Dict[str, Any]:
    return {
        "artifact": {"id": 1, "name": "imagenet", "type": "dataset"},
        "version": {"version": version, "metadata": {"source": "s3"}, "clientKey": "key-1"},
        "aliases": [{"name": "latest", "version": version}],
        "files": files or [],
        "replayed": False,
    }


class TestArtifactEntity:
    def test_add_reference_defaults_path_to_uri(self):
        artifact = Artifact("imagenet", "dataset", metadata={"source": "s3"})
        ref = artifact.add_reference("s3://bucket/imagenet/train")

        assert ref.path is None
        assert ref.resolved_path == "s3://bucket/imagenet/train"
        assert artifact.to_files_payload() == [
            {
                "path": "s3://bucket/imagenet/train",
                "type": "EXTERNAL",
                "uri": "s3://bucket/imagenet/train",
                "isPrefix": False,
            }
        ]

    def test_add_reference_keeps_optional_fields(self):
        artifact = Artifact("imagenet", "dataset")
        artifact.add_reference(
            "s3://bucket/imagenet/train",
            path="train",
            size=1024,
            digest="sha256:abc",
            etag="etag-v0",
            is_prefix=True,
        )

        assert artifact.references()[0].size == 1024
        assert artifact.to_files_payload() == [
            {
                "path": "train",
                "type": "EXTERNAL",
                "uri": "s3://bucket/imagenet/train",
                "size": 1024,
                "digest": "sha256:abc",
                "etag": "etag-v0",
                "isPrefix": True,
            }
        ]

    def test_empty_name_or_uri_rejected(self):
        with pytest.raises(ValueError):
            Artifact("", "dataset")
        artifact = Artifact("imagenet", "dataset")
        with pytest.raises(ValueError):
            artifact.add_reference("")

    @pytest.mark.parametrize("name", ["imagenet/train", ".imagenet", "imagenet train", "a" * 129])
    def test_invalid_name_rejected(self, name):
        with pytest.raises(ValueError, match="Artifact name"):
            Artifact(name, "dataset")

    @pytest.mark.parametrize("type", ["dataset/train", ".dataset", "dataset train", "a" * 65])
    def test_invalid_type_rejected(self, type):
        with pytest.raises(ValueError, match="Artifact type"):
            Artifact("imagenet", type)

    def test_version_references_from_response(self):
        version = ArtifactVersion(
            _version_payload(
                version=2,
                files=[
                    {
                        "path": "train",
                        "type": "EXTERNAL",
                        "uri": "s3://bucket/imagenet/train",
                        "size": 2048,
                        "digest": "sha256:abc",
                        "etag": "etag-v1",
                        "isPrefix": False,
                    }
                ],
            )
        )

        assert version.name == "imagenet"
        assert version.type == "dataset"
        assert version.version == 2
        assert version.aliases == ["latest"]
        assert version.metadata == {"source": "s3"}
        refs = version.references()
        assert len(refs) == 1
        assert (refs[0].path, refs[0].uri, refs[0].size, refs[0].digest) == (
            "train",
            "s3://bucket/imagenet/train",
            2048,
            "sha256:abc",
        )


class TestResolveRunExpid:
    def test_uses_path_last_segment_for_slug(self):
        assert resolve_run_expid("/alice/proj/my-run") == "my-run"

    def test_uses_path_last_segment_for_cuid(self):
        assert resolve_run_expid("/alice/proj/zpmwv0fyqbgv0l12vdpzn") == "zpmwv0fyqbgv0l12vdpzn"

    def test_rejects_empty_path(self):
        with pytest.raises(ValueError):
            resolve_run_expid("/")


class TestRunLogArtifact:
    def test_log_payload_and_returned_version(self, monkeypatch):
        calls: List[Dict[str, Any]] = []

        def fake_post(url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
            calls.append({"url": url, "data": data})
            return SimpleNamespace(data=_version_payload(version=0))

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run()
        artifact = Artifact("imagenet", "dataset", metadata={"source": "s3"})
        artifact.add_reference("s3://bucket/imagenet/train", path="train", size=1024, digest="sha256:abc")
        version = run.log_artifact(artifact, aliases=["raw"])

        assert isinstance(version, ArtifactVersion)
        assert version.version == 0
        assert len(calls) == 1
        assert calls[0]["url"] == "/project/alice/proj/artifacts"
        payload = calls[0]["data"]
        assert payload["name"] == "imagenet"
        assert payload["type"] == "dataset"
        assert payload["expid"] == "exp-slug"
        assert payload["metadata"] == {"source": "s3"}
        assert payload["aliases"] == ["raw"]
        assert payload["files"] == [
            {
                "path": "train",
                "type": "EXTERNAL",
                "uri": "s3://bucket/imagenet/train",
                "size": 1024,
                "digest": "sha256:abc",
                "isPrefix": False,
            }
        ]
        uuid.UUID(payload["clientKey"])

    def test_each_log_generates_new_client_key(self, monkeypatch):
        calls: List[Dict[str, Any]] = []

        def fake_post(_url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
            calls.append(cast(Dict[str, Any], data))
            return SimpleNamespace(data=_version_payload(version=len(calls) - 1))

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run()
        artifact = Artifact("imagenet", "dataset")
        first = run.log_artifact(artifact)
        second = run.log_artifact(artifact)

        assert first is not None and second is not None
        assert first.version == 0
        assert second.version == 1
        assert calls[0]["clientKey"] != calls[1]["clientKey"]
        assert first.client_key == "key-1"

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_non_online_mode_warns_without_request(self, monkeypatch, mode):
        used = []

        def fake_post(*args: Any, **kwargs: Any):
            used.append((args, kwargs))
            raise AssertionError("no request should be sent")

        warnings: List[str] = []
        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)
        monkeypatch.setattr(
            "swanlab.sdk.internal.run.console.warning",
            lambda *args, **kwargs: warnings.append(" ".join(map(str, args))),
        )

        run = _make_run(mode=mode)
        assert run.log_artifact(Artifact("imagenet", "dataset")) is None
        assert run.use_artifact("imagenet:latest") is None
        assert used == []
        assert any("online mode" in warning for warning in warnings)

    def test_rejects_non_artifact_object(self):
        run = _make_run()
        with pytest.raises(TypeError):
            run.log_artifact(cast(Any, "imagenet"))

    def test_rejects_string_aliases(self, monkeypatch):
        used = []
        monkeypatch.setattr(
            "swanlab.sdk.artifact.api.http.post",
            lambda *args, **kwargs: used.append((args, kwargs)),
        )

        run = _make_run()
        with pytest.raises(TypeError, match="aliases must be a list of strings, not a single string"):
            run.log_artifact(Artifact("imagenet", "dataset"), aliases=cast(Any, "raw"))
        assert used == []

    def test_rejects_non_string_alias_items(self, monkeypatch):
        used = []
        monkeypatch.setattr(
            "swanlab.sdk.artifact.api.http.post",
            lambda *args, **kwargs: used.append((args, kwargs)),
        )

        run = _make_run()
        with pytest.raises(TypeError, match="aliases must be a list of strings"):
            run.log_artifact(Artifact("imagenet", "dataset"), aliases=cast(Any, ["raw", 1]))
        assert used == []

    def test_normal_alias_list_still_passes(self, monkeypatch):
        calls: List[Dict[str, Any]] = []

        def fake_post(_url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
            calls.append(cast(Dict[str, Any], data))
            return SimpleNamespace(data=_version_payload(version=0))

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run()
        version = run.log_artifact(Artifact("imagenet", "dataset"), aliases=["raw", "best"])

        assert version is not None
        assert calls[0]["aliases"] == ["raw", "best"]

    def test_api_error_is_propagated(self, monkeypatch):
        def fake_post(*_args: Any, **_kwargs: Any):
            raise ApiError(None, method="POST", code="Artifact_Type_Conflict", message="artifact type conflict")

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run()
        with pytest.raises(ApiError) as exc_info:
            run.log_artifact(Artifact("imagenet", "dataset"))
        assert exc_info.value.code == "Artifact_Type_Conflict"


class TestRunUseArtifact:
    def test_use_alias(self, monkeypatch):
        calls: List[Dict[str, Any]] = []

        def fake_post(url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
            calls.append({"url": url, "data": data})
            return SimpleNamespace(data=_version_payload(version=1))

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run()
        version = run.use_artifact("imagenet:latest", type="dataset")

        assert version is not None
        assert version.references() == []
        assert calls == [
            {
                "url": "/project/alice/proj/artifacts/imagenet/use",
                "data": {"expid": "exp-slug", "version": "latest", "type": "dataset"},
            }
        ]

    def test_use_explicit_version(self, monkeypatch):
        calls: List[Dict[str, Any]] = []

        def fake_post(url: str, data: Optional[Dict[str, Any]] = None, **_kwargs: Any):
            calls.append({"url": url, "data": data})
            return SimpleNamespace(data=_version_payload(version=3))

        monkeypatch.setattr("swanlab.sdk.artifact.api.http.post", fake_post)

        run = _make_run(path="/alice/proj/zpmwv0fyqbgv0l12vdpzn")
        version = run.use_artifact("imagenet:v3")

        assert version is not None
        assert version.version == 3
        assert calls[0]["data"] == {"expid": "zpmwv0fyqbgv0l12vdpzn", "version": "v3"}
        assert "type" not in calls[0]["data"]

    @pytest.mark.parametrize("ref", ["imagenet", "imagenet:", ":latest"])
    def test_rejects_invalid_reference(self, monkeypatch, ref):
        used = []
        monkeypatch.setattr(
            "swanlab.sdk.artifact.api.http.post",
            lambda *args, **kwargs: used.append((args, kwargs)),
        )

        run = _make_run()
        with pytest.raises(ValueError, match="name:alias"):
            run.use_artifact(ref)
        assert used == []

    def test_rejects_non_string_reference(self):
        run = _make_run()
        with pytest.raises(TypeError, match="ref must be a string"):
            run.use_artifact(cast(Any, 123))

    @pytest.mark.parametrize("ref", ["imagenet/train:latest", ".imagenet:latest", "imagenet train:latest"])
    def test_rejects_invalid_name_in_reference(self, monkeypatch, ref):
        used = []
        monkeypatch.setattr(
            "swanlab.sdk.artifact.api.http.post",
            lambda *args, **kwargs: used.append((args, kwargs)),
        )

        run = _make_run()
        with pytest.raises(ValueError, match="Artifact name"):
            run.use_artifact(ref)
        assert used == []
