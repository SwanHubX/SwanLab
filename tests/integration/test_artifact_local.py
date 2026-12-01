"""Artifact 与本地 Server 的集成测试。

默认跳过；需要本地 Server 网关与一个已存在的测试用户/API Key：

    SWANLAB_ARTIFACT_IT=1 \
    SWANLAB_ARTIFACT_IT_API_KEY=<key> \
    SWANLAB_ARTIFACT_IT_API_HOST=http://127.0.0.1:8083 \
    SWANLAB_ARTIFACT_IT_WORKSPACE=<username> \
    uv run pytest tests/integration/test_artifact_local.py -q
"""

import os
import uuid

import pytest

import swanlab
from swanlab.sdk.artifact import Artifact, ArtifactVersion
from swanlab.sdk.artifact.api import build_log_payload
from swanlab.sdk.artifact.api import log_artifact as api_log_artifact
from swanlab.sdk.internal.core_python import client as http

pytestmark = pytest.mark.skipif(
    os.getenv("SWANLAB_ARTIFACT_IT") != "1",
    reason="set SWANLAB_ARTIFACT_IT=1 to run against a local SwanLab Server",
)


def test_artifact_log_use_and_cuid(monkeypatch, tmp_path):
    api_key = os.environ["SWANLAB_ARTIFACT_IT_API_KEY"]
    api_host = os.environ.get("SWANLAB_ARTIFACT_IT_API_HOST", "http://127.0.0.1:8083")
    workspace = os.environ.get("SWANLAB_ARTIFACT_IT_WORKSPACE", "artifact-sdk-it")
    project = "artifact-it"

    monkeypatch.setenv("SWANLAB_API_KEY", api_key)
    monkeypatch.setenv("SWANLAB_API_HOST", api_host)
    monkeypatch.setenv("SWANLAB_WEB_HOST", "http://127.0.0.1:4303")

    run = swanlab.init(
        mode="online",
        workspace=workspace,
        project=project,
        name=f"artifact-it-{uuid.uuid4().hex[:8]}",
        log_dir=str(tmp_path / "swanlog"),
        on_online_error="raise",
    )
    try:
        expid = run.path.rstrip("/").rsplit("/", 1)[-1]
        artifact_name = f"it-dataset-{uuid.uuid4().hex[:8]}"
        artifact = Artifact(artifact_name, "dataset", metadata={"source": "integration"})
        artifact.add_reference("s3://bucket/it/train", path="train", size=1024, digest="sha256:abc")

        first = run.log_artifact(artifact, aliases=["raw"])
        second = run.log_artifact(artifact, aliases=["best"])
        assert first is not None and first.version == 0
        assert second is not None and second.version == 1
        assert first.client_key != second.client_key
        assert {"latest", "raw"}.issubset(set(first.aliases))
        assert {"latest", "best"}.issubset(set(second.aliases))
        assert "raw" not in second.aliases

        # 未提交的旧别名仍指向 v0
        raw_version = http.get(f"/project/{workspace}/{project}/artifacts/{artifact_name}/versions/raw").data
        assert raw_version["version"]["version"] == 0

        used = run.use_artifact(f"{artifact_name}:latest", type="dataset")
        assert used is not None and used.version == 1
        assert used.references()[0].path == "train"

        # clientKey 重放命中已有版本，不新建
        payload = build_log_payload(artifact, expid=expid, aliases=["raw"], client_key=str(uuid.uuid4()))
        replay_first = ArtifactVersion(http.post(f"/project/{workspace}/{project}/artifacts", data=payload).data)
        replay_second = ArtifactVersion(http.post(f"/project/{workspace}/{project}/artifacts", data=payload).data)
        assert replay_first.replayed is False
        assert replay_second.replayed is True
        assert replay_second.version == replay_first.version

        # run.slug 与 run.cuid 两种 expid 都能定位 run
        detail = http.get(f"/project/{workspace}/{project}/runs/{expid}").data
        assert detail["slug"] == expid
        cuid = detail["cuid"]
        assert cuid != expid
        via_cuid = api_log_artifact(workspace, project, artifact, expid=cuid, aliases=["raw"])
        assert via_cuid.version == replay_first.version + 1
    finally:
        run.finish()
