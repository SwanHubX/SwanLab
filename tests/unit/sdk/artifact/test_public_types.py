"""顶层 `swanlab` 名称与运行时类型必须指向同一套 Artifact 类型。"""

from typing import Any, Dict, Optional

import swanlab
from swanlab.sdk.artifact.entity import Artifact as EntityArtifact
from swanlab.sdk.artifact.entity import ArtifactReference as EntityArtifactReference
from swanlab.sdk.artifact.entity import ArtifactVersion as EntityArtifactVersion


def _log_via_top_level(run: swanlab.Run, artifact: swanlab.Artifact) -> Optional[swanlab.ArtifactVersion]:
    """基于顶层类型的调用流；basedpyright 会在这里检查名义类型是否一致。"""
    return run.log_artifact(artifact)


def test_top_level_artifact_types_are_runtime_types():
    artifact: swanlab.Artifact = swanlab.Artifact("imagenet", "dataset")
    entity_artifact: EntityArtifact = artifact
    assert entity_artifact is artifact

    reference: swanlab.ArtifactReference = artifact.add_reference("s3://bucket/imagenet/train")
    entity_reference: EntityArtifactReference = reference
    assert entity_reference is reference

    payload: Dict[str, Any] = {
        "artifact": {"id": 1, "name": "imagenet", "type": "dataset"},
        "version": {"version": 0, "metadata": None, "clientKey": "key-1"},
        "aliases": [],
        "files": [],
    }
    version: swanlab.ArtifactVersion = swanlab.ArtifactVersion(payload)
    entity_version: EntityArtifactVersion = version
    assert entity_version is version
    assert callable(_log_via_top_level)
