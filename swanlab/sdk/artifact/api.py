"""
@author: cunyue
@file: api.py
@time: 2026/12/1
@description: Artifact 开放接口调用

只走运行时已认证的 REST 客户端，不经过 core，也不写入 ``run.swanlab``。
"""

from typing import Any, Dict, List, Optional
from uuid import uuid4

from swanlab.sdk.internal.core_python import client as http

from .entity import Artifact, ArtifactVersion

__all__ = ["LOG_PATH", "USE_PATH", "resolve_run_expid", "log_artifact", "use_artifact"]

LOG_PATH = "/project/{username}/{project}/artifacts"
USE_PATH = "/project/{username}/{project}/artifacts/{name}/use"


def resolve_run_expid(run_path: str) -> str:
    """从 run 在线路径 ``/:username/:project/:expid`` 中取 ``expid``。

    路径末段由服务端按「slug 优先，slug 为空回退 cuid」生成，与 ``GET /runs/:expid``
    的解析口径一致。
    """
    expid = run_path.rstrip("/").rsplit("/", 1)[-1]
    if not expid:
        raise ValueError(f"Cannot resolve run expid from path {run_path!r}.")
    return expid


def build_log_payload(
    artifact: Artifact,
    *,
    expid: str,
    aliases: Optional[List[str]] = None,
    client_key: Optional[str] = None,
) -> Dict[str, Any]:
    """构造 ``POST /artifacts`` 请求体。"""
    payload: Dict[str, Any] = {
        "name": artifact.name,
        "type": artifact.type,
        "expid": expid,
        "clientKey": client_key or str(uuid4()),
        "aliases": list(aliases or []),
        "files": artifact.to_files_payload(),
    }
    if artifact.metadata is not None:
        payload["metadata"] = artifact.metadata
    return payload


def log_artifact(
    username: str,
    project: str,
    artifact: Artifact,
    *,
    expid: str,
    aliases: Optional[List[str]] = None,
) -> ArtifactVersion:
    """登记工件并生成新版本。

    每次调用生成新的 ``clientKey``；服务端重试命中同一 ``clientKey`` 时返回已有版本。
    """
    payload = build_log_payload(artifact, expid=expid, aliases=aliases)
    data = http.post(LOG_PATH.format(username=username, project=project), data=payload).data
    return ArtifactVersion(data)


def use_artifact(
    username: str,
    project: str,
    name: str,
    version: str,
    *,
    expid: str,
    type: Optional[str] = None,
) -> ArtifactVersion:
    """消费工件并写入输入血缘。"""
    payload: Dict[str, Any] = {"expid": expid, "version": version}
    if type is not None:
        payload["type"] = type
    data = http.post(USE_PATH.format(username=username, project=project, name=name), data=payload).data
    return ArtifactVersion(data)
