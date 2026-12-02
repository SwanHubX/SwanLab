"""
@author: cunyue
@file: api.py
@time: 2026/12/2
@description: Source 开放接口调用

只走运行时已认证的 REST 客户端，不经过 core，也不写入 ``run.swanlab``。
"""

from pathlib import Path
from typing import Any, List, Optional, Tuple
from urllib.parse import quote

from swanlab.exceptions import AuthenticationError
from swanlab.sdk.internal.core_python import client as http
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.pkg.client import Client
from swanlab.sdk.internal.settings import create_settings
from swanlab.sdk.typings.pkg.client import JSONDict

from .entity import Source, SourceVersion, validate_aliases, validate_source_name, validate_source_type

__all__ = [
    "LOG_PATH",
    "USE_PATH",
    "VERSION_PATH",
    "build_log_payload",
    "build_use_payload",
    "fetch_source_version",
    "get_online_client",
    "log_source",
    "parse_source_ref",
    "post_source",
    "resolve_run_scope",
    "use_source",
]

LOG_PATH = "/project/{username}/{project}/sources"
USE_PATH = "/project/{username}/{project}/sources/{name}/use"
VERSION_PATH = "/project/{username}/{project}/sources/{name}/versions/{version}"


def resolve_run_scope(run_path: str) -> Tuple[str, str, str]:
    """从 run 在线路径 ``/:username/:project/:expid`` 解析项目作用域与 expid。

    路径末段由服务端按「slug 优先，slug 为空回退 cuid」生成，与 ``GET /runs/:expid``
    的解析口径一致。
    """
    segments = [segment for segment in run_path.split("/") if segment]
    if len(segments) < 3:
        raise ValueError(f"Cannot resolve run scope from path {run_path!r}.")
    username, project, expid = segments[-3], segments[-2], segments[-1]
    return username, project, expid


def parse_source_ref(ref: str) -> Tuple[str, str]:
    """解析 ``name:alias``、``name:vN`` 或 ``name:3``。"""
    if not isinstance(ref, str):
        raise TypeError(f"ref must be a string like 'name:alias' or 'name:vN', but got {type(ref).__name__}.")
    name, separator, version = ref.strip().partition(":")
    version = version.strip()
    if not separator or not name or not version:
        raise ValueError(f"Source reference must be 'name:alias' or 'name:vN', but got {ref!r}.")
    return validate_source_name(name), version


def build_log_payload(
    source: Source,
    *,
    aliases: Optional[List[str]] = None,
    expid: Optional[str] = None,
) -> JSONDict:
    """构造 ``POST /sources`` 请求体。"""
    payload: dict = {
        "name": source.name,
        "type": source.type,
        "uris": list(source.uris),
        "aliases": list(aliases or []),
    }
    if expid is not None:
        payload["expid"] = expid
    if source.metadata is not None:
        payload["metadata"] = source.metadata
    return payload


def build_use_payload(
    *,
    expid: str,
    version: str,
    type: Optional[str] = None,
) -> JSONDict:
    """构造 ``POST /sources/:name/use`` 请求体。"""
    payload: dict = {"expid": expid, "version": version}
    if type is not None:
        payload["type"] = validate_source_type(type)
    return payload


def post_source(
    client: Any,
    username: str,
    project: str,
    source: Source,
    *,
    aliases: Optional[List[str]] = None,
    expid: Optional[str] = None,
) -> SourceVersion:
    """登记来源，返回服务端版本（重复内容由服务端哈希去重）。"""
    payload = build_log_payload(source, aliases=aliases, expid=expid)
    data = client.post(LOG_PATH.format(username=username, project=project), data=payload).data
    return SourceVersion(data)


def use_source(
    client: Any,
    username: str,
    project: str,
    ref: str,
    *,
    expid: str,
    type: Optional[str] = None,
) -> SourceVersion:
    """消费来源并写入 INPUT 血缘。"""
    name, version = parse_source_ref(ref)
    payload = build_use_payload(expid=expid, version=version, type=type)
    path = USE_PATH.format(username=username, project=project, name=quote(name, safe=""))
    data = client.post(path, data=payload).data
    return SourceVersion(data)


def fetch_source_version(
    client: Any,
    username: str,
    project: str,
    name: str,
    version: str,
) -> SourceVersion:
    """读取来源版本详情。"""
    path = VERSION_PATH.format(
        username=username,
        project=project,
        name=quote(validate_source_name(name), safe=""),
        version=quote(version, safe=""),
    )
    data = client.get(path).data
    return SourceVersion(data)


def _current_mode() -> str:
    """优先使用运行中的 Run 模式，否则使用当前 Settings。"""
    from swanlab.sdk.internal.run import get_run, has_run

    if has_run():
        return get_run().mode
    return create_settings().mode


def get_online_client() -> Optional[Client]:
    """返回当前已认证的 REST 客户端；没有凭据时告警并返回 ``None``。"""
    if http.exists():
        return http._get_client()

    settings = create_settings()
    if not settings.api_key:
        console.warning("Source operations require SwanLab online mode and an API key; no request was sent.")
        return None

    try:
        return Client(api_key=settings.api_key, base_url=settings.api_host)
    except AuthenticationError as exc:
        console.warning(f"Failed to authenticate with SwanLab online service: {exc}")
        return None


def _standalone_scope(client: Client) -> Tuple[str, str]:
    """解析独立登记来源时使用的 workspace 与项目名。"""
    from swanlab.sdk.internal.run import get_run, has_run

    settings = create_settings()
    if has_run():
        try:
            username, project, _ = resolve_run_scope(get_run().path)
            return username, project
        except (ValueError, RuntimeError):
            pass

    raw_username = settings.project.workspace or getattr(client, "username", None)
    # 防御模块级 client 代理：username 在其上是一个函数，直接 str() 会得到函数 repr。
    if callable(raw_username):
        raw_username = raw_username()
    username = str(raw_username) if raw_username else ""
    if not username:
        raise RuntimeError("Cannot resolve workspace for Source operations.")
    project = settings.project.name or Path.cwd().name
    return username, str(project)


def log_source(source: Source, aliases: Optional[List[str]] = None) -> Optional[SourceVersion]:
    """登记来源，不要求存在运行中的 run。

    :param source: 通过 :class:`swanlab.Source` 构造的来源。
    :param aliases: 需要指向该版本的别名。
    :return: 服务端返回的来源版本；非 online 模式或未登录时返回 ``None``。
    """
    if not isinstance(source, Source):
        raise TypeError(f"source must be a swanlab.Source, but got {type(source).__name__}.")
    this_aliases = validate_aliases(aliases)
    mode = _current_mode()
    if mode != "online":
        console.warning(
            f"Source logging is only supported in online mode; the current mode is '{mode}' and no request was sent."
        )
        return None

    client = get_online_client()
    if client is None:
        return None
    username, project = _standalone_scope(client)
    return post_source(client, username, project, source, aliases=this_aliases)
