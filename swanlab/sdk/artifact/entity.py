"""
@author: cunyue
@file: entity.py
@time: 2026/12/1
@description: Artifact 公共对象：工件、引用与版本
"""

import re
from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Optional

__all__ = ["Artifact", "ArtifactReference", "ArtifactVersion"]

# 与服务端契约保持一致：名称项目内唯一，类型首次登记后不可更改。
ARTIFACT_NAME_PATTERN = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,127}$")
ARTIFACT_TYPE_PATTERN = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,63}$")


def validate_artifact_name(name: str) -> str:
    """校验并返回去除两端空白后的工件名。"""
    if not isinstance(name, str) or not name.strip():
        raise ValueError("Artifact name must be a non-empty string.")
    value = name.strip()
    if not ARTIFACT_NAME_PATTERN.fullmatch(value):
        raise ValueError(f"Artifact name {value!r} is invalid; it must match {ARTIFACT_NAME_PATTERN.pattern}.")
    return value


def validate_artifact_type(type: str) -> str:
    """校验并返回去除两端空白后的工件类型。"""
    if not isinstance(type, str) or not type.strip():
        raise ValueError("Artifact type must be a non-empty string.")
    value = type.strip()
    if not ARTIFACT_TYPE_PATTERN.fullmatch(value):
        raise ValueError(f"Artifact type {value!r} is invalid; it must match {ARTIFACT_TYPE_PATTERN.pattern}.")
    return value


@dataclass
class ArtifactReference:
    """工件版本中的一条外部引用。"""

    uri: str
    """引用地址，例如 ``s3://bucket/imagenet/train``。"""

    path: Optional[str] = None
    """版本内的引用路径；未提供时使用 ``uri``。"""

    size: Optional[int] = None
    """引用大小（字节）。"""

    digest: Optional[str] = None
    """引用摘要，例如 ``sha256:...``。"""

    etag: Optional[str] = None
    """对象存储 ETag。"""

    is_prefix: bool = False
    """是否为目录前缀。"""

    @property
    def resolved_path(self) -> str:
        """服务端要求的唯一路径；未显式提供时回退到 ``uri``。"""
        return self.path or self.uri

    def to_payload(self) -> Dict[str, Any]:
        """转换为开放接口的 ``files[]`` 字段。"""
        payload: Dict[str, Any] = {
            "path": self.resolved_path,
            "type": "EXTERNAL",
            "uri": self.uri,
            "isPrefix": self.is_prefix,
        }
        if self.size is not None:
            payload["size"] = self.size
        if self.digest is not None:
            payload["digest"] = self.digest
        if self.etag is not None:
            payload["etag"] = self.etag
        return payload

    @classmethod
    def from_payload(cls, data: Mapping[str, Any]) -> "ArtifactReference":
        """从开放接口返回的 ``files[]`` 字段构造引用。"""
        size = data.get("size")
        return cls(
            uri=str(data.get("uri", "")),
            path=str(data["path"]) if data.get("path") is not None else None,
            size=int(size) if size is not None else None,
            digest=data.get("digest"),
            etag=data.get("etag"),
            is_prefix=bool(data.get("isPrefix", False)),
        )


class Artifact:
    """待登记的工件及其本地引用集合。

    工件本身不产生网络请求；调用 :meth:`swanlab.Run.log_artifact` 时才会把
    引用提交到当前 run 所属项目，并生成一个新版本。

    :param name: 工件名，项目内唯一。
    :param type: 工件类型，例如 ``dataset`` / ``model``；首次登记后不可更改。
    :param metadata: 版本元数据。
    """

    def __init__(self, name: str, type: str, metadata: Optional[Mapping[str, Any]] = None) -> None:
        self.name = validate_artifact_name(name)
        self.type = validate_artifact_type(type)
        self.metadata: Optional[Dict[str, Any]] = dict(metadata) if metadata is not None else None
        self._references: List[ArtifactReference] = []

    def add_reference(
        self,
        uri: str,
        path: Optional[str] = None,
        size: Optional[int] = None,
        digest: Optional[str] = None,
        etag: Optional[str] = None,
        is_prefix: bool = False,
    ) -> ArtifactReference:
        """登记一条外部引用。

        :param uri: 引用地址，必填。
        :param path: 版本内路径，默认使用 ``uri``。
        :param size: 引用大小（字节）。
        :param digest: 引用摘要。
        :param etag: 对象存储 ETag。
        :param is_prefix: 是否为目录前缀。
        :return: 新建的引用对象。
        """
        if not isinstance(uri, str) or not uri.strip():
            raise ValueError("Artifact reference uri must be a non-empty string.")
        reference = ArtifactReference(
            uri=uri.strip(),
            path=path,
            size=size,
            digest=digest,
            etag=etag,
            is_prefix=is_prefix,
        )
        self._references.append(reference)
        return reference

    def references(self) -> List[ArtifactReference]:
        """返回当前登记的引用列表。"""
        return list(self._references)

    def to_files_payload(self) -> List[Dict[str, Any]]:
        """转换为开放接口的 ``files[]`` 字段。"""
        return [reference.to_payload() for reference in self._references]


class ArtifactVersion:
    """服务端返回的工件版本。

    由 :meth:`swanlab.Run.log_artifact` 与 :meth:`swanlab.Run.use_artifact` 返回。
    """

    def __init__(self, data: Mapping[str, Any]) -> None:
        self._artifact: Dict[str, Any] = dict(data.get("artifact") or {})
        self._version: Dict[str, Any] = dict(data.get("version") or {})
        self._aliases: List[Dict[str, Any]] = [dict(item) for item in data.get("aliases") or []]
        self._files: List[Dict[str, Any]] = [dict(item) for item in data.get("files") or []]
        self.replayed: bool = bool(data.get("replayed", False))
        """本次 ``log_artifact`` 是否由 ``clientKey`` 重放命中已有版本。"""

    @property
    def name(self) -> str:
        """工件名。"""
        return str(self._artifact.get("name", ""))

    @property
    def type(self) -> str:
        """工件类型。"""
        return str(self._artifact.get("type", ""))

    @property
    def version(self) -> int:
        """版本号，从 0 开始。"""
        return int(self._version.get("version", 0))

    @property
    def metadata(self) -> Optional[Dict[str, Any]]:
        """版本元数据。"""
        value = self._version.get("metadata")
        return dict(value) if isinstance(value, Mapping) else None

    @property
    def client_key(self) -> Optional[str]:
        """服务端记录的 ``clientKey``。"""
        value = self._version.get("clientKey")
        return str(value) if value is not None else None

    @property
    def aliases(self) -> List[str]:
        """指向该版本的别名列表。"""
        return [str(alias.get("name", "")) for alias in self._aliases if alias.get("name")]

    def references(self) -> List[ArtifactReference]:
        """返回该版本登记的外部引用（path / uri / size / digest 等）。"""
        return [ArtifactReference.from_payload(file) for file in self._files]

    def __repr__(self) -> str:
        return f"ArtifactVersion(name={self.name!r}, version={self.version}, aliases={self.aliases!r})"
