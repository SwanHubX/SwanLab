"""
@author: cunyue
@file: entity.py
@time: 2026/12/2
@description: Source 公共对象：来源与版本
"""

import re
from typing import Any, Dict, List, Mapping, Optional, cast

__all__ = [
    "MAX_SOURCE_URIS",
    "Source",
    "SourceVersion",
    "validate_source_name",
    "validate_source_type",
    "validate_source_uris",
]

# 与服务端契约保持一致：名称项目内唯一，类型首次登记后不可更改。
SOURCE_NAME_PATTERN = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,127}$")
SOURCE_TYPE_PATTERN = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,63}$")
# 单个来源版本允许登记的最大 URI 数量。
MAX_SOURCE_URIS = 512


def validate_source_name(name: str) -> str:
    """校验并返回去除两端空白后的来源名。"""
    if not isinstance(name, str) or not name.strip():
        raise ValueError("Source name must be a non-empty string.")
    value = name.strip()
    if not SOURCE_NAME_PATTERN.fullmatch(value):
        raise ValueError(f"Source name {value!r} is invalid; it must match {SOURCE_NAME_PATTERN.pattern}.")
    return value


def validate_source_type(type: str) -> str:
    """校验并返回去除两端空白后的来源类型。"""
    if not isinstance(type, str) or not type.strip():
        raise ValueError("Source type must be a non-empty string.")
    value = type.strip()
    if not SOURCE_TYPE_PATTERN.fullmatch(value):
        raise ValueError(f"Source type {value!r} is invalid; it must match {SOURCE_TYPE_PATTERN.pattern}.")
    return value


def validate_source_uris(uri: Any) -> List[str]:
    """校验 ``uri`` / ``uri=[...]``，返回去重前的 URI 列表。"""
    if isinstance(uri, str):
        values = [uri]
    elif isinstance(uri, list):
        values = uri
    else:
        raise ValueError("Source uri must be a string or a list of strings.")

    if not values:
        raise ValueError("Source uri list must not be empty.")
    if len(values) > MAX_SOURCE_URIS:
        raise ValueError(f"Source uri list must not contain more than {MAX_SOURCE_URIS} items.")

    result: List[str] = []
    for item in values:
        if not isinstance(item, str):
            raise ValueError(f"Source uri must be a string, but got {type(item).__name__}.")
        value = item.strip()
        if not value:
            raise ValueError("Source uri must be a non-empty string.")
        result.append(value)
    return result


def validate_aliases(aliases: Optional[List[str]]) -> List[str]:
    """校验别名列表，保持用户顺序，不做去重。"""
    if aliases is None:
        return []
    if isinstance(aliases, str):
        raise TypeError("aliases must be a list of strings, not a single string")
    if not isinstance(aliases, list):
        raise TypeError("aliases must be a list of strings")
    result: List[str] = []
    for alias in aliases:
        if not isinstance(alias, str) or not alias.strip():
            raise TypeError("aliases must be a list of non-empty strings")
        result.append(alias.strip())
    return result


class Source:
    """待登记或消费的来源及其 URI 集合。

    来源本身不产生网络请求；调用 :func:`swanlab.log_source` 或
    :meth:`swanlab.Run.log_source` 时才会提交到项目。

    :param name: 来源名，项目内唯一。
    :param type: 来源类型，例如 ``dataset`` / ``model``；首次登记后不可更改。
    :param uri: 外部引用地址，单个字符串或字符串列表，最多 512 个。
    :param metadata: 版本元数据。
    """

    def __init__(
        self,
        name: str,
        type: str,
        uri: Any,
        metadata: Optional[Mapping[str, Any]] = None,
    ) -> None:
        self.name = validate_source_name(name)
        self.type = validate_source_type(type)
        self.uris: List[str] = validate_source_uris(uri)
        if metadata is not None and not isinstance(metadata, Mapping):
            raise TypeError("Source metadata must be a mapping.")
        self.metadata: Optional[Dict[str, Any]] = dict(metadata) if metadata is not None else None

    @property
    def uri(self) -> List[str]:
        """归一化后的 URI 列表（只读副本）。"""
        return list(self.uris)

    def __repr__(self) -> str:
        return f"Source(name={self.name!r}, type={self.type!r}, uris={len(self.uris)})"


def _string_list(value: Any) -> List[str]:
    if not isinstance(value, (list, tuple)):
        return []
    return [str(item) for item in value if isinstance(item, str) and item]


def _alias_names(value: Any) -> List[str]:
    if not isinstance(value, (list, tuple)):
        return []
    names: List[str] = []
    for item in value:
        if isinstance(item, str):
            if item:
                names.append(item)
        elif isinstance(item, Mapping) and item.get("name"):
            names.append(str(item["name"]))
    return names


class SourceVersion:
    """服务端返回的来源版本。

    由 :func:`swanlab.log_source`、:meth:`swanlab.Run.log_source`、
    :meth:`swanlab.Run.use_source` 与 :meth:`swanlab.Api.get_source` 返回。
    """

    def __init__(self, data: Mapping[str, Any]) -> None:
        payload: Dict[str, Any] = dict(data)
        raw_source = payload.get("source")
        source: Dict[str, Any] = dict(cast(Mapping[str, Any], raw_source)) if isinstance(raw_source, Mapping) else {}
        raw_version = payload.get("version")
        version: Dict[str, Any] = (
            dict(cast(Mapping[str, Any], raw_version)) if isinstance(raw_version, Mapping) else payload
        )
        if "aliases" not in version and payload.get("aliases") is not None:
            version["aliases"] = payload["aliases"]
        if "uris" not in version and payload.get("uris") is not None:
            version["uris"] = payload["uris"]

        self._source = source
        self._version = version

    @property
    def name(self) -> str:
        """来源名。"""
        return str(self._source.get("name") or self._version.get("name") or "")

    @property
    def type(self) -> str:
        """来源类型。"""
        return str(self._source.get("type") or self._version.get("type") or "")

    @property
    def version(self) -> int:
        """版本号，从 0 开始。"""
        value = self._version.get("version")
        if value is None:
            return 0
        try:
            return int(str(value))
        except (TypeError, ValueError):
            return 0

    @property
    def metadata(self) -> Optional[Dict[str, Any]]:
        """版本元数据（只读副本）。"""
        value = self._version.get("metadata")
        return dict(value) if isinstance(value, Mapping) else None

    @property
    def aliases(self) -> List[str]:
        """当前指向该版本的别名列表（只读副本）。"""
        return _alias_names(self._version.get("aliases") or self._source.get("aliases"))

    @property
    def content_hash(self) -> Optional[str]:
        """服务端按 URI 与 metadata 计算的内容哈希。"""
        value = self._version.get("contentHash")
        return str(value) if value is not None else None

    @property
    def created_at(self) -> Optional[str]:
        """版本创建时间。"""
        value = self._version.get("createdAt")
        return str(value) if value is not None else None

    def uris(self) -> List[str]:
        """返回该版本登记的 URI 列表。"""
        value = self._version.get("uris")
        if value is None:
            value = self._source.get("uris")
        return _string_list(value)

    def json(self) -> Dict[str, Any]:
        """返回可序列化的版本信息。"""
        payload: Dict[str, Any] = {
            "name": self.name,
            "type": self.type,
            "version": self.version,
            "uris": self.uris(),
            "metadata": self.metadata,
            "aliases": self.aliases,
        }
        if self.content_hash is not None:
            payload["contentHash"] = self.content_hash
        if self.created_at is not None:
            payload["createdAt"] = self.created_at
        return payload

    def __repr__(self) -> str:
        return f"SourceVersion(name={self.name!r}, version={self.version}, aliases={self.aliases!r})"
