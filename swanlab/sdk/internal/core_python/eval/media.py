"""评测样本图片证据：本地校验、尺寸读取与队列暂存。

图片只允许 png/jpeg/webp，单字段最多 8 张、单张最多 10MB。`log_sample()` 在调用点完成
校验并把字节快照到本地队列目录，队列只保存本地文件引用与待写元数据；预签名 URL / 表单
字段绝不落盘，上传在 `flush()` 发送样本前完成。
"""

from __future__ import annotations

import os
import pathlib
import struct
import unicodedata
import uuid
from collections.abc import Mapping
from typing import Any, Optional

MEDIA_ROLES = ("input", "output", "reason")
MAX_MEDIA_PER_FIELD = 8
MAX_MEDIA_BYTES = 10 * 1024 * 1024
MAX_MEDIA_NAME_BYTES = 256
MAX_MEDIA_DIMENSION = 100000
ALLOWED_MIME_TYPES = ("image/png", "image/jpeg", "image/webp")
_MIME_EXTENSIONS = {
    "image/png": "png",
    "image/jpeg": "jpg",
    "image/webp": "webp",
}


def detect_image_mime(data: bytes) -> Optional[str]:
    """只按文件签名识别类型，不信任扩展名或调用方声明。"""
    if data.startswith(b"\x89PNG\r\n\x1a\n"):
        return "image/png"
    if data.startswith(b"\xff\xd8\xff"):
        return "image/jpeg"
    if len(data) >= 12 and data[:4] == b"RIFF" and data[8:12] == b"WEBP":
        return "image/webp"
    return None


def read_image_dimensions(data: bytes, mime_type: str) -> tuple[Optional[int], Optional[int]]:
    """用标准库读取图片宽高；格式头异常时返回 `(None, None)`（尺寸字段是可选的）。"""
    try:
        if mime_type == "image/png":
            if len(data) < 24 or data[12:16] != b"IHDR":
                return None, None
            width, height = struct.unpack(">II", data[16:24])
            return (width, height) if width > 0 and height > 0 else (None, None)
        if mime_type == "image/jpeg":
            return _jpeg_dimensions(data)
        if mime_type == "image/webp":
            return _webp_dimensions(data)
    except (IndexError, struct.error, ValueError):
        return None, None
    return None, None


def _jpeg_dimensions(data: bytes) -> tuple[Optional[int], Optional[int]]:
    index = 2
    while index + 9 <= len(data):
        if data[index] != 0xFF:
            index += 1
            continue
        while index < len(data) and data[index] == 0xFF:
            index += 1
        if index >= len(data):
            break
        marker = data[index]
        index += 1
        if marker in (0xD8, 0xD9) or 0xD0 <= marker <= 0xD7:
            continue
        if index + 2 > len(data):
            break
        segment_length = int.from_bytes(data[index : index + 2], "big")
        if segment_length < 2 or index + segment_length > len(data):
            break
        if marker in (0xC0, 0xC1, 0xC2, 0xC3, 0xC5, 0xC6, 0xC7, 0xC9, 0xCA, 0xCB, 0xCD, 0xCE, 0xCF):
            height = int.from_bytes(data[index + 3 : index + 5], "big")
            width = int.from_bytes(data[index + 5 : index + 7], "big")
            return (width, height) if width > 0 and height > 0 else (None, None)
        index += segment_length
    return None, None


def _webp_dimensions(data: bytes) -> tuple[Optional[int], Optional[int]]:
    if len(data) < 30 or data[12:16] != b"VP8X":
        return _webp_lossless_or_lossy_dimensions(data)
    width = 1 + int.from_bytes(data[24:27], "little")
    height = 1 + int.from_bytes(data[27:30], "little")
    return (width, height) if width > 0 and height > 0 else (None, None)


def _webp_lossless_or_lossy_dimensions(data: bytes) -> tuple[Optional[int], Optional[int]]:
    chunk = data[12:16]
    if chunk == b"VP8L" and len(data) >= 25 and data[20] == 0x2F:
        bits = int.from_bytes(data[21:25], "little")
        width = (bits & 0x3FFF) + 1
        height = ((bits >> 14) & 0x3FFF) + 1
        return width, height
    if chunk == b"VP8 " and len(data) >= 30 and data[23:26] == b"\x9d\x01\x2a":
        width = int.from_bytes(data[26:28], "little") & 0x3FFF
        height = int.from_bytes(data[28:30], "little") & 0x3FFF
        return (width, height) if width > 0 and height > 0 else (None, None)
    return None, None


def _looks_like_single_item(value: Any) -> bool:
    return isinstance(value, (str, bytes, bytearray, memoryview, os.PathLike)) or hasattr(value, "read")


def _normalize_spec(media: Any) -> Optional[dict[str, list[Any]]]:
    if media is None:
        return None
    if not isinstance(media, Mapping):
        raise TypeError("media must be a mapping with input/output/reason keys")
    unknown = [key for key in media if key not in MEDIA_ROLES]
    if unknown:
        raise ValueError(f"unknown media role(s) {unknown}; expected only {list(MEDIA_ROLES)}")
    normalized: dict[str, list[Any]] = {}
    for role in MEDIA_ROLES:
        if role not in media or media[role] is None:
            continue
        spec = media[role]
        if _looks_like_single_item(spec):
            items = [spec]
        elif isinstance(spec, (list, tuple)):
            items = list(spec)
        else:
            raise TypeError(
                f"media[{role!r}] must be a path, bytes, file object, or a list of them, got {type(spec).__name__}"
            )
        if len(items) > MAX_MEDIA_PER_FIELD:
            raise ValueError(f"media[{role!r}] has {len(items)} image(s); the limit is {MAX_MEDIA_PER_FIELD} per field")
        normalized[role] = items
    return normalized or None


def _read_source(source: Any, *, role: str, index: int) -> tuple[bytes, Optional[str]]:
    name: Optional[str] = None
    if isinstance(source, (bytes, bytearray, memoryview)):
        data = bytes(source)
    elif isinstance(source, (str, os.PathLike)):
        path = pathlib.Path(source)
        name = path.name or None
        _validate_media_name(name, role=role, index=index)
        with path.open("rb") as handle:
            data = _read_limited(handle, role=role, index=index)
    elif hasattr(source, "read"):
        raw_name = getattr(source, "name", None)
        if isinstance(raw_name, os.PathLike):
            raw_name = os.fspath(raw_name)
        if isinstance(raw_name, str) and raw_name:
            name = os.path.basename(raw_name) or None
        _validate_media_name(name, role=role, index=index)
        data = _read_limited(source, role=role, index=index)
    else:
        raise TypeError(
            f"media[{role!r}][{index}] must be a path, bytes, or a binary file object, got {type(source).__name__}"
        )
    if len(data) > MAX_MEDIA_BYTES:
        raise ValueError(f"media[{role!r}][{index}] is larger than {MAX_MEDIA_BYTES} bytes; the limit is 10MB per file")
    if not data:
        raise ValueError(f"media[{role!r}][{index}] is empty")
    return data, name


def _validate_media_name(name: Optional[str], *, role: str, index: int) -> None:
    """镜像 House 的可选 ``name`` 规则：UTF-8 ≤256 字节且无控制字符。"""
    if name is None:
        return
    try:
        encoded = name.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"media[{role!r}][{index}] name is not valid UTF-8 text") from exc
    if len(encoded) > MAX_MEDIA_NAME_BYTES:
        raise ValueError(
            f"media[{role!r}][{index}] name is {len(encoded)} UTF-8 bytes; the limit is {MAX_MEDIA_NAME_BYTES} bytes"
        )
    if any(unicodedata.category(char) == "Cc" for char in name):
        raise ValueError(f"media[{role!r}][{index}] name must not contain control characters")


def _read_limited(handle: Any, *, role: str, index: int) -> bytes:
    """从普通文件或短读流累积读取到 EOF，最多读 ``MAX_MEDIA_BYTES + 1`` 字节。"""
    chunks: list[bytes] = []
    total = 0
    while total <= MAX_MEDIA_BYTES:
        chunk = handle.read(MAX_MEDIA_BYTES + 1 - total)
        if isinstance(chunk, str):
            raise TypeError(f"media[{role!r}][{index}] file object returned str; open it in binary mode")
        if chunk is None:
            raise TypeError(f"media[{role!r}][{index}] file object returned None from read()")
        if not chunk:
            break
        data_chunk = bytes(chunk)
        chunks.append(data_chunk)
        total += len(data_chunk)
    return b"".join(chunks)


def _write_spool_file(media_dir: pathlib.Path, payload: bytes, extension: str) -> pathlib.Path:
    media_dir.mkdir(parents=True, exist_ok=True)
    final = media_dir / f"{uuid.uuid4().hex}.{extension}"
    tmp = final.with_suffix(final.suffix + ".tmp")
    try:
        with tmp.open("wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, final)
    except BaseException:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        raise
    return final


def prepare_media(
    media: Any,
    *,
    state_dir: pathlib.Path | str,
    eval_id: str,
) -> Optional[dict[str, list[dict[str, Any]]]]:
    """校验并在本地暂存图片，返回可写入离线队列的媒体描述。

    调用点就能发现不支持的类型、超限数量/大小与不可读文件；所有文件先落本地，不在这里
    发任何网络请求。空数组是合法值（House 用它表示显式清空该槽），必须原样保留。
    """
    normalized = _normalize_spec(media)
    if normalized is None:
        return None
    root = pathlib.Path(state_dir)
    media_dir = root / "media" / eval_id
    staged: list[pathlib.Path] = []
    prepared: dict[str, list[dict[str, Any]]] = {}
    try:
        for role, sources in normalized.items():
            refs: list[dict[str, Any]] = []
            for index, source in enumerate(sources):
                data, name = _read_source(source, role=role, index=index)
                mime_type = detect_image_mime(data)
                if mime_type is None:
                    raise ValueError(
                        f"media[{role!r}][{index}] is not a supported image: only png, jpeg and webp are allowed"
                    )
                width, height = read_image_dimensions(data, mime_type)
                if (
                    width is not None
                    and height is not None
                    and (not (1 <= width <= MAX_MEDIA_DIMENSION) or not (1 <= height <= MAX_MEDIA_DIMENSION))
                ):
                    raise ValueError(
                        f"media[{role!r}][{index}] dimensions {width}x{height} are outside "
                        f"1..{MAX_MEDIA_DIMENSION} pixels"
                    )
                staged_path = _write_spool_file(media_dir, data, _MIME_EXTENSIONS[mime_type])
                staged.append(staged_path)
                item: dict[str, Any] = {
                    "local_file": staged_path.relative_to(root).as_posix(),
                    "mime_type": mime_type,
                    "size": len(data),
                }
                if width is not None and height is not None:
                    item["width"] = width
                    item["height"] = height
                if name is not None:
                    item["name"] = name
                refs.append(item)
            prepared[role] = refs
    except BaseException:
        remove_staged_media(root, prepared, extra_files=staged)
        raise
    return prepared


def media_local_path(state_dir: pathlib.Path | str, item: Mapping[str, Any]) -> Optional[pathlib.Path]:
    """把队列里的本地相对路径解析回 `state_dir` 下，拒绝逃逸目录的路径。"""
    local_file = item.get("local_file")
    if not isinstance(local_file, str) or not local_file:
        return None
    root = pathlib.Path(state_dir).resolve()
    path = (root / local_file).resolve()
    if path != root and root not in path.parents:
        raise ValueError(f"media local_file escapes the eval state directory: {local_file!r}")
    return path


def remove_staged_media(
    state_dir: pathlib.Path | str,
    media: Optional[Mapping[str, Any]],
    *,
    extra_files: Optional[list[pathlib.Path]] = None,
) -> None:
    """尽力清理本地暂存文件；队列里已上传的 key 不依赖这些文件。"""
    paths: list[pathlib.Path] = list(extra_files or [])
    if media:
        for items in media.values():
            if not isinstance(items, list):
                continue
            for item in items:
                if isinstance(item, Mapping):
                    path = media_local_path(state_dir, item)
                    if path is not None:
                        paths.append(path)
    for path in paths:
        try:
            path.unlink(missing_ok=True)
        except OSError:
            pass


def house_media_payload(media: Optional[Mapping[str, Any]]) -> Optional[dict[str, list[dict[str, Any]]]]:
    """把队列里的本地媒体描述收敛成 House 接受的引用；缺 key 绝不放行。"""
    if media is None:
        return None
    result: dict[str, list[dict[str, Any]]] = {}
    for role in MEDIA_ROLES:
        if role not in media:
            continue
        items = media[role]
        if not isinstance(items, list):
            raise ValueError(f"media[{role!r}] must be a list")
        refs: list[dict[str, Any]] = []
        for item in items:
            if not isinstance(item, Mapping):
                raise ValueError(f"media[{role!r}] item must be an object")
            key = item.get("key")
            if not isinstance(key, str) or not key:
                raise ValueError(f"media[{role!r}] item has no uploaded key; upload media before writing the sample")
            mime_type = item.get("mime_type")
            if not isinstance(mime_type, str) or not mime_type:
                raise ValueError(f"media[{role!r}] item has no mime_type")
            ref: dict[str, Any] = {"key": key, "mimeType": mime_type}
            for field in ("width", "height", "name"):
                if item.get(field) is not None:
                    ref[field] = item[field]
            refs.append(ref)
        result[role] = refs
    return result


__all__ = [
    "ALLOWED_MIME_TYPES",
    "MAX_MEDIA_DIMENSION",
    "MAX_MEDIA_BYTES",
    "MAX_MEDIA_NAME_BYTES",
    "MAX_MEDIA_PER_FIELD",
    "MEDIA_ROLES",
    "detect_image_mime",
    "house_media_payload",
    "media_local_path",
    "prepare_media",
    "read_image_dimensions",
    "remove_staged_media",
]
