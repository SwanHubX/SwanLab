"""Explicit attachments are read once and uploaded without SDK credentials."""

from __future__ import annotations

from contextlib import nullcontext
from io import BytesIO
from os import PathLike
from pathlib import Path
from typing import Mapping
from urllib.parse import urlsplit

import requests

from .._resources import Invalid, check, label


def _format(head: bytes) -> tuple[str, int]:
    if head.startswith(b"\x89PNG\r\n\x1a\n"):
        return "image/png", 10
    if head.startswith(b"\xff\xd8\xff"):
        return "image/jpeg", 10
    if head.startswith(b"RIFF") and head[8:12] == b"WEBP":
        return "image/webp", 10
    if head.startswith(b"RIFF") and head[8:12] == b"WAVE":
        return "audio/wav", 25
    if head.startswith((b"ID3", b"\xff\xfb", b"\xff\xf3", b"\xff\xf2")):
        return "audio/mpeg", 25
    if head[4:8] == b"ftyp":
        return "video/mp4", 100
    if head.startswith(b"\x1a\x45\xdf\xa3") and b"webm" in head:
        return "video/webm", 100
    raise Invalid("Unsupported or empty media file.")


def _read(source):
    name = None
    if isinstance(source, (str, PathLike)):
        path = Path(source)
        name = label(path.name, 256)
        check(len(name.encode()) <= 256, "Attachment name exceeds 256 bytes.")
        reader = path.open("rb")
    elif isinstance(source, (bytes, bytearray, memoryview)):
        reader = BytesIO(source)
    else:
        reader = nullcontext(source)
    with reader as stream:
        head = stream.read(1024)
        mime, limit = _format(head)
        limit *= 1024**2
        content = head + stream.read(limit + 1 - len(head))
        check(len(content) <= limit, "Attachment exceeds the size limit.")
    return name, mime, content


def snapshot(media) -> dict:
    check(
        isinstance(media, Mapping) and set(media) <= {"input", "output", "reason"},
        "Media must map input, output or reason to attachments.",
    )
    result = {}
    for slot, source in media.items():
        items = source if isinstance(source, (list, tuple)) else [source]
        check(len(items) <= 8, "Up to eight attachments per slot are supported.")
        result[slot] = [_read(item) for item in items]
    return result


def upload(api, endpoint: str, attachments: dict) -> dict:
    result = {}
    for slot, files in attachments.items():
        refs = []
        for name, mime, data in files:
            policy = api.ctx.request(
                "POST", endpoint + "/media/presign", payload={"size": len(data), "mimeType": mime}, retry=False
            )
            parts = urlsplit(policy["url"])
            check(
                parts.scheme in ("http", "https") and parts.hostname and parts.username is None, "Invalid upload URL."
            )
            with requests.Session() as storage:
                storage.trust_env = False
                response = storage.post(
                    policy["url"],
                    data=policy["fields"],
                    files={"file": (name or "file", data, mime)},
                    timeout=10,
                    allow_redirects=False,
                )
                check(200 <= response.status_code < 300, "Media upload failed.")
            item = {"key": policy["key"], "mimeType": mime}
            if name:
                item["name"] = name
            refs.append(item)
        result[slot] = refs
    return result
