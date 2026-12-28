"""Validation shared by metadata, lineage and evaluation reporting."""

from __future__ import annotations

import logging
import re
import time
from functools import wraps
from os import PathLike, fspath
from threading import Lock
from typing import Callable, Sequence, TypeVar, Union, cast
from urllib.parse import quote, unquote, urlsplit

import requests

from swanlab.exceptions import ApiError, AuthenticationError

_log = logging.getLogger("swanlab.eval")
_last_warning: dict[str, float] = {}
_lock = Lock()


class Invalid(ValueError):
    """Only use static strings here. These diagnostics reach the user's logs."""


def check(ok, message: str = "Invalid resource declaration.") -> None:
    if not ok:
        raise Invalid(message)


def warn(operation: str, error: Exception) -> str:
    # Service responses, validation inputs and custom exception text can all contain secrets.
    if isinstance(error, Invalid):
        reason = str(error)
    elif isinstance(error, AuthenticationError):
        reason = "SwanLab authentication failed. Check your API host and key."
    elif isinstance(error, ApiError):
        status = getattr(error.response, "status_code", 0)
        reason = {
            401: "SwanLab authentication failed.",
            403: "Check project permissions.",
            404: "Check the project, run and resource identifiers and server support for this API.",
            409: "Resource conflict. Check the dataset or checkpoint on the server.",
        }.get(status, "Request rejected by the service.")
    elif isinstance(error, (requests.RequestException, TimeoutError)):
        reason = "Check the network connection and service availability."
    else:
        reason = "Check the arguments and service configuration."
    message = f"SwanLab {operation} failed. {reason}"
    try:
        now = time.monotonic()
        with _lock:
            if now - _last_warning.get(message, -60) < 60:
                return message
            _last_warning[message] = now
        _log.warning(message)
    except Exception:
        pass
    return message


F = TypeVar("F", bound=Callable)


def declaration(init: F) -> F:
    """Include Python argument binding in the non-throwing constructor boundary."""

    @wraps(init)
    def create(obj, /, *args, **kwargs):
        try:
            init(obj, *args, **kwargs)
        except Exception as exc:
            object.__setattr__(obj, "error", warn(type(obj).__name__, exc))

    return cast(F, create)


def label(value: str, limit: int = 128) -> str:
    check(isinstance(value, str) and value and value == value.strip(), "Provide a nonempty name without outer spaces.")
    check(value.isprintable() and len(value.encode("utf-16-be")) <= 2 * limit, "Invalid characters or length.")
    return value


PathValue = Union[str, PathLike[str]]
Paths = Union[PathValue, Sequence[PathValue]]


_CREDENTIAL_ASSIGNMENT = re.compile(
    r"(?:token|password|passwd|authorization|auth[-_.]?key|api[-_.]?key|secret(?:[-_.]?(?:access[-_.]?)?key)?|"
    r"private[-_.]?key|access[-_.]?key(?:[-_.]?id)?|signature|credentials?|sig)\s*=",
    re.IGNORECASE,
)


def parse_paths(value: Paths | None) -> tuple[str, ...] | None:
    if value is None:
        return None
    items = [value] if isinstance(value, (str, PathLike)) else value
    check(isinstance(items, (list, tuple)), "Provide a path or a list of paths.")
    check(len(items) <= 1000, "Use at most 1000 resource paths.")
    paths = []
    for item in items:
        path = label(fspath(item), 4096)
        # Paths are visible to project members. Never resolve them or include signed URLs.
        decoded = path
        for _ in range(4):
            check(
                "?" not in decoded
                and "#" not in decoded
                and urlsplit(decoded).username is None
                and not _CREDENTIAL_ASSIGNMENT.search(decoded),
                "Resource paths cannot contain credentials or signed parameters.",
            )
            if "%" not in decoded:
                break
            decoded = unquote(decoded)
        paths.append(path)
    return tuple(paths)


def identifier(value: str) -> str:
    check(isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_-]{1,128}", value), "Invalid resource ID.")
    return value


def integer(value: int) -> int:
    check(type(value) is int and 0 <= value < 2**31, "Expected a nonnegative 32-bit integer.")
    return value


def sample_key(value: str) -> str:
    check(isinstance(value, str) and value and len(value.encode()) <= 64, "Sample IDs must be 1 to 64 UTF-8 bytes.")
    check(not re.search(r"[\x00-\x1f\x7f-\x9f]", value), "Sample IDs cannot contain control characters.")
    return value


def segment(value: str) -> str:
    check(value not in (".", ".."), "Invalid path segment.")
    return quote(label(value), safe="")


def origin(value: str) -> str:
    message = "Expected an HTTP(S) service address, optionally ending in /api."
    check(isinstance(value, str) and not re.search(r"[\s\\@?#%]", value), message)
    parts = urlsplit(value)
    check(parts.scheme in ("https", "http") and parts.hostname and parts.path in ("", "/", "/api", "/api/"), message)
    port = parts.port
    host = parts.hostname or ""
    authority = f"[{host}]" if ":" in host else host
    if port is not None and port != (443 if parts.scheme == "https" else 80):
        authority += f":{port}"
    return f"{parts.scheme}://{authority}"
