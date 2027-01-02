"""Validation for project resources and evaluation requests."""

from __future__ import annotations

import re
from os import PathLike, fspath
from urllib.parse import quote, unquote, urlsplit

from swanlab.sdk.internal.pkg.constraints import ta_run_id
from swanlab.sdk.typings.eval import Paths


class Invalid(ValueError):
    """Only use static strings here. These diagnostics reach the user's logs."""


def check(ok, message: str = "Invalid resource declaration.") -> None:
    if not ok:
        raise Invalid(message)


def label(value: str, limit: int = 128) -> str:
    check(isinstance(value, str) and value and value == value.strip(), "Provide a nonempty name without outer spaces.")
    check(value.isprintable() and len(value.encode("utf-16-be")) <= 2 * limit, "Invalid characters or length.")
    return value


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


def eval_slug(value: str) -> str:
    """Use the training ID constraints without rewriting the project's lookup key."""
    try:
        value = ta_run_id.validate_python(value, strict=True)
    except ValueError:
        raise Invalid("Use an evaluation ID of 1 to 512 characters following the run ID rules.") from None
    check(not value.isspace() and value not in (".", ".."), "Evaluation IDs cannot be blank, '.' or '..'.")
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


def paging(page, size, *, any_size=False) -> dict:
    check(integer(page) > 0 and 1 <= integer(size) <= 100, "Invalid page number or page size.")
    check(any_size or size in (10, 12, 15, 20, 24, 27, 50, 100), "Invalid project page size.")
    return {"page": page, "size": size}
