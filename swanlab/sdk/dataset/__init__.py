"""In-memory dataset manifests and references to existing versions."""

from __future__ import annotations

import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from decimal import Decimal
from typing import Any, Iterable, Mapping

from .._resources import check, declaration, integer, label, sample_key

__all__ = ["Dataset"]


def _canonical(value: Any) -> str:
    """Canonical JSON with UTF-16 object key ordering and ECMAScript number formatting."""
    if isinstance(value, Mapping):
        check(all(isinstance(k, str) for k in value), "JSON object keys must be strings.")
        keys = sorted(value, key=lambda k: k.encode("utf-16-be"))
        return "{" + ",".join(_canonical(k) + ":" + _canonical(value[k]) for k in keys) + "}"
    if isinstance(value, list):
        return "[" + ",".join(map(_canonical, value)) + "]"
    if type(value) is float:
        check(math.isfinite(value), "Non-finite numbers are not valid in a manifest.")
        if not value:
            return "0"
        if 1e-6 <= abs(value) < 1e21:
            return format(Decimal(repr(value)), "f").removesuffix(".0")
        return repr(value).replace("e-0", "e-")
    if type(value) is int:
        check(abs(value) < 2**53, "Manifest integers must fit the JSON safe range.")
    return json.dumps(value, ensure_ascii=False, allow_nan=False)


@dataclass(frozen=True, init=False)
class Dataset:
    """Declare a version by rows, SHA-256 digest, or a registered name and version."""

    name: str = ""
    version: str = ""
    size: int | None = None
    digest: str | None = None
    error: str | None = None
    _lines: dict[str, bytes] = field(default_factory=dict, repr=False, compare=False)

    @declaration
    def __init__(
        self,
        name: str,
        version: str,
        *,
        size: int | None = None,
        digest: str | None = None,
        rows: Iterable[Mapping[str, Any]] | None = None,
    ):
        label(name)
        label(version)
        check(version == " ".join(version.split()), "Use a normalized version without repeated whitespace.")
        if size is not None:
            integer(size)
        if digest is not None:
            check(re.fullmatch("[0-9a-f]{64}", digest), "Provide the lowercase SHA-256 digest of the manifest.")
        lines: dict[str, bytes] = {}
        if rows is not None:
            for item in rows:
                check(
                    isinstance(item, Mapping) and set(item) in ({"id", "input"}, {"id", "input", "target"}),
                    "Each row requires id, input and optionally target.",
                )
                key = sample_key(item["id"])
                check(key not in lines, "Duplicate sample ID in the manifest.")
                lines[key] = (_canonical(item) + "\n").encode()
            check(lines and size in (None, len(lines)), "Empty manifest or inconsistent dataset size.")
            content = hashlib.sha256()
            for key in sorted(lines):
                content.update(lines[key])
            check(digest in (None, content.hexdigest()), "Digest does not match the supplied rows.")
            size, digest = len(lines), content.hexdigest()
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "version", version)
        object.__setattr__(self, "size", size)
        object.__setattr__(self, "digest", digest)
        object.__setattr__(self, "_lines", lines)

    @property
    def rows(self) -> tuple[dict, ...]:
        """Return independent copies in the input order."""
        return tuple(json.loads(line) for line in self._lines.values()) if not self.error else ()

    def __contains__(self, sample_id: str) -> bool:
        return not self.error and (not self._lines or sample_id in self._lines)
