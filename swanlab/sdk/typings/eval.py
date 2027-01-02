"""Resource declarations and training identity."""

from __future__ import annotations

from dataclasses import dataclass
from os import PathLike
from typing import Sequence, Union

PathValue = Union[str, PathLike[str]]
Paths = Union[PathValue, Sequence[PathValue]]


@dataclass(frozen=True)
class RunInfo:
    """Server-side identity only. Keeping a checkpoint never keeps the Run or its credentials alive."""

    workspace: str
    project: str
    project_id: str
    run_id: str
    host: str | None = None
    web_host: str | None = None
