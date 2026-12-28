"""Checkpoint metadata. Files are never opened or uploaded."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from .._resources import Invalid, Paths, check, declaration, identifier, integer, label, parse_paths

if TYPE_CHECKING:
    from ..lineage import RunInfo

__all__ = ["Checkpoint"]


@dataclass(frozen=True, init=False, eq=False)
class Checkpoint:
    """Use a name and step for a new checkpoint, or an ID for a registered one."""

    name: str | None = None
    step: int | None = None
    _paths: tuple[str, ...] | None = field(default=None, repr=False)
    id: str | None = None
    error: str | None = None
    _owner: RunInfo | None = field(default=None, repr=False)

    @declaration
    def __init__(
        self,
        name: str | None = None,
        step: int | None = None,
        path: Paths | None = None,
        *,
        id: str | None = None,
    ):
        if id is not None:
            check(name is None and step is None and path is None, "Use the checkpoint ID alone.")
            object.__setattr__(self, "id", identifier(id))
            return
        if name is None or step is None:
            raise Invalid("Provide a checkpoint name and step.")
        object.__setattr__(self, "name", label(name))
        object.__setattr__(self, "step", integer(step))
        object.__setattr__(self, "_paths", parse_paths(path))

    @property
    def paths(self) -> list[str] | None:
        return list(self._paths) if self._paths is not None else None

    def _metadata(self) -> dict:
        fields: dict = dict(name=self.name, step=self.step)
        if self._paths is not None:
            fields["paths"] = self.paths
        return fields

    @property
    def run_id(self) -> str | None:
        return self._owner.run_id if self._owner else None

    def _bind(self, owner: RunInfo, checkpoint_id: str | None = None) -> None:
        check(self._owner in (None, owner), "Checkpoint belongs to another run.")
        if checkpoint_id is not None:
            check(self.id in (None, checkpoint_id), "Checkpoint ID mismatch.")
            object.__setattr__(self, "id", checkpoint_id)
        object.__setattr__(self, "_owner", owner)
