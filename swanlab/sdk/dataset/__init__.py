"""Dataset declarations. No data file is opened or uploaded."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from .._resources import Invalid, Paths, check, declaration, identifier, integer, label, parse_paths

__all__ = ["Dataset"]


@dataclass(frozen=True, init=False)
class Dataset:
    """Declare metadata by project-local name, or reference an existing dataset by ID."""

    name: str | None = None
    size: int | None = None
    id: str | None = None
    error: str | None = None
    _paths: tuple[str, ...] | None = field(default=None, repr=False)

    @declaration
    def __init__(
        self, name: str | None = None, path: Paths | None = None, size: int | None = None, *, id: str | None = None
    ):
        if id is not None:
            check(name is None and size is None and path is None, "Use the dataset ID alone.")
            object.__setattr__(self, "id", identifier(id))
            return
        if name is None:
            raise Invalid("Provide a dataset name.")
        object.__setattr__(self, "name", label(name))
        object.__setattr__(self, "_paths", parse_paths(path))
        if size is not None:
            object.__setattr__(self, "size", integer(size))

    @property
    def paths(self) -> list[str] | None:
        """None leaves the registered paths unchanged. An empty list clears them."""
        return list(self._paths) if self._paths is not None else None

    def _metadata(self, *, path_field: str = "paths") -> dict[str, Any]:
        if self.id is not None:
            return {"datasetCuid": self.id}
        fields: dict[str, Any] = {"datasetName": self.name}
        if self._paths is not None:
            fields[path_field] = self.paths
        if self.size is not None:
            fields["targetSamples"] = self.size
        return fields
