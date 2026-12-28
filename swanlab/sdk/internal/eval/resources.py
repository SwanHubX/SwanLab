"""Project metadata and a read-only adapter to the training core."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from swanlab.sdk.internal.core_python import client as training
from swanlab.sdk.typings.eval import Paths, RunInfo

from .diagnostics import declaration
from .transport import origin
from .validation import Invalid, check, identifier, integer, label, parse_paths


def run_info(run) -> RunInfo:
    """Return the bound experiment CUID, distinct from the user-assigned run.id."""
    # Isolate the Python Core adapter here. Other cores may not expose an experiment CUID.
    context = getattr(getattr(run, "_core", None), "_run_ctx", None)
    settings = getattr(getattr(getattr(run, "_ctx", None), "config", None), "settings", None)
    if context is None:
        workspace, project = getattr(run, "workspace", None), getattr(run, "project", None)
        project_id, run_id = getattr(run, "project_id", None), getattr(run, "experiment_id", None)
    else:
        check(getattr(run, "mode", None) == "online", "An online training run is required.")
        workspace, project = context.username, context.project
        project_id, run_id = context.project_id, context.experiment_id
    if not workspace or not project or not project_id or not run_id:
        raise Invalid("No server identity. Supply an existing experiment CUID.")
    active = training._default_client
    host = (
        getattr(settings, "api_host", None) or getattr(active, "base_url", None) or getattr(active, "_base_url", None)
    )
    web = getattr(settings, "web_host", None)
    return RunInfo(
        label(workspace),
        label(project),
        identifier(project_id),
        identifier(run_id),
        origin(host) if host else None,
        origin(web) if web else None,
    )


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
