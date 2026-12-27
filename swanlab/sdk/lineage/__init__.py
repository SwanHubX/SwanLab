"""Read-only training identity adapter and opt-in training lineage reports."""

from __future__ import annotations

from dataclasses import dataclass
from functools import wraps
from threading import RLock
from typing import Any, Callable, Iterable, TypeVar, cast

from .._resources import Invalid, check, identifier, label, origin, warn
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from ..internal.core_python import client as training

__all__ = ["link", "run_info", "RunInfo"]

_lock = RLock()
F = TypeVar("F", bound=Callable)


@dataclass(frozen=True)
class RunInfo:
    """Server-side identity only. Keeping a checkpoint never keeps the Run or its credentials alive."""

    workspace: str
    project: str
    project_id: str
    run_id: str
    host: str | None = None
    web_host: str | None = None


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


def _guard(func: F) -> F:
    @wraps(func)
    def guarded(*args, **kwargs):
        try:
            with _lock:
                return func(*args, **kwargs)
        except Exception as exc:
            warn("link", exc)
            return False

    return cast(F, guarded)


@_guard
def link(run, *, inputs: Iterable[Dataset | Checkpoint] = (), outputs: Iterable[Checkpoint] = ()) -> bool:
    """Report training resources one at a time. A failed call can be retried with the same arguments."""
    from ..eval import Client

    check(getattr(run, "alive", True), "Only active runs can report training lineage.")
    owner = run_info(run)
    inputs, outputs = tuple(inputs), tuple(outputs)
    check(inputs or outputs, "Provide at least one input or output.")
    for resource in inputs:
        check(isinstance(resource, (Dataset, Checkpoint)) and not resource.error, "Invalid training input.")
        if isinstance(resource, Checkpoint):
            source = resource._owner
            check(resource.id, "Link the source checkpoint to its producing run first.")
            check(
                not source
                or (
                    source.project_id == owner.project_id
                    and source.host == owner.host
                    and source.run_id != owner.run_id
                ),
                "The initial checkpoint must come from another run in the same project.",
            )
    for weight in outputs:
        check(
            isinstance(weight, Checkpoint)
            and not weight.error
            and weight.step is not None
            and weight._owner in (None, owner),
            "Expected an output checkpoint with a name and step from this run.",
        )

    with Client(workspace=owner.workspace, project=owner.project, host=owner.host) as api:
        check(api.project_id == owner.project_id, "Training project identity mismatch.")

        def report(action: str, **fields: Any) -> str:
            row = api.ctx.request(
                "PATCH", f"{api.base}/runs/{owner.run_id}/lineage", payload=dict(action=action, **fields)
            )
            key = "datasetVersionCuid" if action == "linkDataset" else "checkpointId"
            uid = identifier(row[key])
            check(
                row["runId"] == owner.run_id and row["action"] == action and fields.get(key, uid) == uid,
                "Training lineage acknowledgement mismatch.",
            )
            return uid

        for resource in inputs:
            if isinstance(resource, Checkpoint):
                # link() only adds inputs. A retry must never replace a different initial checkpoint.
                report("setInitialCheckpoint", checkpointId=resource.id, expectedCheckpointId=None)
            elif resource.digest:
                dataset: dict[str, Any] = dict(
                    datasetName=resource.name, datasetVersion=resource.version, manifestDigest=resource.digest
                )
                if resource.size is not None:
                    dataset["targetSamples"] = resource.size
                report("linkDataset", dataset=dataset)
            else:
                version = api.dataset(resource.name, resource.version)
                check(
                    version.target_samples is None or resource.size in (None, version.target_samples),
                    "Registered dataset size mismatch.",
                )
                report("linkDataset", datasetVersionCuid=version.dataset_version_cuid)
        for weight in outputs:
            fields: dict[str, Any] = dict(name=weight.name, step=weight.step)
            if weight.path is not None:
                fields["filePath"] = weight.path
            weight._bind(owner, report("registerCheckpoint", **fields))
    return True
