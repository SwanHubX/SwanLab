"""Explicit training resource links, isolated from the global training command lock."""

from __future__ import annotations

from threading import RLock
from typing import Iterable

from swanlab.sdk.internal.eval.diagnostics import warn
from swanlab.sdk.internal.eval.resources import Checkpoint, Dataset
from swanlab.sdk.internal.eval.source import TrainingSource
from swanlab.sdk.internal.eval.validation import check
from swanlab.sdk.internal.pkg import fork

from .guard import on_command_error

_lock = RLock()


def _reset_lock():
    global _lock
    _lock = RLock()


fork.register(_reset_lock)


def _failed(error: Exception) -> bool:
    warn("link", error)
    return False


@on_command_error(_failed)
def link(run, *, inputs: Iterable[Dataset | Checkpoint] = (), outputs: Iterable[Checkpoint] = ()) -> bool:
    """Report training resources one at a time. A failed call can be retried with the same arguments."""
    with _lock:
        _link(run, tuple(inputs), tuple(outputs))
    return True


def _link(run, inputs: tuple[Dataset | Checkpoint, ...], outputs: tuple[Checkpoint, ...]):
    check(getattr(run, "alive", True), "Only active runs can report training lineage.")
    check(inputs or outputs, "Provide at least one input or output.")
    for resource in inputs:
        check(isinstance(resource, (Dataset, Checkpoint)) and not resource.error, "Invalid training input.")
        if isinstance(resource, Checkpoint):
            check(resource.id, "Link the source checkpoint to its producing run first.")
    for weight in outputs:
        check(
            isinstance(weight, Checkpoint) and not weight.error and weight.step is not None,
            "Expected an output checkpoint with a name and step from this run.",
        )

    source = TrainingSource(run)
    with source.connect(host=source.host) as api:
        owner = source.resolve(api)
        check(api.project_id == owner.project_id, "Training project identity mismatch.")
        for resource in inputs:
            if isinstance(resource, Checkpoint) and resource._owner:
                producer = resource._owner
                check(
                    producer.project_id == owner.project_id
                    and producer.host == owner.host
                    and producer.run_id != owner.run_id,
                    "The initial checkpoint must come from another run in the same project.",
                )
        for weight in outputs:
            check(weight._owner in (None, owner), "Output checkpoint belongs to another training run.")

        for resource in inputs:
            if isinstance(resource, Checkpoint):
                # link() only adds inputs. A retry must never replace a different initial checkpoint.
                api._link_resource(
                    owner.run_id, "setInitialCheckpoint", checkpointId=resource.id, expectedCheckpointId=None
                )
            elif resource.id is not None:
                api._link_resource(owner.run_id, "linkDataset", datasetCuid=resource.id)
            else:
                api._link_resource(owner.run_id, "linkDataset", dataset=resource._metadata())
        for weight in outputs:
            weight._bind(owner, api._link_resource(owner.run_id, "registerCheckpoint", **weight._metadata()))
