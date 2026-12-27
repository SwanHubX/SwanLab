"""Read-only training identity adapter and opt-in config declarations."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from functools import wraps
from threading import RLock
from typing import Any, Callable, Iterable, TypeVar, cast
from uuid import NAMESPACE_URL, uuid5
from weakref import WeakValueDictionary

from .._resources import Invalid, check, identifier, integer, label, origin, warn
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from ..internal.core_python import client as training

__all__ = ["link", "run_info", "RunInfo"]

LINEAGE_KEY = "swanlab_lineage_v1"
_lock = RLock()
# Config is an unhashable mapping. Keep only a weak reference to failed updates,
# never the Run, settings or a second copy of the training config.
_pending: WeakValueDictionary[int, Any] = WeakValueDictionary()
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


def _unique(pairs):
    result = dict(pairs)
    check(len(result) == len(pairs), "Duplicate JSON keys in the training declaration.")
    return result


def _key(item: dict) -> tuple:
    if item["kind"] == "dataset":
        return ("dataset", item["name"], item["version"])
    return ("checkpoint", item.get("step"))


def decode(raw: str, project_id: str, run_id: str) -> dict:
    """Reject ambiguous documents and fields that this SDK cannot round-trip safely."""
    check(isinstance(raw, str) and len(raw.encode()) <= 32768, "Training declaration exceeds 32 KiB or is malformed.")
    doc = json.loads(raw, object_pairs_hook=_unique)
    check(set(doc) == {"schema", "revision", "projectId", "runId", "inputs", "outputs"})
    check(integer(doc["schema"]) == 1 and integer(doc["revision"]) >= 1)
    check(doc["projectId"] == project_id and doc["runId"] == run_id, "Training declaration belongs to a different run.")
    seen: set[tuple] = set()
    ids: set[str] = set()
    for group in ("inputs", "outputs"):
        check(isinstance(doc[group], list))
        for item in doc[group]:
            key = _key(item)
            check(key not in seen, "Duplicate training declaration.")
            seen.add(key)
            if "localId" in item:
                check(re.fullmatch("[a-f0-9]{32}", item["localId"]))
            if "checkpointId" in item:
                identifier(item["checkpointId"])
            if group == "outputs":
                check(item["kind"] == "checkpoint" and set(item) <= {"kind", "step", "localId", "name", "checkpointId"})
                label(item["name"])
                integer(item["step"])
            elif item["kind"] == "dataset":
                check(
                    item["role"] == "train"
                    and set(item)
                    <= {"kind", "role", "name", "version", "digest", "targetSamples", "localId", "datasetVersionCuid"}
                )
                check(
                    item["digest"]
                    and not Dataset(
                        item["name"], item["version"], size=item.get("targetSamples"), digest=item["digest"]
                    ).error
                )
                if "datasetVersionCuid" in item:
                    identifier(item["datasetVersionCuid"])
            else:
                check(
                    item["kind"] == "checkpoint"
                    and item["role"] == "init"
                    and set(item) <= {"kind", "role", "ownerRunId", "checkpointId", "localId"}
                )
                check(identifier(item["ownerRunId"]) != run_id and ("localId" in item or "checkpointId" in item))
                continue
            check(item["localId"] not in ids)
            ids.add(item["localId"])
    return doc


def _initial(weight: Checkpoint, owner: RunInfo) -> dict:
    source = weight._owner
    if weight.id and not source:
        from ..eval import Client

        with Client(project=owner.project, workspace=owner.workspace, host=owner.host) as api:
            check(api.project_id == owner.project_id)
            source = RunInfo(
                owner.workspace, owner.project, owner.project_id, api.checkpoint(weight).run_id, owner.host
            )
    if not source:
        raise Invalid("Link the source checkpoint to its producing run first.")
    check(
        source.project_id == owner.project_id and source.host == owner.host and source.run_id != owner.run_id,
        "The initial checkpoint must come from another run in the same project.",
    )
    reference = {"checkpointId": weight.id} if weight.id else {"localId": weight._local_id}
    return dict(kind="checkpoint", role="init", ownerRunId=source.run_id, **reference)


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
    """Merge input datasets, an optional initial checkpoint and produced checkpoints into run.config."""
    check(getattr(run, "alive", True), "Only active runs can update their training config.")
    owner = run_info(run)
    config = run.config
    original = config.get(LINEAGE_KEY)
    doc = (
        decode(original, owner.project_id, owner.run_id)
        if LINEAGE_KEY in config
        else {
            "schema": 1,
            "revision": 0,
            "projectId": owner.project_id,
            "runId": owner.run_id,
            "inputs": [],
            "outputs": [],
        }
    )
    entries = {_key(item): item for group in ("inputs", "outputs") for item in doc[group]}
    before = len(entries)
    bindings: dict[Checkpoint, str] = {}

    def add(group: str, item: dict) -> dict:
        key = _key(item)
        if key in entries:
            previous = entries[key]
            check(all(previous.get(k) == v for k, v in item.items()), "Conflicting dataset or checkpoint declaration.")
            return previous
        if item.get("role") != "init":
            identity = [LINEAGE_KEY, owner.project_id, owner.run_id, *key, item.get("digest", item["name"])]
            item["localId"] = uuid5(NAMESPACE_URL, json.dumps(identity, separators=(",", ":"))).hex
        doc[group].append(item)
        entries[key] = item
        return item

    supplied = False
    for resource in inputs:
        supplied = True
        if isinstance(resource, Dataset):
            check(not resource.error and resource.digest, "Training datasets require rows or a manifest digest.")
            item: dict[str, Any] = dict(
                kind="dataset", role="train", name=resource.name, version=resource.version, digest=resource.digest
            )
            if resource.size is not None:
                item["targetSamples"] = resource.size
            add("inputs", item)
        elif isinstance(resource, Checkpoint) and not resource.error:
            add("inputs", _initial(resource, owner))
        else:
            check(False, "Expected a Dataset or an initial Checkpoint.")
    for weight in outputs:
        supplied = True
        check(
            isinstance(weight, Checkpoint) and not weight.error and not weight.id and weight._owner in (None, owner),
            "Expected an output checkpoint with a name and step from this run.",
        )
        item = add("outputs", dict(kind="checkpoint", name=weight.name, step=weight.step))
        bindings[weight] = item["localId"]
    check(supplied, "Provide at least one input or output.")
    if len(entries) != before:
        doc["revision"] += 1
        encoded = json.dumps(doc, ensure_ascii=False, separators=(",", ":"))
        decode(encoded, owner.project_id, owner.run_id)
    elif _pending.get(id(config)) is config:
        encoded = original
    else:
        encoded = None
    if encoded is not None:
        try:
            config.update({LINEAGE_KEY: encoded})
        except Exception:
            # Config.update mutates memory before emitting the event. Retry the
            # current snapshot on the next link even if no entries are added.
            if config.get(LINEAGE_KEY) == encoded:
                try:
                    _pending[id(config)] = config
                except TypeError:
                    # A custom mapping without weak references must be restored.
                    if original is None:
                        config.pop(LINEAGE_KEY)
                    else:
                        config[LINEAGE_KEY] = original
            raise
        _pending.pop(id(config), None)
    for weight, local_id in bindings.items():
        weight._bind(owner, local_id)
    return True
