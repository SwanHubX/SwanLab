"""The public evaluation lifecycle, independent of the training Run."""

from __future__ import annotations

import re
from dataclasses import replace
from functools import wraps
from threading import RLock
from typing import Callable, Mapping, Sequence, TypeVar, cast
from uuid import uuid4

from .._resources import Invalid, check, identifier, integer, label, sample_key, warn
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from ..internal.settings import Settings
from ..lineage import run_info
from . import _media
from ._client import Client
from ._scores import Aggregate, Mean, Score, scalar, text
from ._transport import resolve_settings
from ._writer import Writer

F = TypeVar("F", bound=Callable)


def _record(method: F) -> F:
    @wraps(method)
    def guarded(ev: Evaluation, /, *args, **kwargs):
        with ev._lock:
            if ev.status != "RUNNING" and method.__name__ != "finish":
                return False
            try:
                return method(ev, *args, **kwargs)
            except Exception as exc:
                ev.last_warning = warn(method.__name__, exc)
                if method.__name__ in ("log", "report"):
                    ev.dropped += 1
                return False

    return cast(F, guarded)


def _metric_names(names) -> tuple[str, ...]:
    check(isinstance(names, (tuple, list, Mapping)) and 1 <= len(names) <= 100, "Provide 1 to 100 metrics.")
    check(len(set(names)) == len(names), "Provide unique metrics in order.")
    check(all(label(k).strip("./") == k and len(k.encode()) <= 128 for k in names), "Invalid metric name.")
    return tuple(names)


class Evaluation:
    """One evaluation returned by swanlab.eval.init. Only explicit calls send data."""

    def __init__(self):
        self.status = "FAILED"
        self.error: str | None = None
        self.last_warning: str | None = None
        self.eval_id: str | None = None
        self.name: str | None = None
        self.run_id: str | None = None
        self.run_name: str | None = None
        self.step: int | None = None
        self.dataset_cuid: str | None = None
        self.checkpoint_id: str | None = None
        self.url: str | None = None
        self.lineage_url: str | None = None
        self.dropped = 0
        self.summary: dict[str, Aggregate] = {}
        self._lock = RLock()
        self._writer: Writer | None = None
        self._api: Client | None = None
        self._metrics: tuple[str, ...] = ()
        self._dynamic = False
        self._means: dict[str, Mean] = {}
        self._ids: set[str] = set()
        self._max_samples: int | None = None
        self._values: dict[str, Aggregate] = {}

    @property
    def metrics(self) -> tuple[str, ...]:
        return self._metrics

    def _close(self):
        try:
            if self._api:
                self._api.close()
        except Exception as exc:
            warn("close", exc)
        self._api = self._writer = None
        self._ids.clear()
        self._values.clear()
        self._means.clear()

    def _fail(self, operation: str, error: Exception) -> bool:
        self.status = "FAILED"
        self.error = warn(operation, error)
        if self.eval_id:
            self.error += " Check the remote status using eval_id."
        try:
            if self._writer:
                self._writer.fail()
        except Exception as exc:
            warn("confirm failure", exc)
        finally:
            self._close()
        return False

    def _new_metrics(self, data: Mapping) -> tuple[str, ...]:
        check(isinstance(data, Mapping), "Provide a dictionary of metric names and values.")
        added = tuple(name for name in _metric_names(data) if name not in self._means)
        check(self._dynamic or not added, "Unknown metric. Omit metrics in init() to discover names automatically.")
        check(len(self._metrics) + len(added) <= 100, "Use at most 100 metrics.")
        return added

    def _register(self, added: tuple[str, ...]):
        if added and self._writer:
            self._writer.register_metrics(self._metrics, added)
            self._metrics += added
            self._means.update((name, Mean()) for name in added)

    @_record
    def log(self, data: Mapping, *, sample_id: str, output=None, media=None, flush: bool = False) -> bool:
        """Count a sample and queue its details if within the limit. Use a unique ID per call."""
        key = sample_key(sample_id)
        check(key not in self._ids, "Sample already counted in the mean.")
        check(isinstance(flush, bool), "flush must be a boolean.")
        added = self._new_metrics(data)
        values = {name: Score.parse(value) for name, value in data.items()}
        keep = self._max_samples is None or len(self._ids) < self._max_samples
        attachments = None
        if keep:
            if output is not None:
                output = text(str(output) if type(output) in (bool, int, float) else output)
            if media is not None:
                attachments = _media.snapshot(media)
        try:
            self._register(added)
            if keep and self._writer:
                self._writer.add(key, values, output, attachments)
                self._ids.add(key)
            if flush and self._writer:
                self._writer.flush()
            for name, score in values.items():
                self._means[name].add(score)
        except Exception as exc:
            return self._fail("log", exc)
        return True

    @_record
    def report(self, data: Mapping, count: int | None = None) -> bool:
        """Set final values for any subset of metrics. The last explicit value wins."""
        added = self._new_metrics(data)
        updates = {}
        for name, value in data.items():
            item = value if isinstance(value, Aggregate) else Aggregate(scalar(value))
            if count is not None:
                item = replace(item, reported=count)
            updates[name] = Aggregate.from_row(item.wire(name))
        try:
            self._register(added)
        except Exception as exc:
            return self._fail("report", exc)
        self._values.update(updates)
        return True

    @_record
    def finish(self) -> bool:
        """Publish all aggregates and confirm completion at most once."""
        if self.status != "RUNNING":
            return self.status == "FINISHED"
        try:
            check(self._metrics, "Call log() or report() before finishing.")
            self.summary = {
                name: self._values[name] if name in self._values else self._means[name].result()
                for name in self._metrics
            }
            if self._writer:
                self._writer.finish(self.summary)
        except Exception as exc:
            return self._fail("finish", exc)
        self.status = "FINISHED"
        self._close()
        return True

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        with self._lock:
            if exc_type is None:
                self.finish()
            elif self.status == "RUNNING":
                self._fail("evaluation", Invalid("Interrupted by caller."))


def _open(func: F) -> F:
    @wraps(func)
    def guarded(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except Exception as exc:
            failed = Evaluation()
            failed._fail("init", exc)
            return failed

    return cast(F, guarded)


@_open
def init(
    project: str | None = None,
    workspace: str | None = None,
    name: str | None = None,
    dataset: Dataset | None = None,
    checkpoint: Checkpoint | None = None,
    run=None,
    step: int | None = None,
    metrics: Sequence[str] | None = None,
    rule: str | None = None,
    mode: str | None = None,
    settings: Settings | dict | None = None,
) -> Evaluation:
    """Start an online evaluation. Link training only when a run or checkpoint is supplied."""
    if not isinstance(dataset, Dataset) or dataset.error:
        raise Invalid("Expected a valid Dataset.")
    check(checkpoint is None or isinstance(checkpoint, Checkpoint) and not checkpoint.error, "Invalid checkpoint.")
    if name is not None:
        label(name)
    if rule is not None:
        check(re.fullmatch(r"[^@\s]+@[^@\s]+", label(rule)) and len(rule.encode()) <= 128, "Use rule='name@version'.")
    ev = Evaluation()
    ev._dynamic = metrics is None
    ev._metrics = _metric_names(metrics) if metrics is not None else ()
    ev._means = {key: Mean() for key in ev._metrics}
    owner = checkpoint._owner if checkpoint else None
    run_id = None
    if isinstance(run, str):
        run_id = run
    elif run is not None:
        info = run_info(run)
        check(
            not owner or (owner.project_id, owner.run_id, owner.host) == (info.project_id, info.run_id, info.host),
            "Checkpoint belongs to another training run.",
        )
        owner = info
    if owner:
        check(run_id is None or run_id == owner.run_id, "Checkpoint belongs to another training run.")
        run_id = owner.run_id
        check(project in (None, owner.project) and workspace in (None, owner.workspace), "Project mismatch.")
        project, workspace = owner.project, owner.workspace
    ev.run_id = identifier(run_id) if run_id is not None else None
    ev.step = integer(step) if step is not None else checkpoint.step if checkpoint else None
    ev.checkpoint_id = checkpoint.id if checkpoint else None
    check(step is None or run_id or checkpoint, "A step requires a run or a checkpoint.")
    check(checkpoint is None or checkpoint.step in (None, ev.step), "Checkpoint step mismatch.")
    check(checkpoint is None or ev.checkpoint_id or ev.run_id, "A new checkpoint requires its producing run.")

    config, options = resolve_settings(settings, owner)
    check((config.mode if mode is None else mode) == "online", "Evaluations require online mode.")
    limit = config.eval.max_samples
    check(limit is None or limit >= 0, "eval.max_samples must be a nonnegative integer or None.")
    ev._max_samples = limit
    project = config.project.name if project is None else project
    workspace = config.project.workspace if workspace is None else workspace
    if not workspace or not project:
        raise Invalid("Specify workspace and project.")
    try:
        api = ev._api = Client(workspace=workspace, project=project, **options)
        check(not owner or api.project_id == owner.project_id, "Training project identity mismatch.")
        ev.eval_id = uuid4().hex
        ev.url = f"{api.url}/evals/{ev.eval_id}"
        ev.lineage_url = api._focus(f"eval:{ev.eval_id}")
        ev._writer = Writer(api, ev.eval_id)
        saved = ev._writer.create(
            data=dataset,
            name=name,
            metrics=ev._metrics,
            rule=rule,
            run_id=ev.run_id,
            step=ev.step,
            checkpoint=checkpoint,
        )
        ev.name = saved.name
        ev.run_id, ev.run_name, ev.step = saved.run_id, saved.run_name, saved.step
        ev.dataset_cuid, ev.checkpoint_id = saved.dataset_cuid, saved.checkpoint_id
        ev.status = "RUNNING"
    except Exception as exc:
        ev._fail("init", exc)
    return ev
