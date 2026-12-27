"""The public evaluation lifecycle, independent of the training Run."""

from __future__ import annotations

import re
from functools import wraps
from threading import RLock
from typing import Callable, Mapping, Sequence, TypeVar, cast
from uuid import uuid4

from swanlab.exceptions import ApiError

from .._resources import Invalid, check, identifier, integer, label, sample_key, warn
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from ..lineage import run_info
from . import _media
from ._client import Client
from ._scores import Aggregate, Mean, Score, scalar, text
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


class Evaluation:
    """One evaluation returned by swanlab.eval.init. Only explicit calls send data."""

    def __init__(self):
        self.status = "FAILED"
        self.error: str | None = None
        self.last_warning: str | None = None
        self.eval_id: str | None = None
        self.run_id: str | None = None
        self.step: int | None = None
        self.dataset_version_cuid: str | None = None
        self.checkpoint_id: str | None = None
        self.url: str | None = None
        self.lineage_url: str | None = None
        self.dropped = 0
        self.summary: dict[str, Aggregate] = {}
        self._lock = RLock()
        self._writer: Writer | None = None
        self._api: Client | None = None
        self._dataset: Dataset | None = None
        self._metrics: tuple[str, ...] = ()
        self._means: dict[str, Mean] = {}
        self._ids: set[str] = set()
        self._values: dict[str, Aggregate] = {}
        self._record = "outputs"

    def _close(self):
        try:
            if self._api:
                self._api.close()
        except Exception as exc:
            warn("close", exc)
        self._api = self._writer = self._dataset = None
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

    @_record
    def log(self, sample_id: str, *, scores: Mapping, output=None, media=None) -> bool:
        """Accept a complete sample. An invalid sample can be corrected and resubmitted."""
        key = sample_key(sample_id)
        data = self._dataset
        if data is None or key not in data:
            raise Invalid("The sample ID does not occur in the supplied dataset.")
        check(key not in self._ids, "Sample already counted in the mean.")
        check(not self._means or data.size is None or len(self._ids) < data.size, "Dataset size exceeded.")
        check(self._means or self._record != "summary", "Use report() for manual summaries.")
        check(isinstance(scores, Mapping) and set(scores) == set(self._metrics), "Provide every declared metric once.")
        values = {name: Score.parse(scores[name]) for name in self._metrics}
        if self._record != "outputs":
            check(
                output is None and media is None and all(s.reason is None for s in values.values()),
                "Recording output, reasons or media requires record='outputs'.",
            )
        if output is not None:
            output = text(str(output) if type(output) in (bool, int, float) else output)
        attachments = _media.snapshot(media) if media is not None else None
        try:
            if self._writer and self._record != "summary":
                self._writer.add(key, values, output, attachments)
            if self._means:
                self._ids.add(key)
                for name, value in values.items():
                    self._means[name].add(value)
        except Exception as exc:
            return self._fail("log", exc)
        return True

    @_record
    def report(self, metrics: Mapping) -> bool:
        """In manual mode, replace any subset of aggregate metrics as one update."""
        check(
            not self._means and isinstance(metrics, Mapping) and metrics and set(metrics) <= set(self._metrics),
            "Use manual aggregation and report declared metrics.",
        )
        updates = {}
        for name, value in metrics.items():
            item = value if isinstance(value, Aggregate) else Aggregate(scalar(value))
            updates[name] = Aggregate.from_row(item.wire(name))
        self._values.update(updates)
        return True

    @_record
    def flush(self) -> bool:
        """Send any pending sample cells. Aggregate metrics are sent only at finish()."""
        try:
            if self._writer:
                self._writer.flush()
            return True
        except Exception as exc:
            return self._fail("flush", exc)

    @_record
    def finish(self) -> bool:
        """Publish all aggregates and confirm completion at most once."""
        if self.status != "RUNNING":
            return self.status == "FINISHED"
        try:
            if self._means:
                self.summary = {name: value.result() for name, value in self._means.items()}
            else:
                check(set(self._values) == set(self._metrics), "Report all metrics before finishing.")
                self.summary = {name: self._values[name] for name in self._metrics}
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
    *,
    dataset: Dataset,
    metrics: Sequence[str],
    rule: str,
    checkpoint: Checkpoint | None = None,
    run=None,
    run_id: str | None = None,
    step: int | None = None,
    project: str | None = None,
    workspace: str | None = None,
    client=None,
    api_key: str | None = None,
    host: str | None = None,
    web_host: str | None = None,
    aggregation: str = "mean",
    record: str = "outputs",
    mode: str = "online",
) -> Evaluation:
    """Start a local calculation or an online evaluation attached to an existing experiment."""
    check(isinstance(dataset, Dataset) and not dataset.error, "Expected a valid Dataset.")
    check(checkpoint is None or isinstance(checkpoint, Checkpoint) and not checkpoint.error, "Invalid checkpoint.")
    check(mode in ("local", "online"), "Choose local or online mode.")
    check(aggregation in ("mean", "manual"), "Choose mean or manual aggregation.")
    check(record in ("outputs", "scores", "summary"), "Choose outputs, scores or summary.")
    check(
        isinstance(metrics, (tuple, list, Mapping)) and 1 <= len(metrics) <= 100 and len(set(metrics)) == len(metrics),
        "Provide 1 to 100 unique metrics in order.",
    )
    check(
        all(label(name).strip("./") == name and len(name.encode()) <= 128 for name in metrics), "Invalid metric name."
    )
    check(re.fullmatch(r"[^@\s]+@[^@\s]+", label(rule)) and len(rule.encode()) <= 128, "Use rule='name@version'.")
    check(run is None or run_id is None, "Supply only one of run and run_id.")
    ev = Evaluation()
    ev._metrics, ev._dataset, ev._record = tuple(metrics), dataset, record
    if aggregation == "mean":
        ev._means = {name: Mean() for name in ev._metrics}
    owner = checkpoint._owner if checkpoint else None
    if isinstance(run, str):
        run_id = run
    elif run is not None and mode == "online":
        info = run_info(run)
        check(
            not owner or (owner.project_id, owner.run_id, owner.host) == (info.project_id, info.run_id, info.host),
            "Checkpoint belongs to another training run.",
        )
        owner = info
    if owner:
        check(run_id is None or run_id == owner.run_id, "Checkpoint belongs to another training run.")
        run_id = owner.run_id
    ev.run_id = identifier(run_id) if run_id is not None else None
    ev.step = integer(step) if step is not None else checkpoint.step if checkpoint else None
    ev.checkpoint_id = checkpoint.id if checkpoint else None
    if mode == "local":
        ev.status = "RUNNING"
        return ev
    check(
        ev.checkpoint_id or (ev.run_id is not None and ev.step is not None),
        "Provide a run and step, a linked checkpoint, or a registered checkpoint ID.",
    )
    for source in (owner, client if isinstance(client, Client) else None):
        if source:
            check(project in (None, source.project) and workspace in (None, source.workspace), "Project mismatch.")
            project, workspace = source.project, source.workspace
    if not workspace or not project:
        raise Invalid("Specify workspace and project.")
    try:
        api = ev._api = Client(
            workspace=workspace,
            project=project,
            client=client,
            api_key=api_key,
            host=host,
            web_host=web_host or (owner.web_host if owner else None),
            _expected_host=owner.host if owner else None,
        )
        check(not owner or api.project_id == owner.project_id, "Training project identity mismatch.")
        if ev.checkpoint_id:
            registered = api.checkpoint(ev.checkpoint_id)
            check(ev.run_id in (None, registered.run_id), "Checkpoint belongs to another experiment.")
            ev.run_id = registered.run_id
            if ev.step is None:
                ev.step = registered.step
        if dataset.digest is None:
            try:
                existing = api.dataset(dataset.name, dataset.version).ref
            except ApiError as exc:
                if getattr(exc.response, "status_code", None) == 404:
                    raise Invalid("Provide rows or a manifest digest to register a new dataset.") from None
                raise
            check(existing.size is None or dataset.size in (None, existing.size), "Registered dataset size mismatch.")
            dataset = ev._dataset = Dataset(
                dataset.name,
                dataset.version,
                digest=existing.digest,
                size=existing.size if existing.size is not None else dataset.size,
            )
        if ev.run_id is None or ev.step is None:
            raise Invalid("The experiment and evaluation step could not be resolved.")
        ev.eval_id = uuid4().hex
        ev.url = f"{api.url}/evals/{ev.eval_id}"
        ev.lineage_url = api._focus(f"eval:{ev.eval_id}")
        ev._writer = Writer(api, ev.eval_id, dataset)
        ev.dataset_version_cuid, ev.checkpoint_id = ev._writer.create(
            data=dataset, metrics=ev._metrics, rule=rule, run_id=ev.run_id, step=ev.step, checkpoint=checkpoint
        )
        ev.status = "RUNNING"
    except Exception as exc:
        ev._fail("init", exc)
    return ev
