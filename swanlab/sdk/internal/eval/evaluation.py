"""The public evaluation lifecycle, independent of the training Run."""

from __future__ import annotations

from functools import wraps
from threading import RLock
from typing import Callable, Mapping, TypeVar, cast
from uuid import uuid4

from swanlab.sdk.internal.pkg import fork
from swanlab.sdk.typings.eval import RunInfo

from .diagnostics import safe_cleanup, warn
from .metrics import Aggregate, Metric, Score, metric_names, text
from .reporting import ReportingProject
from .validation import Invalid, check, sample_key
from .writer import Writer

F = TypeVar("F", bound=Callable)


def _record(method: F) -> F:
    @wraps(method)
    def guarded(ev: Evaluation, /, *args, **kwargs):
        if fork.is_forked(ev._pid):
            return False
        with ev._lock:
            if ev.status != "RUNNING" and method.__name__ != "finish":
                return False
            try:
                return method(ev, *args, **kwargs)
            except Exception as exc:
                error = exc
                if method.__name__ == "log" and "sample_id" in kwargs:
                    error = Invalid("Use log_sample() to record a sample with sample_id.")
                ev.last_warning = warn(method.__name__, error)
                if method.__name__ in ("log", "log_sample"):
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
        self.slug: str | None = None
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
        self._pid = fork.current_pid()
        self._lock = RLock()
        self._api_host: str | None = None
        self._writer: Writer | None = None
        self._dynamic = False
        self._resumed = False
        self._metrics: dict[str, Metric] = {}
        self._ids: set[str] = set()
        self._max_samples: int | None = None

    @classmethod
    def _failed(cls, error: Exception) -> Evaluation:
        ev = cls()
        ev.error = warn("init", error)
        return ev

    @classmethod
    def _start(
        cls,
        api: ReportingProject,
        *,
        owner: RunInfo | None,
        limit: int | None,
        metrics: tuple[str, ...] | None,
        slug: str | None,
        **fields,
    ) -> Evaluation:
        ev = cls()
        ev._max_samples = limit
        ev._dynamic = metrics is None
        try:
            ev._api_host = api.ctx.host
            candidate = uuid4().hex
            ev._writer = Writer(api, candidate)
            check(not owner or api.project_id == owner.project_id, "Training project identity mismatch.")
            if slug is None:
                # With no alias, the caller can look up this exact request even if its response is lost.
                ev.eval_id = candidate
                ev.url = f"{api.url}/evals/{candidate}"
                ev.lineage_url = api._focus(f"eval:{candidate}")
                ev._metrics = {key: Metric() for key in metrics or ()}
            saved = ev._writer.create(metrics=metrics or (), slug=slug, **fields)
            if slug is not None:
                ev.eval_id, ev.slug = saved.eval_id, saved.slug
                ev.url = f"{api.url}/evals/{saved.eval_id}"
                ev.lineage_url = api._focus(f"eval:{saved.eval_id}")
                ev._resumed = saved.eval_id != candidate
                ev._metrics = {key: Metric() for key in saved.metrics if metrics is None or key in metrics}
            ev.name = saved.name
            ev.run_id, ev.run_name, ev.step = saved.run_id, saved.run_name, saved.step
            ev.dataset_cuid, ev.checkpoint_id = saved.dataset_cuid, saved.checkpoint_id
            ev.status = "RUNNING"
        except Exception as exc:
            if ev._writer is None:
                with safe_cleanup("close"):
                    api.close()
            elif ev._writer.confirmed:
                ev.eval_id, ev.slug = ev._writer.eval_id, ev._writer.slug
            ev._fail("init", exc)
        return ev

    @property
    def id(self) -> str | None:
        """The custom evaluation ID if supplied, otherwise the internal evaluation ID."""
        return self.slug or self.eval_id

    def _lineage_key(self, project_url: str, api_host: str) -> str:
        check(
            self.eval_id and self._api_host in (None, api_host) and self.url == f"{project_url}/evals/{self.eval_id}",
            "Project mismatch.",
        )
        return f"eval:{self.eval_id}"

    @property
    def metrics(self) -> tuple[str, ...]:
        return tuple(self._metrics)

    def _close(self):
        if self._writer:
            with safe_cleanup("close"):
                self._writer.client.close()
        self._writer = None
        self._ids.clear()

    def _fail(self, operation: str, error: Exception) -> bool:
        self.status = "FAILED"
        self.error = warn(operation, error)
        if self.eval_id:
            self.error += " Check the remote status using eval_id."
        if self._writer:
            with safe_cleanup("confirm failure"):
                self._writer.fail()
        self._close()
        return False

    def _new_metrics(self, data: Mapping) -> tuple[str, ...]:
        check(isinstance(data, Mapping) and 1 <= len(data) <= 100, "Provide a dictionary of 1 to 100 metrics.")
        added = tuple(name for name in data if name not in self._metrics)
        if added:
            check(self._dynamic, "Unknown metric. Omit metrics in init() to discover names automatically.")
            check(len(self._metrics) + len(added) <= 100, "Use at most 100 metrics.")
            metric_names(added)
        return added

    def _register(self, added: tuple[str, ...]):
        if added and self._writer:
            registered = self._writer.register_metrics(self.metrics, added)
            self._metrics.update((name, Metric()) for name in registered)

    @_record
    def log_sample(self, data: Mapping, *, sample_id: str, output=None, flush: bool = False) -> bool:
        """Record scores for one sample and queue its details up to the limit. Use a unique ID per call."""
        key = sample_key(sample_id)
        check(key not in self._ids, "Sample already counted in the mean.")
        check(isinstance(flush, bool), "flush must be a boolean.")
        added = self._new_metrics(data)
        values = {name: Score.parse(value) for name, value in data.items()}
        keep = self._max_samples is None or len(self._ids) < self._max_samples
        if keep and output is not None:
            output = text(str(output) if type(output) in (bool, int, float) else output)
        try:
            self._register(added)
            if keep and self._writer:
                self._writer.add(key, values, output)
                self._ids.add(key)
            if flush and self._writer:
                self._writer.flush()
            for name, score in values.items():
                self._metrics[name].add(score)
        except Exception as exc:
            return self._fail("log_sample", exc)
        return True

    @_record
    def log(self, data: Mapping, count: int | None = None) -> bool:
        """Set summary metrics for finish(). The last explicit value overrides the sample mean."""
        added = self._new_metrics(data)
        updates = {name: Aggregate.parse(value, count) for name, value in data.items()}
        try:
            self._register(added)
        except Exception as exc:
            return self._fail("log", exc)
        for name, value in updates.items():
            self._metrics[name].reported = value
        return True

    @_record
    def finish(self) -> bool:
        """Publish this session's aggregates and confirm completion at most once."""
        if self.status != "RUNNING":
            return self.status == "FINISHED"
        try:
            check(self._metrics, "Call log() or log_sample() before finishing.")
            self.summary = {
                name: metric.result()
                for name, metric in self._metrics.items()
                if not (self._dynamic or self._resumed) or metric.recorded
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
        if fork.is_forked(self._pid):
            return
        with self._lock:
            if exc_type is None:
                self.finish()
            elif self.status == "RUNNING":
                self._fail("evaluation", Invalid("Interrupted by caller."))
