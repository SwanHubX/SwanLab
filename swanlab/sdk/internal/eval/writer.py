"""Bounded synchronous publication of one evaluation, with no persistence."""

from __future__ import annotations

import json
from typing import Any

from requests import RequestException

from . import media as attachments
from .client import Client, EvaluationRecord
from .metrics import Aggregate, Score, registered_metrics
from .resources import Checkpoint, Dataset
from .validation import Invalid, check

_MAX_CELLS = 100
_MAX_CELL_BYTES = 512 * 1024 - 512  # Leave space for projectId and the JSON envelope.
# The sample ID and metric together use <= 192 UTF-8 bytes (at most six
# JSON characters per byte). Keys, value, judgement and delimiters fit in 256.
_SCORE_BOUND = 6 * (64 + 128) + 256


class Writer:
    """Keep a single batch. A terminal request is never followed by the opposite status."""

    def __init__(self, client: Client, eval_id: str):
        self.client = client
        self.eval_id = eval_id
        self.slug: str | None = None
        self.scope = dict(projectId=client.project_id)
        self.confirmed = False
        self.terminal = False
        self._pending: list[dict] = []
        self._bytes = 0

    @property
    def endpoint(self) -> str:
        return f"{self.client.base}/evals/{self.eval_id}"

    def create(
        self,
        *,
        data: Dataset,
        metrics: tuple[str, ...],
        slug: str | None,
        name: str | None,
        rule: str | None,
        run_id: str | None,
        step: int | None,
        checkpoint: Checkpoint | None,
    ) -> EvaluationRecord:
        body: dict[str, Any] = {"evalId": self.eval_id, **data._metadata(path_field="datasetPaths")}
        if slug is not None:
            body["slug"] = slug
        if name is not None:
            body["name"] = name
        if rule is not None:
            body["scoringRuleRef"] = rule
        if metrics:
            body["metrics"] = list(metrics)
        if run_id is not None:
            body["runId"] = run_id
        if step is not None:
            body["step"] = step
        if checkpoint:
            if checkpoint.id:
                body["checkpointId"] = checkpoint.id
            else:
                body["checkpoint"] = checkpoint._metadata()
        row = self.client.ctx.request("POST", self.client.base + "/evals", payload=body)
        # Only a matching custom ID may resolve to an earlier evaluation. Keep
        # the writer unconfirmed until the response matches the full definition.
        saved = EvaluationRecord(self.client, row)
        resumed = saved.eval_id != self.eval_id
        check(
            saved.status == "RUNNING"
            and saved.slug == slug
            and (not resumed or slug is not None)
            and saved.rule == rule
            and (saved.name == name or slug is None and name is None)
            and (saved.dataset_cuid == data.id if data.id else saved.dataset_name == data.name),
            "The service returned a different evaluation.",
        )
        if resumed:
            check(
                not metrics or (metrics[:1] == saved.metrics[:1] and set(metrics).issubset(saved.metrics)),
                "The existing evaluation has incompatible metrics.",
            )
        else:
            check(
                saved.metrics == metrics or (slug is not None and saved.metrics[: len(metrics)] == metrics),
                "Evaluation metrics mismatch.",
            )
        if checkpoint and checkpoint.id:
            # Only a registered checkpoint can supply a missing run and step.
            check(
                saved.run_id is not None
                and run_id in (None, saved.run_id)
                and saved.step is not None
                and step in (None, saved.step),
                "Checkpoint source mismatch.",
            )
        else:
            check((saved.run_id, saved.step) == (run_id, step), "Unexpected training run or step.")
        weight_id = saved.checkpoint_id
        if checkpoint and not checkpoint.id and slug is not None:
            check(weight_id and saved.checkpoint_name == checkpoint.name, "Registered checkpoint identity mismatch.")
        elif checkpoint and not checkpoint.id:
            if weight_id is None:
                raise Invalid("Missing checkpoint ID.")
            try:
                weight = self.client.checkpoint(weight_id)
            except (RequestException, TimeoutError):
                # The server assigned this ID to our new checkpoint. A lost metadata
                # response must not strand the matching evaluation in RUNNING.
                self.confirmed = True
                raise
            check(
                (weight.run_id, weight.step, weight.name) == (run_id, checkpoint.step, checkpoint.name),
                "Registered checkpoint identity mismatch.",
            )
        else:
            check(weight_id == (checkpoint.id if checkpoint else None), "Unexpected checkpoint.")
        self.eval_id, self.slug = saved.eval_id, saved.slug
        self.confirmed = True
        # A resumed evaluation reads the dataset's current metadata without updating it.
        check(
            resumed or data.size is None or saved.target_samples in (None, data.size),
            "Registered dataset size mismatch.",
        )
        return saved

    def register_metrics(self, known: tuple[str, ...], added: tuple[str, ...]) -> tuple[str, ...]:
        # Other writers may have appended more metrics or already finished.
        # A rejected or ambiguous registration must not fail a shared evaluation.
        if self.slug is not None:
            self.confirmed = False
        row = self.client.ctx.request("PATCH", self.endpoint, payload={"metrics": list(added)})
        names = registered_metrics(row["metrics"])
        check(
            row["evalId"] == self.eval_id
            and row.get("slug", self.slug) == self.slug
            and (row["status"] == "RUNNING" or self.slug is not None and row["status"] in ("FINISHED", "FAILED"))
            and names[: len(known)] == known
            and set(added).issubset(names)
            and (self.slug is not None or names == known + added),
            "Metric registration acknowledgement mismatch.",
        )
        self.confirmed = True
        return names[len(known) :]

    def _write(self, endpoint: str, field: str, rows: list):
        result = self.client.ctx.request(
            "POST", f"/house/eval/{self.eval_id}/{endpoint}", payload={**self.scope, field: rows}
        )
        check(type(result["accepted"]) is int and result["accepted"] == len(rows), "Incomplete write acknowledgement.")

    def flush(self):
        if self._pending:
            self._write("samples", "samples", self._pending)
            self._pending = []
            self._bytes = 0

    def add(self, key: str, scores: dict[str, Score], output: str | None, media: dict | None):
        common: dict[str, Any] = {"sampleId": key}
        if media is not None:
            common["media"] = attachments.upload(self.client, self.endpoint, media)
        if output is not None:
            common["output"] = output
        for metric, score in scores.items():
            cell = dict(common, metric=metric, value=score.value)
            if score.judged is not None:
                cell["judged"] = score.judged
            if score.reason is not None:
                cell["reason"] = score.reason
            # Score-only cells always fit a full batch. Avoid serializing each
            # one twice. Text or media can dominate the payload, so measure them.
            size = _SCORE_BOUND
            if output is not None or media is not None or score.reason is not None:
                size = len(json.dumps(cell)) + 2
                check(size <= _MAX_CELL_BYTES, "Sample exceeds the request size limit.")
            if self._bytes + size > _MAX_CELL_BYTES:
                self.flush()
            self._bytes += size
            self._pending.append(cell)
            if len(self._pending) == _MAX_CELLS:
                self.flush()
        if media is not None:
            self.flush()

    def finish(self, summary: dict[str, Aggregate]):
        self.flush()
        if summary:
            self._write("aggregate", "metrics", [item.wire(name) for name, item in summary.items()])
        self.terminal = True
        try:
            result = self.client.ctx.request("PATCH", self.endpoint + "/status", payload={"status": "FINISHED"})
            check(result["status"] == "FINISHED" and result["evalId"] == self.eval_id)
        except Exception:
            # The PATCH might have committed. A failure to read back is inconclusive.
            saved = self.client.evaluation(self.eval_id)
            check(saved.eval_id == self.eval_id and saved.status == "FINISHED", "Final status unconfirmed.")

    def fail(self):
        if self.confirmed and not self.terminal:
            self.terminal = True
            payload = {"status": "FAILED"}
            # Another writer may already have finished a shared evaluation.
            if self.slug is not None:
                payload["ifStatus"] = "RUNNING"
            self.client.ctx.request("PATCH", self.endpoint + "/status", payload=payload, retry=False)
