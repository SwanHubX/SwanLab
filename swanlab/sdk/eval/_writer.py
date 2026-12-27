"""Bounded synchronous publication of one evaluation, with no persistence."""

from __future__ import annotations

import json
from typing import Any

from requests import RequestException

from .._resources import Invalid, check
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from . import _media
from ._client import Client, EvaluationRecord
from ._scores import Aggregate, Score


class Writer:
    """Keep a single batch. A terminal request is never followed by the opposite status."""

    def __init__(self, client: Client, eval_id: str, data: Dataset):
        self.client = client
        self.eval_id = eval_id
        self.scope = dict(projectId=client.project_id, manifestDigest=data.digest)
        self.endpoint = f"{client.base}/evals/{eval_id}"
        self.confirmed = False
        self.terminal = False
        self._pending: list[dict] = []
        self._ids: set[str] = set()
        self._bytes = 0

    def create(
        self,
        *,
        data: Dataset,
        metrics: tuple[str, ...],
        rule: str,
        run_id: str | None,
        step: int | None,
        checkpoint: Checkpoint | None,
    ) -> EvaluationRecord:
        identity = dict(
            evalId=self.eval_id,
            datasetName=data.name,
            datasetVersion=data.version,
            manifestDigest=data.digest,
            scoringRuleRef=rule,
            metrics=list(metrics),
        )
        body: dict[str, Any] = dict(identity)
        if run_id is not None:
            body["runId"] = run_id
        if step is not None:
            body["step"] = step
        if data.size is not None:
            body["targetSamples"] = data.size
        if checkpoint:
            if checkpoint.id:
                body["checkpointId"] = checkpoint.id
            else:
                body["checkpoint"] = dict(name=checkpoint.name, step=checkpoint.step)
                if checkpoint.path is not None:
                    body["checkpoint"]["filePath"] = checkpoint.path
        row = self.client.ctx.request("POST", self.client.base + "/evals", payload=body)
        # A replay can return an older row. Check the full identity before the first write.
        saved = EvaluationRecord(self.client, row)
        check(
            saved.status == "RUNNING" and all(row[k] == v for k, v in identity.items()),
            "The service returned a different evaluation.",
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
        if checkpoint and not checkpoint.id:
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
        self.confirmed = True
        check(data.size is None or row.get("targetSamples") in (None, data.size), "Registered dataset size mismatch.")
        return saved

    def _write(self, endpoint: str, field: str, rows: list):
        result = self.client.ctx.request(
            "POST", f"/house/eval/{self.eval_id}/{endpoint}", payload={**self.scope, field: rows}
        )
        check(type(result["accepted"]) is int and result["accepted"] == len(rows), "Incomplete write acknowledgement.")

    def flush(self):
        if self._pending:
            self._write("samples", "samples", self._pending)
            self._pending = []
            self._ids.clear()
            self._bytes = 0

    def add(self, key: str, scores: dict[str, Score], output: str | None, media: dict | None):
        if key in self._ids:
            self.flush()
        common: dict[str, Any] = {"sampleId": key}
        if media is not None:
            common["media"] = _media.upload(self.client, self.endpoint, media)
        if output is not None:
            common["output"] = output
        for metric, score in scores.items():
            cell = dict(common, metric=metric, value=score.value)
            if score.judged is not None:
                cell["judged"] = score.judged
            if score.reason is not None:
                cell["reason"] = score.reason
            size = len(json.dumps(cell)) + 2
            if self._bytes + size > 512 * 1024 - 512:
                self.flush()
            self._bytes += size
            self._pending.append(cell)
            self._ids.add(key)
            if len(self._pending) == 100:
                self.flush()
        if media is not None:
            self.flush()

    def finish(self, summary: dict[str, Aggregate]):
        self.flush()
        self._write("aggregate", "metrics", [item.wire(name) for name, item in summary.items()])
        self.terminal = True
        try:
            result = self.client.ctx.request("PATCH", self.endpoint + "/status", payload={"status": "FINISHED"})
            check(result["status"] == "FINISHED" and result["evalId"] == self.eval_id)
        except Exception:
            # The PATCH might have committed. A failure to read back is inconclusive.
            check(self.client.evaluation(self.eval_id).status == "FINISHED", "Final status unconfirmed.")

    def fail(self):
        if self.confirmed and not self.terminal:
            self.terminal = True
            self.client.ctx.request("PATCH", self.endpoint + "/status", payload={"status": "FAILED"}, retry=False)
