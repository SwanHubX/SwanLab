"""Validated resource metadata shared by reporting acknowledgements and public queries."""

from __future__ import annotations

import re

from .metrics import registered_metrics
from .validation import check, eval_slug, identifier, integer


class EvaluationInfo:
    def __init__(self, row: dict, *, key: str | None = None):
        self.eval_id: str = row["evalId"]
        check(isinstance(self.eval_id, str) and re.fullmatch("[0-9a-f]{32}", self.eval_id), "Invalid evaluation ID.")
        self.slug = eval_slug(row["slug"]) if row.get("slug") is not None else None
        check(key is None or key in (self.eval_id, self.slug), "Evaluation ID mismatch.")
        self.name = row.get("name")
        self.run_id = identifier(row["runId"]) if row["runId"] is not None else None
        self.run_name = row.get("runName")
        self.step = integer(row["step"]) if row["step"] is not None else None
        self.metrics = registered_metrics(row["metrics"])
        self.status = row["status"]
        self.rule = row.get("scoringRuleRef") or None
        self.checkpoint_id = identifier(row["checkpointId"]) if row["checkpointId"] is not None else None
        self.checkpoint_name = row.get("checkpointName")
        self.checkpoint_paths = row.get("checkpointPaths") or []
        self.dataset_name = row["datasetName"]
        self.dataset_cuid = identifier(row["datasetCuid"])
        self.dataset_paths = row.get("datasetPaths") or []
        self.target_samples = row.get("targetSamples")


class CheckpointInfo:
    def __init__(self, row: dict, *, key: str):
        self.checkpoint_id = identifier(row["checkpointId"])
        check(self.checkpoint_id == key, "Checkpoint ID mismatch.")
        self.name = row.get("name")
        self.paths = row.get("paths") or []
        self.run_id = identifier(row["runId"])
        self.step = integer(row["step"])
