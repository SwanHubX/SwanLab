"""Explicit, project-scoped queries. Read failures are distinct from empty pages."""

from __future__ import annotations

import re
from functools import cached_property
from typing import Any
from urllib.parse import quote, urlencode

from swanlab.sdk.typings.eval import Page, RunInfo, Sample

from .graph import ProjectLineage
from .metrics import Aggregate, registered_metrics
from .resources import Checkpoint, Dataset
from .transport import Connection
from .validation import check, eval_slug, identifier, integer, paging, sample_key, segment


class Client:
    """Open a separate project connection. Use as a context manager or call close()."""

    def __init__(
        self,
        *,
        workspace: str,
        project: str,
        client=None,
        api_key: str | None = None,
        host: str | None = None,
        web_host: str | None = None,
        _expected_host: str | None = None,
    ):
        self.workspace, self.project = workspace, project
        self.path = f"{segment(workspace)}/{segment(project)}"
        if isinstance(client, Client):
            check(
                (workspace, project) == (client.workspace, client.project),
                "Evaluation client belongs to another project.",
            )
            client = client.ctx
        self.ctx = Connection(
            client=client, api_key=api_key, host=host, web_host=web_host, expected_host=_expected_host
        )
        self.url = f"{self.ctx.web_host}/@{self.path}"
        self.base = f"/projects/{self.path}"

    def __enter__(self):
        return self

    def close(self):
        self.ctx.close()

    def __exit__(self, *args):
        self.close()

    @cached_property
    def project_id(self) -> str:
        return identifier(self.ctx.request("GET", f"/project/{self.path}")["cuid"])

    def _get(self, suffix: str, **query):
        params = {k: v for k, v in query.items() if v is not None}
        return self.ctx.request("GET", f"{self.base}/{suffix}", params=params or None)

    def _focus(self, node: str):
        return self.url + "/lineage?" + urlencode({"focus": node})

    def _link_resource(self, run_id: str, action: str, **fields: Any) -> str:
        row = self.ctx.request("PATCH", f"{self.base}/runs/{run_id}/lineage", payload=dict(action=action, **fields))
        key = "datasetCuid" if action == "linkDataset" else "checkpointId"
        uid = identifier(row[key])
        check(
            row["runId"] == run_id and row["action"] == action and fields.get(key, uid) == uid,
            "Training lineage acknowledgement mismatch.",
        )
        return uid

    def run(self, cuid: str) -> dict:
        row = self.ctx.request("GET", f"/project/{self.path}/runs/{identifier(cuid)}")
        check(row["cuid"] == cuid, "Provide the server-side experiment CUID.")
        return row

    def evaluations(
        self, run_id=None, *, standalone=False, dataset_cuid=None, status=None, rule=None, q=None, page=1, size=20
    ) -> Page[EvaluationRecord]:
        """List all project evaluations or restrict to a run or to standalone evaluations."""
        check(
            isinstance(standalone, bool) and sum((standalone, run_id is not None, dataset_cuid is not None)) <= 1,
            "Choose one of run_id, standalone or dataset_cuid.",
        )
        rows = self._get(
            "evals",
            scope="run" if run_id is not None else "dataset" if dataset_cuid is not None else "project",
            datasetCuid=identifier(dataset_cuid) if dataset_cuid is not None else None,
            runId=run_id,
            standalone="true" if standalone else None,
            status=status,
            scoringRuleRef=rule,
            q=q,
            **paging(page, size),
        )
        items = [EvaluationRecord(self, row) for row in rows["list"]]
        check(run_id is None or all(item.run_id == run_id for item in items), "Unexpected run in evaluation list.")
        check(dataset_cuid is None or all(item.dataset_cuid == dataset_cuid for item in items), "Unexpected dataset.")
        check(not standalone or all(item.run_id is None for item in items), "Unexpected linked evaluation.")
        return Page(items, rows["total"], page, rows["size"])

    def evaluation(self, eval_id: str) -> EvaluationRecord:
        """Look up a project's evaluation by internal ID or custom ID (slug)."""
        key = eval_slug(eval_id)
        item = EvaluationRecord(self, self._get(f"evals/{quote(key, safe='')}"))
        check(key in (item.eval_id, item.slug), "Evaluation ID mismatch.")
        return item

    def checkpoint(self, value: str | Checkpoint) -> ProjectCheckpoint:
        key = value.id if isinstance(value, Checkpoint) else value
        if not key:
            raise ValueError("Provide a registered checkpoint ID.")
        row = self._get(f"checkpoints/{identifier(key)}")
        check(row["checkpointId"] == key, "Checkpoint ID mismatch.")
        return ProjectCheckpoint(self, row)

    def dataset(self, value: str | Dataset) -> ProjectDataset:
        key = value.id if isinstance(value, Dataset) else value
        if not key:
            raise ValueError("Provide a registered dataset ID.")
        row = self._get(f"datasets/{identifier(key)}")
        check(row["datasetCuid"] == key, "Dataset ID mismatch.")
        return ProjectDataset(self, row)

    def lineage(self, *, limit: int = 200) -> ProjectLineage:
        """Read recent evaluations. Use graph.load_training() to include training relationships."""
        return ProjectLineage(self, limit)


class _ProjectRecord:
    _api: Client
    id: str

    def _lineage_key(self, api: Client) -> str:
        check(self._api.url == api.url and self._api.ctx.host == api.ctx.host, "Project mismatch.")
        return self.id


class EvaluationRecord(_ProjectRecord):
    """An existing evaluation. id is the lineage node key, slug the optional custom ID."""

    def __init__(self, api: Client, row: dict):
        self._api = api
        self.eval_id: str = row["evalId"]
        check(isinstance(self.eval_id, str) and re.fullmatch("[0-9a-f]{32}", self.eval_id), "Invalid evaluation ID.")
        self.slug = eval_slug(row["slug"]) if row.get("slug") is not None else None
        self.id = f"eval:{self.eval_id}"
        self._path = f"evals/{self.eval_id}"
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
        self.url = f"{api.url}/{self._path}"
        self.lineage_url = api._focus(self.id)

    def summary(self) -> dict[str, Aggregate]:
        return {row["metric"]: Aggregate.from_row(row) for row in self._api._get(self._path + "/summary")}

    def samples(self, metric=None, *, judged=None, q=None, page=1, size=20) -> Page[Sample]:
        data = self._api._get(
            self._path + "/samples", metric=metric, judged=judged, q=q, **paging(page, size, any_size=True)
        )
        check(data["evalId"] == self.eval_id, "Sample page belongs to another evaluation.")
        return Page([Sample.parse(row) for row in data["list"]], data["total"], page, data["size"])

    def sample(self, id: str, *, metric: str) -> Sample:
        row = self._api._get(self._path + "/sample", sampleId=sample_key(id), metric=metric)
        check(
            (row["evalId"], row["sampleId"], row["metric"]) == (self.eval_id, id, metric), "Sample identity mismatch."
        )
        return Sample.parse(row)


class ProjectCheckpoint(_ProjectRecord):
    def __init__(self, api: Client, row: dict):
        self._api, self._row = api, row
        self.checkpoint_id = identifier(row["checkpointId"])
        self.id = f"checkpoint:{self.checkpoint_id}"
        self.lineage_url = api._focus(self.id)
        self.name = row.get("name")
        self.paths = row.get("paths") or []
        self.run_id = identifier(row["runId"])
        self.step = integer(row["step"])

    @property
    def ref(self) -> Checkpoint:
        weight = Checkpoint(id=self.checkpoint_id)
        api = self._api
        weight._bind(RunInfo(api.workspace, api.project, api.project_id, self.run_id, api.ctx.host, api.ctx.web_host))
        return weight

    def evaluations(self) -> Page[EvaluationRecord]:
        """The bounded preview returned with the checkpoint."""
        items = [EvaluationRecord(self._api, row) for row in self._row["evals"]]
        check(all(item.checkpoint_id == self.checkpoint_id and item.run_id == self.run_id for item in items))
        return Page(items, self._row["evalsTotal"], 1, 50)


class ProjectDataset(_ProjectRecord):
    def __init__(self, api: Client, row: dict):
        self._api = api
        self.dataset_cuid = identifier(row["datasetCuid"])
        self.id = f"dataset:{self.dataset_cuid}"
        self.lineage_url = api._focus(self.id)
        self.name = row["datasetName"]
        self.paths = row.get("paths") or []
        self.target_samples = row.get("targetSamples")
        self.ref = Dataset(id=self.dataset_cuid)

    def evaluations(self, *, page=1, size=20) -> Page[EvaluationRecord]:
        return self._api.evaluations(dataset_cuid=self.dataset_cuid, page=page, size=size)
