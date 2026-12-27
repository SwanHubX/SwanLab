"""Explicit, project-scoped queries. Read failures are distinct from empty pages."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import cached_property
from typing import Generic, TypeVar
from urllib.parse import urlencode

from .._resources import check, identifier, integer, sample_key, segment
from ..checkpoint import Checkpoint
from ..dataset import Dataset
from ..lineage import RunInfo
from ._scores import Aggregate
from ._transport import Connection

T = TypeVar("T")


@dataclass(frozen=True)
class Page(Generic[T]):
    items: list[T]
    total: int
    page: int
    size: int

    @property
    def next_page(self) -> int | None:
        return self.page + 1 if self.page * self.size < self.total else None


def paging(page, size, *, any_size=False) -> dict:
    check(integer(page) > 0 and 1 <= integer(size) <= 100, "Invalid page number or page size.")
    check(any_size or size in (10, 12, 15, 20, 24, 27, 50, 100), "Invalid project page size.")
    return {"page": page, "size": size}


@dataclass(frozen=True)
class Sample:
    sample_id: str
    metric: str
    value: float | None
    judged: str
    state: str
    output: str | None
    reason: str | None
    output_state: str | None
    reason_state: str | None
    media: dict = field(repr=False)

    @classmethod
    def parse(cls, row):
        return cls(
            row["sampleId"],
            row["metric"],
            row.get("value"),
            row.get("judged", ""),
            row.get("state", "resolved"),
            row.get("output"),
            row.get("reason"),
            row.get("outputState"),
            row.get("reasonState"),
            row.get("media", {}),
        )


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

    def run(self, cuid: str) -> dict:
        row = self.ctx.request("GET", f"/project/{self.path}/runs/{identifier(cuid)}")
        check(row["cuid"] == cuid, "Provide the server-side experiment CUID.")
        return row

    def evaluations(
        self, run_id=None, *, standalone=False, status=None, rule=None, q=None, page=1, size=20
    ) -> Page[EvaluationRecord]:
        """List all project evaluations or restrict to a run or to standalone evaluations."""
        check(isinstance(standalone, bool) and not (standalone and run_id is not None), "Invalid evaluation scope.")
        rows = self._get(
            "evals",
            scope="run" if run_id else "project",
            runId=run_id,
            standalone="true" if standalone else None,
            status=status,
            scoringRuleRef=rule,
            q=q,
            **paging(page, size),
        )
        items = [EvaluationRecord(self, row) for row in rows["list"]]
        check(run_id is None or all(item.run_id == run_id for item in items), "Unexpected run in evaluation list.")
        check(not standalone or all(item.run_id is None for item in items), "Unexpected linked evaluation.")
        return Page(items, rows["total"], page, rows["size"])

    def evaluation(self, eval_id: str) -> EvaluationRecord:
        check(re.fullmatch("[0-9a-f]{32}", eval_id), "Expected a 32-character evaluation ID.")
        item = EvaluationRecord(self, self._get(f"evals/{eval_id}"))
        check(item.eval_id == eval_id, "Evaluation ID mismatch.")
        return item

    def checkpoint(self, value: str | Checkpoint) -> ProjectCheckpoint:
        key = value.id if isinstance(value, Checkpoint) else value
        if not key:
            raise ValueError("Provide a registered checkpoint ID.")
        row = self._get(f"checkpoints/{identifier(key)}")
        check(row["checkpointId"] == key, "Checkpoint ID mismatch.")
        return ProjectCheckpoint(self, row)

    def dataset(self, name: str, version: str) -> DatasetVersion:
        endpoint = f"datasets/{segment(name)}/versions/{segment(version)}"
        row = self._get(endpoint)
        check((row["datasetName"], row["datasetVersion"]) == (name, version), "Dataset version mismatch.")
        return DatasetVersion(self, endpoint, row)

    def lineage(self, *, limit=200):
        """Read recent evaluations. Use graph.load_training() to include training relationships."""
        from ..lineage._graph import ProjectLineage

        return ProjectLineage(self, limit)


class EvaluationRecord:
    """An existing evaluation. Summaries and sample data are fetched on demand."""

    def __init__(self, api: Client, row: dict):
        self._api = api
        self.eval_id = identifier(row["evalId"])
        self.id = f"eval:{self.eval_id}"
        self._path = f"evals/{self.eval_id}"
        self.run_id = identifier(row["runId"]) if row["runId"] is not None else None
        self.run_name = row.get("runName")
        self.step = integer(row["step"]) if row["step"] is not None else None
        self.metrics = tuple(row["metrics"])
        self.status = row["status"]
        self.rule = row["scoringRuleRef"]
        self.checkpoint_id = identifier(row["checkpointId"]) if row["checkpointId"] is not None else None
        self.dataset_name = row["datasetName"]
        self.dataset_version = row["datasetVersion"]
        self.dataset_version_cuid = identifier(row["datasetVersionCuid"])
        self.digest = row["manifestDigest"]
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


class ProjectCheckpoint:
    def __init__(self, api: Client, row: dict):
        self._api, self._row = api, row
        self.checkpoint_id = identifier(row["checkpointId"])
        self.id = f"checkpoint:{self.checkpoint_id}"
        self.lineage_url = api._focus(self.id)
        self.name = row.get("name")
        self.file_path = row.get("filePath")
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


class DatasetVersion:
    def __init__(self, api: Client, endpoint: str, row: dict):
        self._api, self._endpoint = api, endpoint
        self.dataset_version_cuid = identifier(row["datasetVersionCuid"])
        self.dataset_cuid = identifier(row["datasetCuid"])
        self.id = f"dataset-version:{self.dataset_version_cuid}"
        self.lineage_url = api._focus(self.id)
        self.name = row["datasetName"]
        self.version = row["datasetVersion"]
        self.digest = row["manifestDigest"]
        self.target_samples = row.get("targetSamples")
        self.ref = Dataset(self.name, self.version, digest=self.digest, size=self.target_samples)
        check(not self.ref.error and self.digest, "Malformed registered dataset version.")

    def evaluations(self, *, page=1, size=20) -> Page[EvaluationRecord]:
        data = self._api._get(self._endpoint + "/evals", **paging(page, size))
        items = [EvaluationRecord(self._api, row) for row in data["list"]]
        check(all(item.dataset_version_cuid == self.dataset_version_cuid for item in items))
        return Page(items, data["total"], page, data["size"])
