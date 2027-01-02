"""Project evaluations, datasets and checkpoints on the authenticated public API."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Iterator
from urllib.parse import quote

from swanlab.exceptions import ApiError
from swanlab.sdk.internal.eval.metrics import Aggregate
from swanlab.sdk.internal.eval.records import CheckpointInfo, EvaluationInfo
from swanlab.sdk.internal.eval.resources import Checkpoint, Dataset
from swanlab.sdk.internal.eval.transport import origin
from swanlab.sdk.internal.eval.validation import check, eval_slug, identifier, paging, sample_key
from swanlab.sdk.typings.eval import RunInfo

from .base import BaseEntity
from .typings.common import ApiResponseType
from .typings.evaluation import Page, Sample

if TYPE_CHECKING:
    from .project import Project


def read_error(error: Exception) -> str:
    """Keep backend response bodies, credentials and user-provided search terms out of errors."""
    status = getattr(error.response, "status_code", None) if isinstance(error, ApiError) else None
    return f"Project resource request failed (HTTP {status})." if status else "Could not read project resource."


class _ProjectEntity(BaseEntity):
    """Keep strict reads distinct from empty results, including when using wrapper()."""

    def __init__(self, project: Project, suffix: str, *, params: dict | None = None, data: dict | None = None):
        super().__init__(project._ctx)
        self._project = project
        self._path = suffix
        self._params = params
        self._data: dict | None = None
        if data is not None:
            self._validate(data)
            self._data = data

    def _validate(self, data: dict) -> None:
        """Check identities before caching a response or using it for follow-up requests."""

    def _ensure_data(self) -> dict:
        if self._data is None:
            data = self._project._read_resource(self._path, **(self._params or {}))
            if not isinstance(data, dict):
                raise ValueError("Invalid project resource response.")
            self._validate(data)
            self._data = data
        return self._data

    def wrapper(self) -> ApiResponseType:
        try:
            return super().wrapper()
        except Exception as exc:
            return ApiResponseType(ok=False, errmsg=read_error(exc))

    def json(self) -> dict:
        return dict(self._ensure_data())


class _ProjectRecord(_ProjectEntity):
    @property
    def id(self) -> str:
        raise NotImplementedError

    @property
    def lineage_url(self) -> str:
        return self._project._focus(self.id)

    def _lineage_key(self, project_url: str, api_host: str) -> str:
        check(self._project._resource_url == project_url and self._project._api_origin == api_host, "Project mismatch.")
        return self.id


class EvaluationRecord(_ProjectRecord):
    """A saved evaluation. Fetch nested results by the confirmed internal ID only."""

    def __init__(self, project: Project, eval_id: str, *, data: dict | None = None):
        self._key = eval_slug(eval_id)
        super().__init__(project, "evals/" + quote(self._key, safe=""), data=data)

    def _validate(self, data: dict) -> None:
        self._info = EvaluationInfo(data, key=self._key)

    @property
    def id(self) -> str:
        return f"eval:{self.eval_id}"

    @property
    def url(self) -> str:
        return f"{self._project._resource_url}/evals/{self.eval_id}"

    @property
    def eval_id(self) -> str:
        self._ensure_data()
        return self._info.eval_id

    @property
    def slug(self) -> str | None:
        self._ensure_data()
        return self._info.slug

    @property
    def name(self) -> str | None:
        self._ensure_data()
        return self._info.name

    @property
    def status(self) -> str:
        self._ensure_data()
        return self._info.status

    @property
    def metrics(self) -> tuple[str, ...]:
        self._ensure_data()
        return self._info.metrics

    @property
    def rule(self) -> str | None:
        self._ensure_data()
        return self._info.rule

    @property
    def run_id(self) -> str | None:
        self._ensure_data()
        return self._info.run_id

    @property
    def run_name(self) -> str | None:
        self._ensure_data()
        return self._info.run_name

    @property
    def step(self) -> int | None:
        self._ensure_data()
        return self._info.step

    @property
    def dataset_cuid(self) -> str:
        self._ensure_data()
        return self._info.dataset_cuid

    @property
    def dataset_name(self) -> str:
        self._ensure_data()
        return self._info.dataset_name

    @property
    def dataset_paths(self) -> list[str]:
        self._ensure_data()
        return self._info.dataset_paths

    @property
    def target_samples(self) -> int | None:
        self._ensure_data()
        return self._info.target_samples

    @property
    def checkpoint_id(self) -> str | None:
        self._ensure_data()
        return self._info.checkpoint_id

    @property
    def checkpoint_name(self) -> str | None:
        self._ensure_data()
        return self._info.checkpoint_name

    @property
    def checkpoint_paths(self) -> list[str]:
        self._ensure_data()
        return self._info.checkpoint_paths

    def _result(self, suffix: str, **query) -> Any:
        return self._project._read_resource(f"evals/{self.eval_id}/{suffix}", **query)

    def summary(self) -> dict[str, Aggregate]:
        """Return the saved aggregate values, or an empty dictionary if none were reported."""
        rows = self._result("summary")
        check(isinstance(rows, list), "Invalid evaluation summary.")
        return {row["metric"]: Aggregate.from_row(row) for row in rows}

    def samples(self, metric=None, *, judged=None, q=None, page=1, size=20) -> Page[Sample]:
        """Read one page of sample scores, optionally filtering by metric, judgement or text."""
        data = self._result("samples", metric=metric, judged=judged, q=q, **paging(page, size, any_size=True))
        check(data["evalId"] == self.eval_id, "Sample page belongs to another evaluation.")
        return Page([Sample.parse(row) for row in data["list"]], data["total"], page, data["size"])

    def sample(self, id: str, *, metric: str) -> Sample:
        row = self._result("sample", sampleId=sample_key(id), metric=metric)
        check(
            (row["evalId"], row["sampleId"], row["metric"]) == (self.eval_id, id, metric), "Sample identity mismatch."
        )
        return Sample.parse(row)


class Evaluations(_ProjectEntity):
    """A lazy filtered page. With all=True, iteration continues through subsequent pages."""

    def __init__(self, project: Project, *, page: int, size: int, all: bool, filters: dict):
        self.page, self.size = page, size
        self._all, self._filters = all, filters
        self._all_items: list[EvaluationRecord] | None = None
        super().__init__(project, "evals", params=dict(filters, **paging(page, size)))

    def _validate(self, data: dict) -> None:
        items = [EvaluationRecord(self._project, row["evalId"], data=row) for row in data["list"]]
        for item in items:
            check(self._filters.get("runId", item.run_id) == item.run_id, "Unexpected run in evaluation list.")
            check(self._filters.get("datasetCuid", item.dataset_cuid) == item.dataset_cuid, "Unexpected dataset.")
            check(not self._filters.get("standalone") or item.run_id is None, "Unexpected linked evaluation.")
        check(data["size"] == self.size and data.get("page", self.page) == self.page, "Evaluation page mismatch.")
        self._page = Page(items, data["total"], self.page, self.size)

    @property
    def items(self) -> list[EvaluationRecord]:
        self._ensure_data()
        return self._page.items

    @property
    def total(self) -> int:
        return self._ensure_data()["total"]

    @property
    def next_page(self) -> int | None:
        self._ensure_data()
        return self._page.next_page

    def __iter__(self) -> Iterator[EvaluationRecord]:
        if self._all_items is not None:
            yield from self._all_items
            return
        current = self
        while current.items:
            yield from current.items
            if not self._all or current.next_page is None:
                break
            current = Evaluations(
                self._project, page=current.next_page, size=self.size, all=False, filters=self._filters
            )

    def json(self) -> dict:
        return dict(super().json(), list=[item.json() for item in self])

    def wrapper(self) -> ApiResponseType:
        # Resolve all requested pages here, so JSON serialization cannot issue a late failing request.
        if self._all and self._all_items is None:
            try:
                self._all_items = list(self)
            except Exception as exc:
                return ApiResponseType(ok=False, errmsg=read_error(exc))
        return super().wrapper()


class ProjectCheckpoint(_ProjectRecord):
    def __init__(self, project: Project, checkpoint_id: str):
        self._key = identifier(checkpoint_id)
        super().__init__(project, f"checkpoints/{self._key}")

    def _validate(self, data: dict) -> None:
        self._info = CheckpointInfo(data, key=self._key)

    @property
    def id(self) -> str:
        return f"checkpoint:{self.checkpoint_id}"

    @property
    def checkpoint_id(self) -> str:
        self._ensure_data()
        return self._info.checkpoint_id

    @property
    def name(self) -> str | None:
        self._ensure_data()
        return self._info.name

    @property
    def paths(self) -> list[str]:
        self._ensure_data()
        return self._info.paths

    @property
    def run_id(self) -> str:
        self._ensure_data()
        return self._info.run_id

    @property
    def step(self) -> int:
        self._ensure_data()
        return self._info.step

    @property
    def ref(self) -> Checkpoint:
        weight = Checkpoint(id=self.checkpoint_id)
        workspace, project = self._project._path.split("/")
        owner = RunInfo(
            workspace,
            project,
            identifier(self._project.project_id),
            self.run_id,
            self._project._api_origin,
            origin(self._ctx.web_host),
        )
        weight._bind(owner)
        return weight

    def evals(self) -> Page[EvaluationRecord]:
        """The bounded preview returned with the checkpoint."""
        data = self._ensure_data()
        items = [EvaluationRecord(self._project, row["evalId"], data=row) for row in data["evals"]]
        check(all(item.checkpoint_id == self.checkpoint_id and item.run_id == self.run_id for item in items))
        return Page(items, data["evalsTotal"], 1, 50)


class ProjectDataset(_ProjectRecord):
    def __init__(self, project: Project, dataset_cuid: str):
        self._key = identifier(dataset_cuid)
        super().__init__(project, f"datasets/{self._key}")

    def _validate(self, data: dict) -> None:
        check(data["datasetCuid"] == self._key, "Dataset ID mismatch.")
        check(isinstance(data.get("datasetName"), str), "Invalid dataset name.")

    @property
    def id(self) -> str:
        return f"dataset:{self.dataset_cuid}"

    @property
    def dataset_cuid(self) -> str:
        return self._ensure_data()["datasetCuid"]

    @property
    def name(self) -> str:
        return self._ensure_data()["datasetName"]

    @property
    def paths(self) -> list[str]:
        return self._ensure_data().get("paths") or []

    @property
    def target_samples(self) -> int | None:
        return self._ensure_data().get("targetSamples")

    @property
    def ref(self) -> Dataset:
        return Dataset(id=self.dataset_cuid)

    def evals(self, *, page=1, size=20) -> Evaluations:
        return self._project.evals(dataset_cuid=self.dataset_cuid, page=page, size=size)
