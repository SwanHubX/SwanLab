"""Resource declarations and immutable project query results."""

from __future__ import annotations

from dataclasses import dataclass, field
from os import PathLike
from typing import Generic, Sequence, TypeVar, Union

PathValue = Union[str, PathLike[str]]
Paths = Union[PathValue, Sequence[PathValue]]


@dataclass(frozen=True)
class RunInfo:
    """Server-side identity only. Keeping a checkpoint never keeps the Run or its credentials alive."""

    workspace: str
    project: str
    project_id: str
    run_id: str
    host: str | None = None
    web_host: str | None = None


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


@dataclass(frozen=True)
class Node:
    id: str
    kind: str
    data: dict = field(repr=False)
    lineage_url: str

    @property
    def name(self):
        return self.data.get("name") or self.data.get("datasetName") or self.data.get("runName") or self.id


@dataclass(frozen=True)
class Edge:
    source: Node
    target: Node
    role: str


@dataclass(frozen=True)
class Coverage:
    returned_evals: int
    evals_total: int
    loaded_training: int
    training_total: int | None
    complete: bool


@dataclass(frozen=True)
class TrainingPage:
    loaded: int
    total: int
    next_page: int | None


@dataclass(frozen=True)
class Neighbors:
    items: list[Edge]
    coverage: Coverage

    @property
    def complete(self):
        return self.coverage.complete
