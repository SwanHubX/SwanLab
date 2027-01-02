"""Read-only evaluation pages, sample results and lineage snapshots."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Generic, Iterator, TypeVar

T = TypeVar("T")


@dataclass(frozen=True)
class Page(Generic[T]):
    items: list[T]
    total: int
    page: int
    size: int

    def __iter__(self) -> Iterator[T]:
        return iter(self.items)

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
