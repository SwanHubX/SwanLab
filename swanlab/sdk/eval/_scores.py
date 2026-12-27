"""Metric values and streaming statistics shared by reports and queries."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from fractions import Fraction
from numbers import Real

from .._resources import check


def scalar(value) -> float:
    if getattr(value, "ndim", None) == 0 and callable(getattr(value, "item", None)):
        value = value.item()
    check(isinstance(value, Real) and math.isfinite(value), "Expected a finite metric value.")
    return float(value)


@dataclass(frozen=True)
class Aggregate:
    """An externally computed value with optional counts. Omitted counts remain unknown."""

    value: float
    reported: int | None = None
    valued: int | None = None
    total: int | None = None
    correct: int | None = None
    incorrect: int | None = None
    failed: int | None = None
    unjudged: int | None = None

    def wire(self, name: str) -> dict:
        fields = asdict(self)
        value = scalar(fields.pop("value"))
        counts = {k: v for k, v in fields.items() if v is not None}
        check(all(type(n) is int and 0 <= n < 2**64 for n in counts.values()), "Invalid aggregate count.")
        return dict(metric=name, avgValue=value, **counts)

    @classmethod
    def from_row(cls, row: dict) -> Aggregate:
        counts = {key: row.get(key) for key in cls.__dataclass_fields__ if key != "value"}
        return cls(scalar(row["avgValue"]), **counts)


@dataclass(frozen=True)
class Score:
    """Optional judgement and diagnostic text for one score."""

    value: float | None
    judged: str | None = None
    reason: str | None = None

    @classmethod
    def parse(cls, value) -> Score:
        score = value if isinstance(value, cls) else cls(value)
        number, judged = score.value, score.judged
        item = getattr(number, "item", None)
        if getattr(number, "ndim", None) == 0 and callable(item):
            number = item()
        if isinstance(number, bool) and judged is None:
            judged = "correct" if number else "incorrect"
        check(
            judged in (None, "correct", "incorrect", "failed") and (judged == "failed") == (number is None),
            "Only failed judgements omit the score.",
        )
        if score.reason is not None:
            text(score.reason)
        return cls(None if number is None else scalar(number), judged, score.reason)


def text(value) -> str:
    check(isinstance(value, str) and len(value.encode()) <= 4096, "Output and reason must be at most 4096 UTF-8 bytes.")
    return value


class Mean:
    def __init__(self):
        self.counts = dict(correct=0, incorrect=0, failed=0, unjudged=0)
        self.count = 0
        self.total = Fraction()

    def add(self, score: Score):
        self.counts[score.judged or "unjudged"] += 1
        if score.value is not None:
            # Exact rational accumulation avoids overflow even for means of two max floats.
            self.total += Fraction(score.value)
            self.count += 1

    def result(self) -> Aggregate:
        check(self.count, "Mean aggregation needs at least one numeric score for each metric.")
        return Aggregate(
            float(self.total / self.count),
            reported=sum(self.counts.values()),
            valued=self.count,
            total=self.count,
            **self.counts,
        )
