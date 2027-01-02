"""Metric values and streaming statistics shared by reports and queries."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, replace
from numbers import Real
from typing import Mapping

from .validation import check, label


def metric_names(names) -> tuple[str, ...]:
    check(isinstance(names, (tuple, list, Mapping)) and 1 <= len(names) <= 100, "Provide 1 to 100 metrics.")
    check(len(set(names)) == len(names), "Provide unique metrics in order.")
    check(all(label(k).strip("./") == k and len(k.encode()) <= 128 for k in names), "Invalid metric name.")
    return tuple(names)


def registered_metrics(names) -> tuple[str, ...]:
    """The service also accepts names with leading or trailing dots and slashes."""
    check(isinstance(names, list) and len(names) <= 100, "Invalid evaluation metrics.")
    check(
        all(
            isinstance(name, str)
            and name == name.strip().strip("\ufeff")
            and not re.search(r"[\x00-\x1f\x7f-\x9f\ud800-\udfff]", name)
            and 1 <= len(name.encode()) <= 128
            for name in names
        ),
        "Invalid registered metric name.",
    )
    check(len(set(names)) == len(names), "Duplicate registered metric.")
    return tuple(names)


def _unwrap(value):
    if getattr(value, "ndim", None) == 0 and callable(getattr(value, "item", None)):
        return value.item()
    return value


def _scalar(value) -> float:
    check(
        (type(value) in (int, float, bool) or isinstance(value, Real)) and math.isfinite(value),
        "Expected a finite metric value.",
    )
    return float(value)


@dataclass(frozen=True)
class Aggregate:
    """An externally computed value with optional counts. Omitted counts remain unknown."""

    value: float
    reported: int | None = None
    valued: int | None = None
    correct: int | None = None
    incorrect: int | None = None
    failed: int | None = None
    unjudged: int | None = None

    def _counts(self) -> dict:
        counts = {k: v for k, v in vars(self).items() if k != "value" and v is not None}
        # Keep counts exactly representable by JavaScript clients.
        check(all(type(n) is int and 0 <= n < 2**53 for n in counts.values()), "Invalid aggregate count.")
        return counts

    def wire(self, name: str) -> dict:
        return dict(metric=name, avgValue=self.value, **self._counts())

    @classmethod
    def parse(cls, value, count: int | None) -> Aggregate:
        if isinstance(value, cls):
            item = replace(
                value, value=_scalar(_unwrap(value.value)), reported=count if count is not None else value.reported
            )
        else:
            item = cls(_scalar(_unwrap(value)), reported=count)
        item._counts()
        return item

    @classmethod
    def from_row(cls, row: dict) -> Aggregate:
        counts = {key: row.get(key) for key in cls.__dataclass_fields__ if key != "value"}
        return cls(_scalar(_unwrap(row["avgValue"])), **counts)


@dataclass(frozen=True)
class Score:
    """Optional judgement and diagnostic text for one score."""

    value: float | None
    judged: str | None = None
    reason: str | None = None

    @classmethod
    def parse(cls, value) -> Score:
        if isinstance(value, cls):
            number, judged, reason = value.value, value.judged, value.reason
        else:
            number, judged, reason = value, None, None
        number = _unwrap(number)
        if isinstance(number, bool) and judged is None:
            judged = "correct" if number else "incorrect"
        check(
            judged in (None, "correct", "incorrect", "failed") and (judged == "failed") == (number is None),
            "Only failed judgements omit the score.",
        )
        if reason is not None:
            text(reason)
        return cls(None if number is None else _scalar(number), judged, reason)


def text(value) -> str:
    check(isinstance(value, str) and len(value.encode()) <= 4096, "Output and reason must be at most 4096 UTF-8 bytes.")
    return value


class Metric:
    """A streaming mean with an optional explicit final value."""

    def __init__(self):
        self.counts = dict(correct=0, incorrect=0, failed=0, unjudged=0)
        self.count = 0
        self._sum = 0
        self._denominator = 1
        self.reported: Aggregate | None = None

    def add(self, score: Score):
        self.counts[score.judged or "unjudged"] += 1
        if score.value is not None:
            # Float denominators are powers of two. Align to the larger one and
            # sum integers exactly, even when two finite floats would overflow.
            numerator, denominator = score.value.as_integer_ratio()
            if denominator > self._denominator:
                self._sum *= denominator // self._denominator
                self._denominator = denominator
            self._sum += numerator * (self._denominator // denominator)
            self.count += 1

    @property
    def recorded(self) -> bool:
        """A failed judgement still counts as an attempt and needs a valid final value."""
        return self.reported is not None or any(self.counts.values())

    def result(self) -> Aggregate:
        if self.reported is not None:
            return self.reported
        check(self.count, "Mean aggregation needs at least one numeric score for each metric.")
        return Aggregate(
            self._sum / (self._denominator * self.count),
            reported=sum(self.counts.values()),
            valued=self.count,
            **self.counts,
        )
