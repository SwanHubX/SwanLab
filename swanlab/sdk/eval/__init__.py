"""Evaluation reporting and read-only training identity."""

from ..cmd.eval import init
from ..internal.eval.evaluation import Evaluation
from ..internal.eval.metrics import Aggregate, Score
from ..internal.eval.source import run_info
from ..typings.eval import RunInfo

__all__ = [
    "init",
    "Evaluation",
    "Aggregate",
    "Score",
    "run_info",
    "RunInfo",
]
