"""
Usage:
------
import optuna
from swanlab.integration.optuna import SwanLabCallback


def objective(trial):
    x = trial.suggest_float("x", -10, 10)
    return (x - 2) ** 2


study = optuna.create_study(study_name="my-study")
study.optimize(
    objective,
    n_trials=20,
    callbacks=[SwanLabCallback(project="optuna-demo", mode="local")],
)
------
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence

import swanlab

try:
    import optuna
    from optuna.trial import TrialState
except ImportError as e:
    raise ImportError(
        "The Optuna integration requires the 'optuna' package. Please install it by running:\n    pip install optuna"
    ) from e


# ---------------------------------------------------------------------------
# SwanLabCallback
# ---------------------------------------------------------------------------


class SwanLabCallback:
    """Pass to ``study.optimize`` callbacks to log each finished trial as one SwanLab run.

    Trials of the same study share a group (the study name by default). Each run
    receives the trial's parameters in its config and the objective value(s) as
    metrics. All keyword arguments are forwarded to :func:`swanlab.init`; values
    you pass explicitly take precedence over the defaults this callback generates.
    If a run is already active (e.g. initialized inside the objective), the trial
    is recorded into it instead, and the run is left open. Note that Optuna only
    invokes callbacks for failed trials when their exception type is included in
    ``study.optimize``'s ``catch`` argument.
    """

    def __init__(
        self,
        *,
        metric_name: str = "value",
        metric_names: Optional[Sequence[str]] = None,
        **swanlab_init_kwargs: Any,
    ) -> None:
        self._metric_name = metric_name
        self._metric_names = list(metric_names) if metric_names is not None else None
        self._init_kwargs = swanlab_init_kwargs

    def __call__(self, study: "optuna.Study", trial: "optuna.trial.FrozenTrial") -> None:
        metrics = self._get_metrics(trial)
        tags = self._get_tags(trial)

        if swanlab.has_run():
            # The run belongs to the user, record the trial into it and never finish it.
            self._record_into_active_run(trial, metrics)
            return

        config = self._get_config(trial)
        swanlab.init(
            group=self._init_kwargs.get("group", study.study_name),
            name=self._init_kwargs.get("name", f"trial-{trial.number}"),
            config=config,
            tags=tags,
            **self._extra_init_kwargs(),
        )
        if metrics:
            swanlab.log(metrics)
        swanlab.finish(state="crashed" if trial.state == TrialState.FAIL else "success")

    # --- helpers ---

    def _extra_init_kwargs(self) -> Dict[str, Any]:
        """Remove keys with generated defaults so explicit user values survive."""
        return {k: v for k, v in self._init_kwargs.items() if k not in ("group", "name", "config", "tags")}

    def _get_config(self, trial: "optuna.trial.FrozenTrial") -> Dict[str, Any]:
        user_config = self._init_kwargs.get("config")
        config = dict(user_config) if isinstance(user_config, dict) else {}
        config.update(trial.params)
        config["trial_number"] = trial.number
        return config

    def _get_metrics(self, trial: "optuna.trial.FrozenTrial") -> Dict[str, Any]:
        values = trial.values
        if values is None:
            return {}
        names = self._metric_names
        if names is None or len(names) != len(values):
            if len(values) == 1:
                names = [self._metric_name]
            else:
                names = [f"{self._metric_name}_{i}" for i in range(len(values))]
        return {name: value for name, value in zip(names, values) if value is not None}

    def _get_tags(self, trial: "optuna.trial.FrozenTrial") -> List[str]:
        user_tags = self._init_kwargs.get("tags") or []
        state_tags = {TrialState.PRUNED: "PRUNED", TrialState.FAIL: "FAIL"}
        tag = state_tags.get(trial.state)
        return [*user_tags, tag] if tag else list(user_tags)

    def _record_into_active_run(self, trial: "optuna.trial.FrozenTrial", metrics: Dict[str, Any]) -> None:
        run = swanlab.get_run()
        update: Dict[str, Any] = dict(trial.params)
        update["trial_number"] = trial.number
        run.config.update(update)
        if metrics:
            swanlab.log(metrics)


__all__ = ["SwanLabCallback"]
