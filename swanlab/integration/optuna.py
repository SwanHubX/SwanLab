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

import warnings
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
    """Pass to ``study.optimize`` callbacks: each finished trial becomes one SwanLab run.

    Same-study trials share a group (the study name by default); trial parameters go
    into the run config and objective value(s) become metrics. Extra keyword arguments
    are forwarded to :func:`swanlab.init`. If a run is already active, the trial is
    recorded into it instead (state in config, since tags cannot be added post-init)
    and the run is left open. Failed trials only reach callbacks when ``catch`` includes them.
    Only serial optimization is supported: keep ``study.optimize(n_jobs=1)``, since
    swanlab runs are process-global and concurrent trials would collide.

    Set ``log_intermediate_values=True`` to log ``trial.report()`` values at their
    original steps when each trial ends. ``intermediate_metric_name`` defaults to
    ``intermediate_value`` and must differ from the objective name. In an active
    run, the callback prefixes each curve with ``trial-{number}/``.
    """

    def __init__(
        self,
        *,
        metric_name: str = "value",
        metric_names: Optional[Sequence[str]] = None,
        log_intermediate_values: bool = False,
        intermediate_metric_name: str = "intermediate_value",
        **swanlab_init_kwargs: Any,
    ) -> None:
        self._metric_name = metric_name
        self._metric_names = list(metric_names) if metric_names is not None else None
        if log_intermediate_values:
            if not intermediate_metric_name.strip():
                raise ValueError("intermediate_metric_name must not be empty")
            # Optuna only supports trial.report() for a single objective.
            objective_name = (
                self._metric_names[0] if self._metric_names and len(self._metric_names) == 1 else metric_name
            )
            if intermediate_metric_name == objective_name:
                raise ValueError("intermediate_metric_name must differ from the objective metric name")
        self._intermediate_metric_name = intermediate_metric_name if log_intermediate_values else None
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
        self._log_intermediate_values(trial)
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
        config["FRAMEWORK"] = "optuna"
        config.update(trial.params)
        config["trial_number"] = trial.number
        return config

    def _get_metrics(self, trial: "optuna.trial.FrozenTrial") -> Dict[str, Any]:
        values = trial.values
        if values is None:
            return {}
        names = self._metric_names
        if names is None or len(names) != len(values):
            if names is not None:
                warnings.warn(
                    f"metric_names has {len(names)} names but the study has {len(values)} objectives; "
                    f"falling back to generated names (base: {self._metric_name!r}).",
                    stacklevel=2,
                )
            if len(values) == 1:
                names = [self._metric_name]
            else:
                names = [f"{self._metric_name}_{i}" for i in range(len(values))]
        return {name: value for name, value in zip(names, values) if value is not None}

    def _log_intermediate_values(self, trial: "optuna.trial.FrozenTrial", *, active_run: bool = False) -> None:
        name = self._intermediate_metric_name
        if name is None:
            return
        if active_run:
            name = f"trial-{trial.number}/{name}"
        for step, value in sorted(trial.intermediate_values.items()):
            swanlab.log({name: value}, step=step)

    def _get_tags(self, trial: "optuna.trial.FrozenTrial") -> List[str]:
        user_tags = self._init_kwargs.get("tags") or []
        tag = self._get_state_tag(trial)
        return [*user_tags, tag] if tag else list(user_tags)

    @staticmethod
    def _get_state_tag(trial: "optuna.trial.FrozenTrial") -> Optional[str]:
        return {TrialState.PRUNED: "PRUNED", TrialState.FAIL: "FAIL"}.get(trial.state)

    def _record_into_active_run(self, trial: "optuna.trial.FrozenTrial", metrics: Dict[str, Any]) -> None:
        run = swanlab.get_run()
        update: Dict[str, Any] = {"FRAMEWORK": "optuna"}
        update.update(trial.params)
        update["trial_number"] = trial.number
        # Tags cannot be changed after init, so fall back to config for the state
        state = self._get_state_tag(trial)
        if state:
            update["trial_state"] = state
        run.config.update(update)
        self._log_intermediate_values(trial, active_run=True)
        if metrics:
            swanlab.log(metrics)


__all__ = ["SwanLabCallback"]
