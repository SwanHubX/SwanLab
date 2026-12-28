"""
Docs: https://docs.swanlab.cn/guide_cloud/integration/integration-optuna.html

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

import functools
import warnings
from typing import Any, Callable, Dict, List, Optional, Sequence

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

    Set ``log_trial_duration=True`` to record Optuna's trial duration in seconds as
    ``optuna/duration_seconds`` when available. An objective with this name takes precedence.
    Decorate the objective with :meth:`track_in_swanlab` to log intermediate metrics live
    inside a per-trial run.

    Only serial optimization is supported: keep ``study.optimize(n_jobs=1)``, since
    swanlab runs are process-global and concurrent trials would collide.
    """

    def __init__(
        self,
        *,
        log_trial_duration: bool = False,
        metric_name: str = "value",
        metric_names: Optional[Sequence[str]] = None,
        **swanlab_init_kwargs: Any,
    ) -> None:
        self._log_trial_duration = log_trial_duration
        self._metric_name = metric_name
        self._metric_names = list(metric_names) if metric_names is not None else None
        self._init_kwargs = swanlab_init_kwargs
        self._decorated_trial_number: Optional[int] = None
        self._aborted_trial_number: Optional[int] = None

    def track_in_swanlab(self) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
        """Decorate an objective to manage a per-trial run for live ``swanlab.log`` calls."""

        def decorator(func: Callable[..., Any]) -> Callable[..., Any]:
            @functools.wraps(func)
            def wrapper(trial: "optuna.trial.Trial") -> Any:
                if swanlab.has_run():
                    return func(trial)
                self._init_decorated_run(trial)
                try:
                    return func(trial)
                except optuna.TrialPruned:
                    raise
                except BaseException:
                    self._abort_decorated_run(trial)
                    raise

            return wrapper

        return decorator

    def __call__(self, study: "optuna.Study", trial: "optuna.trial.FrozenTrial") -> None:
        if self._aborted_trial_number == trial.number:
            self._aborted_trial_number = None
            return

        metrics = self._get_metrics(trial)
        if self._log_trial_duration and (duration := trial.duration) is not None:
            metrics.setdefault("optuna/duration_seconds", duration.total_seconds())
        tags = self._get_tags(trial)

        if self._decorated_trial_number == trial.number:
            self._decorated_trial_number = None
            if swanlab.has_run():
                self._finish_decorated_run(trial, metrics)
                return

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

    def _get_tags(self, trial: "optuna.trial.FrozenTrial") -> List[str]:
        user_tags = self._init_kwargs.get("tags") or []
        tag = self._get_state_tag(trial)
        return [*user_tags, tag] if tag else list(user_tags)

    @staticmethod
    def _get_state_tag(trial: "optuna.trial.FrozenTrial") -> Optional[str]:
        return {TrialState.PRUNED: "PRUNED", TrialState.FAIL: "FAIL"}.get(trial.state)

    def _init_decorated_run(self, trial: "optuna.trial.Trial") -> None:
        user_config = self._init_kwargs.get("config")
        config = dict(user_config) if isinstance(user_config, dict) else {}
        config["FRAMEWORK"] = "optuna"
        config["trial_number"] = trial.number
        swanlab.init(
            group=self._init_kwargs.get("group", trial.study.study_name),
            name=self._init_kwargs.get("name", f"trial-{trial.number}"),
            config=config,
            tags=list(self._init_kwargs.get("tags") or []),
            **self._extra_init_kwargs(),
        )
        self._decorated_trial_number = trial.number
        self._aborted_trial_number = None

    def _abort_decorated_run(self, trial: "optuna.trial.Trial") -> None:
        self._decorated_trial_number = None
        self._aborted_trial_number = trial.number
        if not swanlab.has_run():
            return
        run = swanlab.get_run()
        update: Dict[str, Any] = {"FRAMEWORK": "optuna"}
        update.update(trial.params)
        update["trial_number"] = trial.number
        update["trial_state"] = "FAIL"
        run.config.update(update)
        swanlab.finish(state="crashed")

    def _finish_decorated_run(self, trial: "optuna.trial.FrozenTrial", metrics: Dict[str, Any]) -> None:
        run = swanlab.get_run()
        run.config.update(self._get_trial_update(trial))
        if metrics:
            swanlab.log(metrics)
        swanlab.finish(state="crashed" if trial.state == TrialState.FAIL else "success")

    def _get_trial_update(self, trial: "optuna.trial.FrozenTrial") -> Dict[str, Any]:
        update: Dict[str, Any] = {"FRAMEWORK": "optuna"}
        update.update(trial.params)
        update["trial_number"] = trial.number
        # Tags cannot be changed after init, so fall back to config for the state
        state = self._get_state_tag(trial)
        if state:
            update["trial_state"] = state
        return update

    def _record_into_active_run(self, trial: "optuna.trial.FrozenTrial", metrics: Dict[str, Any]) -> None:
        run = swanlab.get_run()
        run.config.update(self._get_trial_update(trial))
        if metrics:
            swanlab.log(metrics)


__all__ = ["SwanLabCallback"]
