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
import json
import os
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import yaml

import swanlab

try:
    import optuna
    from optuna.trial import TrialState
except ImportError as e:
    raise ImportError(
        "The Optuna integration requires the 'optuna' package. Please install it by running:\n    pip install optuna"
    ) from e


def _load_config_file(config: Any) -> Dict[str, Any]:
    """Load a config from a dict or JSON/YAML file path."""
    if config is None:
        return {}
    if isinstance(config, dict):
        return dict(config)
    if not isinstance(config, (str, os.PathLike)):
        raise ValueError(f"Invalid config type: {type(config).__name__}. Expected dict, str, or PathLike.")

    path = Path(config)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as f:
            suffix = path.suffix.lower()
            if suffix == ".json":
                data = json.load(f)
            elif suffix in (".yaml", ".yml"):
                data = yaml.safe_load(f)
            else:
                content = f.read()
                try:
                    data = json.loads(content)
                except json.JSONDecodeError:
                    data = yaml.safe_load(content)
    except Exception as e:
        raise ValueError(f"Error parsing config file {path}: {e}") from e

    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"Config file must contain a mapping, got {type(data).__name__}.")
    return dict(data)


# ---------------------------------------------------------------------------
# SwanLabCallback
# ---------------------------------------------------------------------------


class SwanLabCallback:
    """Pass to ``study.optimize`` callbacks: each finished trial becomes one SwanLab run.

    Extra kwargs are forwarded to :func:`swanlab.init`; ``group`` defaults to the study
    name and ``name`` to ``trial-{number}`` (a custom ``name`` is suffixed with
    ``-trial-{number}``). Trial params go to config and objective values to metrics.
    Active runs are reused and left open. Set ``log_trial_duration=True`` to record
    ``optuna/duration_seconds``, and use :meth:`track_in_swanlab` for live logging.
    Only serial optimization (``n_jobs=1``) is supported.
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
        self._user_config = self._load_user_config(swanlab_init_kwargs.get("config"))
        self._decorated_trial_key: Optional[Tuple[Any, int]] = None
        self._aborted_trial_key: Optional[Tuple[Any, int]] = None

    def track_in_swanlab(self) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
        """Decorate an objective to log intermediate metrics in a per-trial run.

        Use with the same callback passed to ``study.optimize`` and ``n_jobs=1``.
        Active runs are reused and left open; pruned trials are finished by the callback,
        and uncaught exceptions finish the run as ``crashed`` (``KeyboardInterrupt`` as
        ``aborted``). Do not call ``swanlab.finish()`` inside the objective.

        Example::

            @callback.track_in_swanlab()
            def objective(trial):
                x = trial.suggest_float("x", -10, 10)
                swanlab.log({"loss": x**2})
                return x**2

            study.optimize(objective, n_trials=20, callbacks=[callback])
        """

        def decorator(func: Callable[..., Any]) -> Callable[..., Any]:
            @functools.wraps(func)
            def wrapper(*args: Any, **kwargs: Any) -> Any:
                trial = kwargs.get("trial")
                if not isinstance(trial, optuna.trial.Trial):
                    trial = next((arg for arg in reversed(args) if isinstance(arg, optuna.trial.Trial)), None)
                if trial is None:
                    raise TypeError("track_in_swanlab objective must receive an Optuna trial")

                self._decorated_trial_key = None
                self._aborted_trial_key = None
                if swanlab.has_run():
                    return func(*args, **kwargs)
                self._init_decorated_run(trial)
                try:
                    return func(*args, **kwargs)
                except optuna.TrialPruned:
                    raise
                except BaseException as exc:
                    self._abort_decorated_run(trial, exc)
                    raise

            return wrapper

        return decorator

    def __call__(self, study: "optuna.Study", trial: "optuna.trial.FrozenTrial") -> None:
        trial_key = (study, trial.number)
        if self._aborted_trial_key == trial_key:
            self._aborted_trial_key = None
            return
        self._aborted_trial_key = None

        metrics = self._get_metrics(trial)
        if self._log_trial_duration and (duration := trial.duration) is not None:
            metrics.setdefault("optuna/duration_seconds", duration.total_seconds())
        tags = self._get_tags(trial)

        is_decorated = self._decorated_trial_key == trial_key
        self._decorated_trial_key = None
        if is_decorated:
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
            name=self._get_run_name(trial.number),
            config=config,
            tags=tags,
            **self._extra_init_kwargs(),
        )
        if metrics:
            swanlab.log(metrics)
        if trial.state == TrialState.FAIL:
            swanlab.finish(state="crashed", error="Optuna trial failed")
        else:
            swanlab.finish(state="success")

    # --- helpers ---

    def _extra_init_kwargs(self) -> Dict[str, Any]:
        """Remove keys with generated defaults so explicit user values survive."""
        return {k: v for k, v in self._init_kwargs.items() if k not in ("group", "name", "config", "tags")}

    def _get_run_name(self, trial_number: int) -> str:
        name = self._init_kwargs.get("name")
        if name is None:
            return f"trial-{trial_number}"
        return f"{name}-trial-{trial_number}"

    @staticmethod
    def _load_user_config(config: Any) -> Dict[str, Any]:
        if not config:
            return {}
        return _load_config_file(config)

    def _get_user_config(self) -> Dict[str, Any]:
        return dict(self._user_config)

    def _get_config(self, trial: "optuna.trial.FrozenTrial") -> Dict[str, Any]:
        config = self._get_user_config()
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
        config = self._get_user_config()
        config["FRAMEWORK"] = "optuna"
        config["trial_number"] = trial.number
        swanlab.init(
            group=self._init_kwargs.get("group", trial.study.study_name),
            name=self._get_run_name(trial.number),
            config=config,
            tags=list(self._init_kwargs.get("tags") or []),
            **self._extra_init_kwargs(),
        )
        self._decorated_trial_key = (trial.study, trial.number)
        self._aborted_trial_key = None

    def _abort_decorated_run(self, trial: "optuna.trial.Trial", exc: BaseException) -> None:
        self._decorated_trial_key = None
        self._aborted_trial_key = (trial.study, trial.number)
        if not swanlab.has_run():
            return
        run = swanlab.get_run()
        update: Dict[str, Any] = {"FRAMEWORK": "optuna"}
        update.update(trial.params)
        update["trial_number"] = trial.number
        update["trial_state"] = "FAIL"
        run.config.update(update)
        if isinstance(exc, KeyboardInterrupt):
            swanlab.finish(state="aborted", error="KeyboardInterrupt by user")
        else:
            swanlab.finish(state="crashed", error=f"{type(exc).__name__}: {exc}")

    def _finish_decorated_run(self, trial: "optuna.trial.FrozenTrial", metrics: Dict[str, Any]) -> None:
        run = swanlab.get_run()
        run.config.update(self._get_trial_update(trial))
        if metrics:
            swanlab.log(metrics)
        if trial.state == TrialState.FAIL:
            swanlab.finish(state="crashed", error="Optuna trial failed")
        else:
            swanlab.finish(state="success")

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
