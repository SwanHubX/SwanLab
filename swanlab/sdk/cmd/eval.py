"""Validate an online evaluation command before allocating a project connection."""

from __future__ import annotations

import re
from typing import Sequence

from swanlab.sdk.internal.eval.diagnostics import safe_cleanup
from swanlab.sdk.internal.eval.evaluation import Evaluation
from swanlab.sdk.internal.eval.metrics import metric_names
from swanlab.sdk.internal.eval.reporting import ReportingProject
from swanlab.sdk.internal.eval.resources import Checkpoint, Dataset
from swanlab.sdk.internal.eval.source import TrainingSource
from swanlab.sdk.internal.eval.transport import resolve_settings
from swanlab.sdk.internal.eval.validation import Invalid, check, eval_slug, identifier, integer, label
from swanlab.sdk.internal.settings import Settings
from swanlab.sdk.typings.eval import RunInfo

from .guard import on_command_error


def _source(
    run: RunInfo | str | None, checkpoint: Checkpoint | None, step: int | None
) -> tuple[RunInfo | None, str | None, int | None]:
    owner = checkpoint._owner if checkpoint else None
    run_id = None
    if isinstance(run, str):
        run_id = run
    elif run is not None:
        check(
            not owner or (owner.project_id, owner.run_id, owner.host) == (run.project_id, run.run_id, run.host),
            "Checkpoint belongs to another training run.",
        )
        owner = run
    if owner:
        check(run_id is None or run_id == owner.run_id, "Checkpoint belongs to another training run.")
        run_id = owner.run_id
    run_id = identifier(run_id) if run_id is not None else None
    check(step is None or run_id or checkpoint, "A step requires a run or a checkpoint.")
    check(checkpoint is None or checkpoint.id or run_id, "A new checkpoint requires its producing run.")

    return owner, run_id, step


@on_command_error(Evaluation._failed)
def init(
    project: str | None = None,
    workspace: str | None = None,
    name: str | None = None,
    dataset: Dataset | None = None,
    checkpoint: Checkpoint | None = None,
    run=None,
    step: int | None = None,
    metrics: Sequence[str] | None = None,
    rule: str | None = None,
    mode: str | None = None,
    settings: Settings | dict | None = None,
    id: str | None = None,
) -> Evaluation:
    """Start an online evaluation. Supply a project-scoped id to resume a compatible evaluation.

    Omit id for a new evaluation, even when linking a run or checkpoint. On resume, automatic
    means cover only samples logged in this session. Use log() to supply an overall result.
    """
    slug = eval_slug(id) if id is not None else None
    if not isinstance(dataset, Dataset) or dataset.error:
        raise Invalid("Expected a valid Dataset.")
    check(checkpoint is None or isinstance(checkpoint, Checkpoint) and not checkpoint.error, "Invalid checkpoint.")
    step = integer(step) if step is not None else checkpoint.step if checkpoint else None
    check(checkpoint is None or checkpoint.step in (None, step), "Checkpoint step mismatch.")
    if name is not None:
        label(name)
    if rule is not None:
        check(re.fullmatch(r"[^@\s]+@[^@\s]+", label(rule)) and len(rule.encode()) <= 128, "Use rule='name@version'.")
    names = metric_names(metrics) if metrics is not None else None
    source = TrainingSource(run) if run is not None and not isinstance(run, str) else None
    scope = source or (checkpoint._owner if checkpoint else None)
    if scope:
        check(project in (None, scope.project) and workspace in (None, scope.workspace), "Project mismatch.")
        project, workspace = scope.project, scope.workspace
    config, options = resolve_settings(
        settings, host_hint=source.host if source else None, web_hint=scope.web_host if scope else None
    )
    check((config.mode if mode is None else mode) == "online", "Evaluations require online mode.")
    limit = config.eval.max_samples
    check(limit is None or limit >= 0, "eval.max_samples must be a nonnegative integer or None.")
    project = config.project.name if project is None else project
    workspace = config.project.workspace if workspace is None else workspace
    if not workspace or not project:
        raise Invalid("Specify workspace and project.")
    if source:
        api = source.connect(**options)
        try:
            owner, run_id, step = _source(source.resolve(api), checkpoint, step)
        except BaseException:
            with safe_cleanup("close"):
                api.close()
            raise
    else:
        owner, run_id, step = _source(run, checkpoint, step)
        api = ReportingProject(
            workspace=workspace, project=project, _expected_host=owner.host if owner else None, **options
        )
    return Evaluation._start(
        api,
        owner=owner,
        limit=limit,
        metrics=names,
        slug=slug,
        data=dataset,
        name=name,
        rule=rule,
        run_id=run_id,
        step=step,
        checkpoint=checkpoint,
    )
