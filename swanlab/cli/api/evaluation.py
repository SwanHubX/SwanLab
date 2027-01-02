"""Read-only evaluation and resource queries using the public API."""

from __future__ import annotations

from typing import Callable

import click

from swanlab.api import Api
from swanlab.api.evaluation import read_error
from swanlab.api.typings.common import ApiResponseType

from .helper import PAGE_SIZE_TYPE, api_command


def _result(read: Callable) -> ApiResponseType:
    """Resolve nested calls and all requested pages before the CLI serializes the result."""
    try:
        return ApiResponseType(ok=True, data=read())
    except Exception as exc:
        return ApiResponseType(ok=False, errmsg=read_error(exc))


@click.group("eval")
def eval_cli():
    """Read evaluations, summaries and sample scores."""


@eval_cli.command("info")
@click.argument("path")
@api_command
def get_eval(path: str, api: Api) -> ApiResponseType:
    """Get evaluation details by workspace/project/eval_id or workspace/project/slug."""
    return api.eval(path).wrapper()


@eval_cli.command("list")
@click.argument("project_path")
@click.option("--page_num", "-n", type=click.IntRange(min=1), default=1, help="First page to fetch.")
@click.option("--page_size", "-s", type=PAGE_SIZE_TYPE, default="20", help="Evaluations per page.")
@click.option("--all", "fetch_all", is_flag=True, help="Fetch all pages from the selected page.")
@click.option("--run-id", help="Filter by the training run CUID.")
@click.option("--dataset-cuid", help="Filter by the dataset CUID.")
@click.option("--standalone", is_flag=True, help="Only evaluations without a training run.")
@click.option("--status", type=click.Choice(["RUNNING", "FINISHED", "FAILED"]))
@click.option("--rule", help="Scoring rule, e.g. exact@v1.")
@click.option("--search", "q", help="Search evaluations.")
@api_command
def list_evals(
    project_path: str, page_num: int, page_size: str, fetch_all: bool, api: Api, **filters
) -> ApiResponseType:
    """List evaluations in workspace/project. Choose at most one run, dataset or standalone filter."""
    results = api.evals(project_path, page=page_num, size=int(page_size), all=fetch_all, **filters)
    return results.wrapper()


@eval_cli.command("summary")
@click.argument("path")
@api_command
def get_summary(path: str, api: Api) -> ApiResponseType:
    """Get saved aggregate metrics for workspace/project/eval_id."""
    return _result(api.eval(path).summary)


@eval_cli.command("samples")
@click.argument("path")
@click.option("--metric", help="Filter by metric name.")
@click.option("--judged", type=click.Choice(["correct", "incorrect", "failed", "unjudged"]))
@click.option("--search", "q", help="Search sample scores.")
@click.option("--page_num", "-n", type=click.IntRange(min=1), default=1, help="Page number.")
@click.option("--page_size", "-s", type=click.IntRange(1, 100), default=20, help="Sample scores per page.")
@api_command
def list_samples(path: str, page_num: int, page_size: int, api: Api, **filters) -> ApiResponseType:
    """Read a page of sample scores for workspace/project/eval_id."""

    def read():
        page = api.eval(path).samples(page=page_num, size=page_size, **filters)
        return dict(list=page.items, total=page.total, page=page.page, size=page.size)

    return _result(read)


@eval_cli.command("sample")
@click.argument("path")
@click.option("--sample-id", required=True, help="Sample ID used in log_sample().")
@click.option("--metric", required=True, help="Metric name.")
@api_command
def get_sample(path: str, sample_id: str, metric: str, api: Api) -> ApiResponseType:
    """Get the score and available text for one sample in workspace/project/eval_id."""
    return _result(lambda: api.eval(path).sample(sample_id, metric=metric))


@click.group("dataset")
def dataset_cli():
    """Read dataset metadata."""


@dataset_cli.command("info")
@click.argument("path")
@api_command
def get_dataset(path: str, api: Api) -> ApiResponseType:
    """Get a dataset by workspace/project/dataset_cuid."""
    return api.dataset(path).wrapper()


@click.group("checkpoint")
def checkpoint_cli():
    """Read checkpoint metadata."""


@checkpoint_cli.command("info")
@click.argument("path")
@api_command
def get_checkpoint(path: str, api: Api) -> ApiResponseType:
    """Get a checkpoint by workspace/project/checkpoint_id."""
    return api.checkpoint(path).wrapper()
