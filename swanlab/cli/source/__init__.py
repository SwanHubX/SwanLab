"""
@author: cunyue
@file: __init__.py
@time: 2026/12/2
@description: Source CLI：log / list / get
"""

from typing import Optional

import click
import orjson

from swanlab.api import Api
from swanlab.api.typings.common import ApiResponseType
from swanlab.cli.api.helper import api_command
from swanlab.exceptions import ApiError
from swanlab.sdk.source import Source


@click.group("source")
def source_cli():
    """Inspect and register SwanLab sources (datasets, models, ...)."""
    pass


def _parse_metadata(raw: Optional[str]) -> Optional[dict]:
    if raw is None:
        return None
    try:
        value = orjson.loads(raw)
    except orjson.JSONDecodeError as exc:
        raise click.BadParameter(f"metadata must be a JSON object: {exc}") from None
    if not isinstance(value, dict):
        raise click.BadParameter("metadata must be a JSON object.")
    return value


@source_cli.command("log")
@click.argument("name", required=True)
@click.option("--type", "source_type", required=True, type=str, help="Source type, e.g. dataset or model.")
@click.option("--uri", "uris", multiple=True, required=True, help="External URI; repeat for multiple URIs.")
@click.option("--metadata", default=None, type=str, help="Version metadata as a JSON object string.")
@click.option("--alias", "aliases", multiple=True, help="Alias pointing at the new version; repeatable.")
@click.option("--project", default=None, type=str, help="Project name. Defaults to the configured project.")
@click.option("--workspace", default=None, type=str, help="Workspace name. Defaults to the authenticated user.")
@click.option("--json", "as_json", is_flag=True, default=False, help="Print machine-readable JSON.")
@api_command
def log_source(
    name: str,
    source_type: str,
    uris: tuple,
    metadata: Optional[str],
    aliases: tuple,
    project: Optional[str],
    workspace: Optional[str],
    as_json: bool,
    api: Api,
) -> ApiResponseType:
    """Register a source as a project production without creating a run.

    Example: swanlab source log imagenet --type dataset --uri s3://bucket/a --alias raw
    """
    source = Source(name, type=source_type, uri=list(uris), metadata=_parse_metadata(metadata))
    version = api.log_source(source, aliases=list(aliases))
    return ApiResponseType(ok=True, data=version)


@source_cli.command("list")
@click.option("--type", "source_type", default=None, type=str, help="Filter by source type.")
@click.option("--search", default=None, type=str, help="Search source names.")
@click.option("--page", default=1, type=click.IntRange(min=1), show_default=True, help="Page number.")
@click.option("--size", default=20, type=click.IntRange(min=1), show_default=True, help="Page size.")
@click.option("--project", default=None, type=str, help="Project name. Defaults to the configured project.")
@click.option("--workspace", default=None, type=str, help="Workspace name. Defaults to the authenticated user.")
@click.option("--json", "as_json", is_flag=True, default=False, help="Print machine-readable JSON.")
@api_command
def list_source(
    source_type: Optional[str],
    search: Optional[str],
    page: int,
    size: int,
    project: Optional[str],
    workspace: Optional[str],
    as_json: bool,
    api: Api,
) -> ApiResponseType:
    """List sources in a project."""
    try:
        data = api.list_sources(type=source_type, search=search, page=page, size=size)
    except ApiError as exc:
        raise click.ClickException(str(exc)) from None
    return ApiResponseType(ok=True, data=data)


@source_cli.command("get")
@click.argument("ref", required=True)
@click.option("--type", "source_type", default=None, type=str, help="Expected source type.")
@click.option("--project", default=None, type=str, help="Project name. Defaults to the configured project.")
@click.option("--workspace", default=None, type=str, help="Workspace name. Defaults to the authenticated user.")
@click.option("--json", "as_json", is_flag=True, default=False, help="Print machine-readable JSON.")
@api_command
def get_source(
    ref: str,
    source_type: Optional[str],
    project: Optional[str],
    workspace: Optional[str],
    as_json: bool,
    api: Api,
) -> ApiResponseType:
    """Get a source version by name:alias / name:vN."""
    try:
        version = api.get_source(ref, type=source_type)
    except ApiError as exc:
        raise click.ClickException(str(exc)) from None
    return ApiResponseType(ok=True, data=version)


__all__ = ["source_cli"]
