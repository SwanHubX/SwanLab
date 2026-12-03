import enum
from datetime import datetime
from functools import wraps
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, get_args

import click
import orjson

from swanlab.api import Api
from swanlab.api.typings.common import (
    VALID_PAGE_SIZES,
    ApiColumnClassLiteral,
    ApiColumnDataTypeLiteral,
    ApiMetricKeyClassLiteral,
    ApiMetricKeyTypeLiteral,
    ApiMetricLogLevelLiteral,
    ApiResponseType,
    ApiVisibilityLiteral,
)
from swanlab.exceptions import ApiError, AuthenticationError
from swanlab.utils import generate_id


class _SaveFormatEnum(enum.Enum):
    JSON = "json"


PAGE_SIZE_TYPE = click.Choice([str(s) for s in VALID_PAGE_SIZES])
COLUMN_CLASS_TYPE = click.Choice(list(get_args(ApiColumnClassLiteral)), case_sensitive=False)
COLUMN_DATA_TYPE = click.Choice(list(get_args(ApiColumnDataTypeLiteral)), case_sensitive=False)
METRIC_KEY_TYPE = click.Choice(list(get_args(ApiMetricKeyTypeLiteral)), case_sensitive=False)
METRIC_KEY_CLASS = click.Choice(list(get_args(ApiMetricKeyClassLiteral)), case_sensitive=False)
VISIBILITY_TYPE = click.Choice(list(get_args(ApiVisibilityLiteral)), case_sensitive=False)
METRIC_LOG_LEVEL_TYPE = click.Choice(list(get_args(ApiMetricLogLevelLiteral)), case_sensitive=False)


def format_output(resp: ApiResponseType, *, echo: bool = True) -> bytes:
    """序列化响应为缩进 JSON 并回显；``echo=False`` 时仅序列化（``--save`` 模式下避免刷屏）。"""
    content = orjson.dumps(resp.json(), option=orjson.OPT_INDENT_2)
    if echo:
        click.echo(content)
    return content


def save_output(content: bytes, name: Optional[str] = None, fmt: _SaveFormatEnum = _SaveFormatEnum.JSON) -> bool:
    """保存 JSON 到文件，返回保存是否成功（扩展名不支持时跳过并返回 False）。"""
    if name and name != ".":
        ext = name.rsplit(".", 1)[-1].lower() if "." in name else None
        if ext and ext not in {f.value for f in _SaveFormatEnum}:
            click.echo(f"Warning: unsupported file extension .{ext}, skipped saving.")
            return False
        filename = name
    else:
        filename = f"swanlab-{datetime.now().strftime('%Y%m%d_%H%M%S')}-{generate_id(length=4)}.{fmt.value}"
    with open(filename, "wb") as f:
        f.write(content)
    click.echo(f"Saved to {filename}")
    return True


def human_output(formatter: Callable[[Any], str]) -> Callable:
    """标记命令的人类可读输出格式；未传 ``--json`` 时由 :func:`api_command` 调用。"""

    def decorator(func: Callable) -> Callable:
        setattr(func, "_human_formatter", formatter)
        return func

    return decorator


def api_command(func: Callable) -> Callable:
    """
    SwanLab API CLI 命令统一装饰器。

    为CLI附加 ``--host`` / ``--api-key`` / ``--save`` 选项并注入已认证的 ``api`` 参数；

    - 正常返回： ``{"ok": true, "errmsg": "", "data": ...}``
    - 命令体抛出 ``ValueError``（实体不存在、createdAt 缺失等）：降级为 ``ok=False`` 响应并注入 ``errmsg``
    - 函数带 ``_human_formatter`` 且未传 ``as_json=True`` 时，默认输出人类可读文本；
      ``--json``（``as_json=True``）仍输出机器可读信封
    - 无论成功失败，``--save`` 均保存完整 JSON；保存时不回显原始响应（可能非常长），
      仅提示保存位置，失败时附一行错误摘要；保存失败（如扩展名不支持）时回退回显
    - Api 构造阶段（未登录 / 认证失败）不输出 JSON，通过单行 ClickException 提示认证失败
    """

    @click.option(
        "--host",
        "-h",
        default=None,
        type=str,
        help="The host of the SwanLab online service.",
    )
    @click.option(
        "--api-key",
        "--api_key",
        "-k",
        "api_key",
        default=None,
        type=str,
        help="The API key to use for authentication.",
    )
    @click.option(
        "--save",
        "save_name",
        is_flag=False,
        flag_value=".",
        help="Save output as JSON to current directory.",
    )
    @wraps(func)
    def wrapper(
        *args, host: Optional[str] = None, api_key: Optional[str] = None, save_name: Optional[str] = None, **kwargs
    ):
        try:
            project = kwargs.get("project")
            workspace = kwargs.get("workspace")
            if host is None and api_key is None:
                api = Api(project=project, workspace=workspace)
            else:
                api = Api(host=host, api_key=api_key, project=project, workspace=workspace)
        except (ApiError, AuthenticationError) as e:
            raise click.ClickException(str(e)) from None
        try:
            resp = func(*args, api=api, **kwargs)
        except ValueError as e:
            resp = ApiResponseType(ok=False, errmsg=str(e))

        human_formatter = getattr(func, "_human_formatter", None)
        as_json = bool(kwargs.get("as_json", False))
        if human_formatter is not None and not as_json and save_name is None:
            if not resp.ok:
                raise click.ClickException(resp.errmsg)
            click.echo(human_formatter(resp.data))
            return None

        # --save 模式下不输出完整响应，仅保存 + 提示位置；失败时附一行错误摘要
        content = format_output(resp, echo=save_name is None)
        if save_name is not None:
            if not resp.ok:
                click.echo(f"Request failed: {resp.errmsg}")
            if not save_output(content, name=save_name):
                # 文件保存失败时保留终端打印
                click.echo(content)
        return content

    return wrapper


def parse_keys(keys: str) -> list[str]:
    """Parse comma-separated keys string into a list, raising click.BadParameter on empty result."""
    key_list = [k.strip() for k in keys.split(",") if k.strip()]
    if not key_list:
        raise click.BadParameter("No valid keys provided. Expected comma-separated keys, e.g. 'loss,acc'.")
    return key_list


def validate_filter_query(query: str) -> List[Dict[str, Any]]:
    """
    Parse filter query from a file path or JSON string.

    If *query* points to an existing file, its contents are read and parsed as JSON.
    Otherwise it is treated as an inline JSON string.

    Returns a list of filter dicts (each must have key/type/op/value).
    """
    raw = query.strip()
    if not raw:
        raise click.BadParameter("filter_query must not be empty.")

    p = Path(raw)
    if p.is_file():
        try:
            data = orjson.loads(p.read_bytes())
        except (orjson.JSONDecodeError, OSError) as exc:
            raise click.BadParameter(f"Failed to read/parse filter file {raw!r}: {exc}")
    else:
        try:
            data = orjson.loads(raw)
        except orjson.JSONDecodeError as exc:
            raise click.BadParameter(f"filter_query is neither a valid file path nor valid JSON: {exc}")

    if not isinstance(data, list):
        raise click.BadParameter(f"filter_query must resolve to a JSON array, got {type(data).__name__}")

    return data
