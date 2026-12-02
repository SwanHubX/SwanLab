"""
@author: cunyue
@file: source.py
@time: 2026/12/2
@description: Source 顶层命令：log_source 产出、use_source 输入

四个入口（模块级与 Run 方法）走同一套实现：
- ``swanlab.log_source`` == ``run.log_source``
- ``swanlab.use_source`` == ``run.use_source``
"""

from typing import List, Optional, Union

from swanlab.sdk.cmd.guard import with_cmd_lock
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.run import get_run, has_run
from swanlab.sdk.source import Source, SourceVersion

__all__ = ["log_source", "use_source"]


@with_cmd_lock
def log_source(source: Source, aliases: Optional[List[str]] = None) -> Optional[SourceVersion]:
    """Register a source as an output of the current run.

    Requires ``swanlab.init()`` and online mode. The request is skipped with a
    warning otherwise.

    :param source: Source created with ``swanlab.Source``.
    :param aliases: Aliases that should point at the returned version.
    :return: The source version, or None when no online run is active.
    """
    if not has_run():
        console.warning("`swanlab.log_source` requires an active Run, call `swanlab.init()` first.")
        return None
    return get_run().log_source(source, aliases=aliases)


@with_cmd_lock
def use_source(
    source: Union[Source, str],
    aliases: Optional[List[str]] = None,
    type: Optional[str] = None,
) -> Optional[SourceVersion]:
    """Use a source as an input of the current run.

    Requires ``swanlab.init()`` and online mode. A ``Source`` object is upserted by
    the server before writing INPUT lineage; a ``"name:alias"`` / ``"name:vN"``
    string only references an existing version and returns None when missing.

    :param source: Source object or ``"name:alias"`` / ``"name:vN"`` string.
    :param aliases: Aliases for a ``Source`` object; not allowed for string refs.
    :param type: Optional source type for a string ref.
    :return: The source version, or None when no online run is active / not found.
    """
    if not has_run():
        console.warning("`swanlab.use_source` requires an active Run, call `swanlab.init()` first.")
        return None
    return get_run().use_source(source, aliases=aliases, type=type)
