"""
@author: mx
@file: render.py
@time: 2026/12/7 13:10
@description: swanlab verify 的终端面板与 JSON 输出
"""

import dataclasses
import json
from typing import Callable, Iterator, Tuple

import click
from rich.console import Console, Group, RenderableType
from rich.panel import Panel
from rich.table import Table
from rich.text import Text

from swanlab.sdk.internal.pkg import console

from .checks import (
    check_auth,
    check_csv_export,
    check_histogram,
    check_https_mixed_content,
    check_id,
    check_large_post,
    check_media_download,
    check_metadata_config,
    check_metrics_health,
    check_run_write,
    check_scalar_summary,
    check_self_hosted_info,
    check_storage_cors,
    check_terminal_log,
)
from .types import CheckResult, CheckStatus, VerifyReport

# 面板中的三个分组：标题 → 组内的检查函数
SECTIONS: Tuple[Tuple[str, Tuple[Callable, ...]], ...] = (
    ("Auth & Platform", (check_auth, check_metrics_health, check_self_hosted_info)),
    (
        "Experiment Write & Readback",
        (
            check_run_write,
            check_metadata_config,
            check_scalar_summary,
            check_terminal_log,
            check_media_download,
            check_csv_export,
            check_histogram,
        ),
    ),
    ("Storage & Gateway", (check_storage_cors, check_https_mixed_content, check_large_post)),
)
MARKS = {
    CheckStatus.PASS: Text("✓", style="green"),
    CheckStatus.WARN: Text("⚠", style="yellow"),
    CheckStatus.FAIL: Text("✗", style="red"),
    CheckStatus.SKIP: Text("-", style="dim"),
}


def render(report: VerifyReport, *, as_json: bool) -> None:
    """输出报告：--json 输出结构化 JSON；只做鉴权或鉴权没有通过时输出单行结果，否则输出终端面板。"""
    if as_json:
        click.echo(json.dumps({"ok": report.ok, **dataclasses.asdict(report)}, indent=2))
        return
    result = report.checks[0]
    # 鉴权失败后其余检查都不会执行，带 --full 时同样只输出鉴权这一项的结果
    if report.mode == "auth" or result.status == CheckStatus.FAIL:
        if result.status == CheckStatus.PASS:
            console.info(
                "You are logged into", Text(report.web_host, style="blue"), "as", Text(report.username, "bold"), sep=" "
            )
        else:
            console.error(result.detail)
            if result.hint:
                console.error(result.hint)
        return
    Console().print(
        Panel(
            Group(*_panel_renderables(report)),
            title="SwanLab Service Verification",
            border_style="green" if report.ok else "red",
        )
    )


def _panel_renderables(report: VerifyReport) -> Iterator[RenderableType]:
    """生成面板正文：说明行、分组标题、每项检查的一行与它下面的提示行。"""
    yield Text(f"Target   {report.api_host} (user: {report.username})")
    if report.experiment_url:
        yield Text(f"Run URL  {report.experiment_url}")
    results = {check.id: check for check in report.checks}
    for index, (title, checks) in enumerate(SECTIONS, 1):
        yield Text()
        yield Text(f"{index}. {title}", style="bold cyan")
        for check in checks:
            result = results[check_id(check)]
            yield _check_row(result)
            if result.hint:
                yield Text(f"    Hint: {result.hint}", style="dim")
    yield Text()
    passed = sum(check.status == CheckStatus.PASS for check in report.checks)
    failed = sum(check.status == CheckStatus.FAIL for check in report.checks)
    warnings = sum(check.status == CheckStatus.WARN for check in report.checks)
    state, style = ("PASSED", "green") if report.ok else ("FAILED", "red")
    yield Text(f"Result: {state} ({passed} passed, {failed} failed, {warnings} warnings)", style=f"bold {style}")


def _check_row(result: CheckResult) -> Table:
    """一项检查占一行：名称固定宽度，说明占满剩余宽度并在需要时换行，耗时靠右对齐。"""
    table = Table(expand=True, show_header=False, show_edge=False, box=None, pad_edge=False, padding=0)
    # 状态标识前面空两格，名称前空一格且名称列宽 27；耗时在 8 格里靠右，后面再空两格，
    # 加上面板自身的内边距，耗时与右边框之间共三格
    table.add_column(width=3, justify="right", no_wrap=True)
    table.add_column(width=27, no_wrap=True)
    table.add_column(ratio=1)
    table.add_column(width=10, no_wrap=True)
    latency = f"{result.latency_ms} ms" if result.latency_ms is not None else ""
    table.add_row(MARKS[result.status], Text(f" {result.name}"), Text(result.detail), Text(f"{latency:>8}  "))
    return table
