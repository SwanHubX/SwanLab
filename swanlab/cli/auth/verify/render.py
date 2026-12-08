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
from rich.console import Console
from rich.markup import escape
from rich.panel import Panel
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
from .types import CheckStatus, VerifyReport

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
    CheckStatus.PASS: "[green]✓[/green]",
    CheckStatus.WARN: "[yellow]⚠[/yellow]",
    CheckStatus.FAIL: "[red]✗[/red]",
    CheckStatus.SKIP: "[dim]-[/dim]",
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
            "\n".join(_panel_lines(report)),
            title="SwanLab Service Verification",
            border_style="green" if report.ok else "red",
        )
    )


def _panel_lines(report: VerifyReport) -> Iterator[str]:
    """生成面板正文的 rich 标记行。"""
    yield f"Target   {escape(report.api_host)} (user: {escape(report.username)})"
    if report.experiment_url:
        yield f"Run URL  {escape(report.experiment_url)}"
    results = {check.id: check for check in report.checks}
    for index, (title, checks) in enumerate(SECTIONS, 1):
        yield ""
        yield f"[bold cyan]{index}. {title}[/bold cyan]"
        for check in checks:
            result = results[check_id(check)]
            latency = f"{result.latency_ms:>12} ms" if result.latency_ms is not None else ""
            yield f"  {MARKS[result.status]} {escape(result.name):<26} {escape(result.detail)}{escape(latency)}"
            if result.hint:
                yield f"    [dim]Hint: {escape(result.hint)}[/dim]"
    passed = sum(check.status == CheckStatus.PASS for check in report.checks)
    failed = sum(check.status == CheckStatus.FAIL for check in report.checks)
    warnings = sum(check.status == CheckStatus.WARN for check in report.checks)
    yield ""
    state, style = ("PASSED", "green") if report.ok else ("FAILED", "red")
    yield f"[bold {style}]Result: {state} ({passed} passed, {failed} failed, {warnings} warnings)[/bold {style}]"
