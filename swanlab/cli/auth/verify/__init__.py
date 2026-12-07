"""
@author: mx
@file: __init__.py
@time: 2026/12/7 13:10
@description: CLI 验证登录状态与服务读写链路的命令
"""

import io
import sys
from contextlib import ExitStack, redirect_stderr, redirect_stdout

import click

from .render import render
from .runner import run_verify


@click.command()
@click.option("--local", is_flag=True, help="Verify local login status (check .swanlab in current directory)")
@click.option(
    "--full",
    is_flag=True,
    help="Run end-to-end checks: write a probe experiment, read it back, check object storage and the gateway",
)
@click.option(
    "--timeout",
    type=click.IntRange(min=5),
    default=20,
    show_default=True,
    help="Seconds to wait for written data to become readable",
)
@click.option("--json", "as_json", is_flag=True, help="Output the report as JSON")
def verify(local: bool, full: bool, timeout: int, as_json: bool):
    """Verify the current login status, or the whole read/write path of the service with --full."""

    with ExitStack() as stack:
        if as_json:
            # SDK 的全部输出写进内存后丢弃，stdout 只保留 JSON 报告；
            # 探针实验的终端日志由终端代理在 sys.stdout.write 上采集，与输出写到哪里无关
            sink = io.StringIO()
            stack.enter_context(redirect_stdout(sink))
            stack.enter_context(redirect_stderr(sink))
        report = run_verify(local=local, full=full, timeout=timeout)
    render(report, as_json=as_json)
    if not report.ok:
        sys.exit(1)
