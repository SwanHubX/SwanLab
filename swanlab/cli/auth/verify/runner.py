"""
@author: mx
@file: runner.py
@time: 2026/12/7 13:10
@description: swanlab verify 的检查编排：按级别依次执行各项检查并汇总为报告
"""

import time
from typing import Any, Callable

from .checks import (
    check_auth,
    check_csv_export,
    check_histogram,
    check_https_mixed_content,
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
from .types import CheckResult, CheckStatus, VerifyContext, VerifyReport


def _timed(check: Callable[..., CheckResult], *args: Any, **kwargs: Any) -> CheckResult:
    """执行一项检查并记录耗时，单位为毫秒；跳过的检查没有耗时。"""
    start = time.perf_counter()
    result = check(*args, **kwargs)
    if result.status != CheckStatus.SKIP:
        result.latency_ms = int((time.perf_counter() - start) * 1000)
    return result


def run_verify(*, local: bool, full: bool, timeout: float, poll_interval: float = 1.0) -> VerifyReport:
    """执行检查并返回报告：未加 --full 时只做鉴权；timeout 与 poll_interval 是回读时等待数据可读的秒数与轮询间隔。"""
    report = VerifyReport(api_host="", web_host="", mode="full" if full else "auth")
    ctx = VerifyContext()
    report.checks.append(_timed(check_auth, ctx, local))
    report.api_host, report.web_host, report.username = ctx.api_host, ctx.web_host, ctx.username
    if not full or ctx.client is None:
        return report
    for check in (check_metrics_health, check_self_hosted_info, check_run_write):
        report.checks.append(_timed(check, ctx))
    report.experiment_url = ctx.experiment_url
    for check in (
        check_metadata_config,
        check_scalar_summary,
        check_terminal_log,
        check_media_download,
        check_csv_export,
        check_histogram,
    ):
        report.checks.append(_timed(check, ctx, timeout, poll_interval))
    for check in (check_storage_cors, check_https_mixed_content, check_large_post):
        report.checks.append(_timed(check, ctx))
    return report
