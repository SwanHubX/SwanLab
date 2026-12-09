"""服务端拒绝的三种情形，以及客户端各自该怎么处置。

三种 409 的处置**完全不同**，所以必须用可区分的错误码，而不是一律"重试"：

===  =========================  ============================================
码   含义                        客户端处置
===  =========================  ============================================
     ``STALE_REVISION``         本地水位落后于服务端：**不能重试同一条**，要先采纳服务端的
                                修订号（:meth:`EvalRun.resync_revision`）再重放
     ``REVISION_CLOSED``        该修订已收尾：开一个更高的修订再来（:meth:`EvalRun.reopen_revision`）
     ``DIGEST_MISMATCH``        同一 ``(datasetId, version)`` 已登记了不同内容：**不是冲突重试**，
                                是内容寻址冲突，重试永远不会成功，直接失败
     ``EVAL_METRICS_IMMUTABLE`` 同一 ``evalId`` 已用另一组指标声明创建过：声明集合是写一次的，
                                重试同样永远不会成功，只有调用方改声明才有出路
===  =========================  ============================================

``contentHash`` 不在客户端计算：规范化规则（``-0.0``/``0.0``、NaN payload、``1e3``/``1000``）
必须只有一份实现，放在 House。SDK 只发值。
"""

from __future__ import annotations

from enum import Enum


class EvalErrorCode(str, Enum):
    """与 House/路由约定一致的拒绝码。"""

    STALE_REVISION = "STALE_REVISION"
    REVISION_CLOSED = "REVISION_CLOSED"
    DIGEST_MISMATCH = "DIGEST_MISMATCH"
    EVAL_METRICS_IMMUTABLE = "EVAL_METRICS_IMMUTABLE"


class EvalServerRejection(Exception):
    """服务端按上述约定拒绝了一次上报。

    :param code: 拒绝码
    :param server_revision: 服务端当前的修订号（``STALE_REVISION`` 时用于重同步）
    :param metrics: 服务端记录在案的声明集合（``EVAL_METRICS_IMMUTABLE`` 时给出，调用方照它改）
    :param primary_metric: 服务端记录在案的主指标（同上）
    :param retryable: 重放同一条记录是否还有出路（``DIGEST_MISMATCH`` 与
        ``EVAL_METRICS_IMMUTABLE`` 为 False：前者是内容冲突，后者是声明写死）
    """

    def __init__(
        self,
        code: EvalErrorCode,
        *,
        server_revision: int | None = None,
        metrics: list[str] | None = None,
        primary_metric: str | None = None,
        message: str | None = None,
    ) -> None:
        self.code = code
        self.server_revision = server_revision
        self.metrics = metrics
        self.primary_metric = primary_metric
        self.retryable = code not in (
            EvalErrorCode.DIGEST_MISMATCH,
            EvalErrorCode.EVAL_METRICS_IMMUTABLE,
        )
        super().__init__(message or f"server rejected the record: {code.value}")


__all__ = ["EvalErrorCode", "EvalServerRejection"]
