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
     ``TERMINAL_STATE_CONFLICT`` 同一修订已经落定为**另一个**终态：重放只会得到同一个 409，
                                要么接受服务端的那个终态，要么用更高的修订重新封口
     ``SEAL_IN_PROGRESS``       另一个请求正持着这个修订的**相反**终态的封口：**可重试**，
                                等那次有了确定回答再重放（不是终态，也不是"现在该换修订"）
     ``METRIC_NOT_REPORTED``    finish 时还有已声明的指标没有样本：**原样重放无效**，补齐数据
                                再封（``missing_metrics`` 给出缺项）
     ``OUTCOME_UNKNOWN``        服务端回了 5xx 而正文里带着某个业务码：**它没能确认这次操作的结果**
                                （可能已经生效），不是拒绝。可重试、记录必须保留，本地状态不动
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
    TERMINAL_STATE_CONFLICT = "TERMINAL_STATE_CONFLICT"
    SEAL_IN_PROGRESS = "SEAL_IN_PROGRESS"
    METRIC_NOT_REPORTED = "METRIC_NOT_REPORTED"
    OUTCOME_UNKNOWN = "OUTCOME_UNKNOWN"


class EvalServerRejection(Exception):
    """服务端按上述约定拒绝了一次上报。

    :param code: 拒绝码
    :param server_revision: 服务端当前的修订号（``STALE_REVISION`` 时用于重同步）
    :param metrics: 服务端记录在案的声明集合（``EVAL_METRICS_IMMUTABLE`` 时给出，调用方照它改）
    :param primary_metric: 服务端记录在案的主指标（同上）
    :param missing_metrics: 本修订里已声明但还没有样本的指标（``METRIC_NOT_REPORTED`` 时给出）
    :param current_status: 服务端该修订**实际**的终态（``TERMINAL_STATE_CONFLICT`` 时给出）：
        调用方要照着它校正本地状态，而不是继续认为自己那个终态生效
    :param requested_status: 本次请求想落成的终态（同上）
    :param retryable: 重放**同一条记录**是否还有出路：``DIGEST_MISMATCH``（内容冲突）、
        ``EVAL_METRICS_IMMUTABLE``（声明写死）、``TERMINAL_STATE_CONFLICT``（终态已落定）、
        ``METRIC_NOT_REPORTED``（缺数据，补报后是**新记录**而不是重放）都为 False；
        ``SEAL_IN_PROGRESS``（等别人先封完）与 ``OUTCOME_UNKNOWN``（服务端没确认结果）为 True
    """

    def __init__(
        self,
        code: EvalErrorCode,
        *,
        server_revision: int | None = None,
        metrics: list[str] | None = None,
        primary_metric: str | None = None,
        missing_metrics: list[str] | None = None,
        current_status: str | None = None,
        requested_status: str | None = None,
        message: str | None = None,
    ) -> None:
        self.code = code
        self.server_revision = server_revision
        self.metrics = metrics
        self.primary_metric = primary_metric
        self.missing_metrics = missing_metrics
        self.current_status = current_status
        self.requested_status = requested_status
        self.retryable = code not in (
            EvalErrorCode.DIGEST_MISMATCH,
            EvalErrorCode.EVAL_METRICS_IMMUTABLE,
            EvalErrorCode.TERMINAL_STATE_CONFLICT,
            EvalErrorCode.METRIC_NOT_REPORTED,
        )
        super().__init__(message or f"server rejected the record: {code.value}")


__all__ = ["EvalErrorCode", "EvalServerRejection"]
