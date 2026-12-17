"""服务端/House 的业务拒绝码，以及客户端各自该怎么处置。

写路径拆成两段：create 走 Server，samples / finish 直连 House 公开写路由。两边的业务码
可能出现在 ``code``、``codes[]`` 或 ``error`` 里（House 同时带 ``code`` 与 ``error``，
批量 samples 的 409 仍用 ``codes[]``）。处置**完全不同**，所以必须可区分：

===  ==============================  =========================================
码   含义                             客户端处置
===  ==============================  =========================================
     ``STALE_REVISION``              本地修订落后于服务端写水位：先采纳服务端
                                     ``currentRevision``（:meth:`EvalRun.resync_revision`），
                                     再重放；原样重试同一条只会再被拒
     ``REVISION_CLOSED``             该修订已收尾：旧修订的待发记录（``create``
                                     除外）移出队列并计入 ``closed_dropped``；开更高
                                     修订（:meth:`EvalRun.reopen_revision`）
     ``DIGEST_MISMATCH``             create 时同一版本已登记了不同内容：内容寻址冲突，
                                     重试永远不会成功
     ``EVAL_METRICS_IMMUTABLE``      create 时同一 ``evalId`` 已用另一组指标声明过：
                                     声明集合写一次，只有调用方改声明才有出路
     ``TERMINAL_STATE_CONFLICT``     finish 时同一修订已是另一个终态：本地采纳服务端
                                     ``currentStatus``，或用更高修订重新封口
     ``METRIC_NOT_REPORTED``         finish 时还有已声明的指标没有样本：原样重放无效，
                                     补齐数据再封（``missing_metrics`` 给出缺项）
     ``METRIC_NOT_DECLARED``         样本带了创建时未声明的 metric：该样本记录永远
                                     不会成功，调用方需要修正 metric
     ``REVISION_HAS_NO_SAMPLES``     finish(FINISHED) 封了一个没有样本的修订：补样本
                                     后重封（``FAILED`` 可以无样本）
     ``EVAL_NOT_DECLARED``           House 还没有这条评估的声明（create 未成功登记）
     ``DECLARATION_MISMATCH``        请求里的 project/datasetVersion 与 House 已登记的
                                     声明不一致（权威值在回包里）
     ``INVALID_SAMPLE`` /            样本内容被 House 拒绝（形状错误 / 超长文本）：
     ``OUTPUT_TOO_LONG``             调用方需修正该样本
     ``INVALID_MEDIA``               媒体引用/元数据被 House 拒绝：该样本记录永远
                                     不会成功，调用方需修正媒体后重提
     ``MEDIA_OBJECT_INVALID``        引用的对象缺失、超限或类型不符：该样本记录
                                     永远失败，可修正后重提；SDK 不自动重传对象
     ``MEDIA_STORAGE_UNAVAILABLE``   House 暂时无法访问对象存储：可重试，记录与
                                     已上传 key 保留
     ``EVAL_BUSY``                   House 没能取得该 eval 的写锁：可重试，记录保留，
                                     稍后重放
     ``OUTCOME_UNKNOWN``             服务端回了 5xx 而正文里带着某个业务码：它没能确认
                                     这次操作的结果（可能已经生效），可重试、记录保留、
                                     本地状态不动
===  ==============================  =========================================

``contentHash`` 不在客户端计算：规范化规则（``-0.0``/``0.0``、NaN payload、``1e3``/``1000``）
必须只有一份实现，放在 House。SDK 只发值。
"""

from __future__ import annotations

from enum import Enum


class EvalErrorCode(str, Enum):
    """与 Server / House 约定一致的拒绝码。"""

    STALE_REVISION = "STALE_REVISION"
    REVISION_CLOSED = "REVISION_CLOSED"
    DIGEST_MISMATCH = "DIGEST_MISMATCH"
    EVAL_METRICS_IMMUTABLE = "EVAL_METRICS_IMMUTABLE"
    TERMINAL_STATE_CONFLICT = "TERMINAL_STATE_CONFLICT"
    METRIC_NOT_REPORTED = "METRIC_NOT_REPORTED"
    METRIC_NOT_DECLARED = "METRIC_NOT_DECLARED"
    REVISION_HAS_NO_SAMPLES = "REVISION_HAS_NO_SAMPLES"
    EVAL_NOT_DECLARED = "EVAL_NOT_DECLARED"
    DECLARATION_MISMATCH = "DECLARATION_MISMATCH"
    INVALID_SAMPLE = "INVALID_SAMPLE"
    OUTPUT_TOO_LONG = "OUTPUT_TOO_LONG"
    INVALID_MEDIA = "INVALID_MEDIA"
    MEDIA_OBJECT_INVALID = "MEDIA_OBJECT_INVALID"
    MEDIA_STORAGE_UNAVAILABLE = "MEDIA_STORAGE_UNAVAILABLE"
    EVAL_BUSY = "EVAL_BUSY"
    OUTCOME_UNKNOWN = "OUTCOME_UNKNOWN"


class EvalServerRejection(Exception):
    """服务端按上述约定拒绝了一次上报。

    :param code: 拒绝码
    :param server_revision: 服务端当前的修订号（``STALE_REVISION`` 时用于重同步）
    :param metrics: 服务端记录在案的声明集合（``EVAL_METRICS_IMMUTABLE`` 时给出，调用方照它改）
    :param primary_metric: 服务端记录在案的主指标（同上）
    :param missing_metrics: 本修订里已声明但还没有样本的指标（``METRIC_NOT_REPORTED`` 时给出）
    :param undeclared_metrics: 样本里出现、但创建时未声明的指标（``METRIC_NOT_DECLARED`` 时给出）
    :param latest_sample_revision: House 已收到样本的最新修订（``REVISION_HAS_NO_SAMPLES`` 时给出）
    :param declared_project_id: House 已登记声明里的项目 ID（``DECLARATION_MISMATCH`` 时给出）
    :param declared_dataset_version_id: 同上，数据集版本身份
    :param current_status: 服务端该修订**实际**的终态（``TERMINAL_STATE_CONFLICT`` 时给出）：
        调用方要照着它校正本地状态，而不是继续认为自己那个终态生效
    :param requested_status: 本次请求想落成的终态（同上）
    :param sample_id: 触发媒体拒绝的样本 ID（House 回包带 ``sample`` 或调用点上下文）
    :param retryable: 重放**同一条记录**是否还有出路：``DIGEST_MISMATCH``（内容冲突）、
        ``EVAL_METRICS_IMMUTABLE``（声明写死）、``TERMINAL_STATE_CONFLICT``（终态已落定）、
        ``METRIC_NOT_REPORTED`` / ``REVISION_HAS_NO_SAMPLES``（缺数据，补报后是**新记录**
        而不是重放）、``METRIC_NOT_DECLARED`` / ``INVALID_SAMPLE`` / ``OUTPUT_TOO_LONG``
        / ``INVALID_MEDIA`` / ``MEDIA_OBJECT_INVALID``（样本/媒体不合法）、
        ``EVAL_NOT_DECLARED`` / ``DECLARATION_MISMATCH``（声明缺失/不一致）都为 False；
        ``OUTCOME_UNKNOWN`` 与 ``MEDIA_STORAGE_UNAVAILABLE`` 为 True
    """

    def __init__(
        self,
        code: EvalErrorCode,
        *,
        server_revision: int | None = None,
        metrics: list[str] | None = None,
        primary_metric: str | None = None,
        missing_metrics: list[str] | None = None,
        undeclared_metrics: list[str] | None = None,
        latest_sample_revision: int | None = None,
        declared_project_id: str | None = None,
        declared_dataset_version_id: str | None = None,
        current_status: str | None = None,
        requested_status: str | None = None,
        sample_id: str | None = None,
        message: str | None = None,
    ) -> None:
        self.code = code
        self.server_revision = server_revision
        self.metrics = metrics
        self.primary_metric = primary_metric
        self.missing_metrics = missing_metrics
        self.undeclared_metrics = undeclared_metrics
        self.latest_sample_revision = latest_sample_revision
        self.declared_project_id = declared_project_id
        self.declared_dataset_version_id = declared_dataset_version_id
        self.current_status = current_status
        self.requested_status = requested_status
        self.sample_id = sample_id
        self.retryable = code not in (
            EvalErrorCode.DIGEST_MISMATCH,
            EvalErrorCode.EVAL_METRICS_IMMUTABLE,
            EvalErrorCode.TERMINAL_STATE_CONFLICT,
            EvalErrorCode.METRIC_NOT_REPORTED,
            EvalErrorCode.METRIC_NOT_DECLARED,
            EvalErrorCode.REVISION_HAS_NO_SAMPLES,
            EvalErrorCode.EVAL_NOT_DECLARED,
            EvalErrorCode.DECLARATION_MISMATCH,
            EvalErrorCode.INVALID_SAMPLE,
            EvalErrorCode.OUTPUT_TOO_LONG,
            EvalErrorCode.INVALID_MEDIA,
            EvalErrorCode.MEDIA_OBJECT_INVALID,
        )
        text = message or f"server rejected the record: {code.value}"
        if code.value not in text:
            text = f"{code.value}: {text}"
        super().__init__(text)


class EvalMediaUploadError(Exception):
    """图片证据上传失败；区分可重试的存储/网络失败与需要调用方排障的确定失败。"""

    def __init__(self, message: str, *, retryable: bool = True) -> None:
        self.retryable = retryable
        super().__init__(message)


__all__ = ["EvalErrorCode", "EvalServerRejection", "EvalMediaUploadError"]
