"""评测写入的业务拒绝码，以及客户端各自该怎么处置。

写路径分成三段：create 走 Server，aggregate/samples 直连 House 公开写路由，``finish(status)``
改走 Server 的 PATCH 路由。错误体通常带 ``code`` / ``error`` 与 ``message``；这里的分类把
“同一条请求原样重放是否可能成功”讲清楚：

- 内容或范围错误（非法参数、未知 Eval、摘要不符、媒体非法等）是确定拒绝；
- 存储暂时不可用、写锁忙或结果未知可以重试，记录保留；
- 2xx 响应也必须是 JSON 对象才算确认，避免代理错误页导致队列误删。
"""

from __future__ import annotations

from enum import Enum


class EvalErrorCode(str, Enum):
    """与 Server / House 约定一致的拒绝码。"""

    DIGEST_MISMATCH = "DIGEST_MISMATCH"
    EVAL_METRICS_IMMUTABLE = "EVAL_METRICS_IMMUTABLE"
    EVAL_ID_TAKEN = "EVAL_ID_TAKEN"
    EVAL_NOT_FOUND = "EVAL_NOT_FOUND"
    DATASET_VERSION_MISMATCH = "DATASET_VERSION_MISMATCH"
    INVALID_PARAMETER = "INVALID_PARAMETER"
    INVALID_AGGREGATE = "INVALID_AGGREGATE"
    INVALID_SAMPLE = "INVALID_SAMPLE"
    OUTPUT_TOO_LONG = "OUTPUT_TOO_LONG"
    INVALID_MEDIA = "INVALID_MEDIA"
    MEDIA_OBJECT_INVALID = "MEDIA_OBJECT_INVALID"
    MEDIA_STORAGE_UNAVAILABLE = "MEDIA_STORAGE_UNAVAILABLE"
    EVAL_SCOPE_UNAVAILABLE = "EVAL_SCOPE_UNAVAILABLE"
    OUTCOME_UNKNOWN = "OUTCOME_UNKNOWN"


_NON_RETRYABLE_CODES = frozenset(
    {
        EvalErrorCode.DIGEST_MISMATCH,
        EvalErrorCode.EVAL_METRICS_IMMUTABLE,
        EvalErrorCode.EVAL_ID_TAKEN,
        EvalErrorCode.EVAL_NOT_FOUND,
        EvalErrorCode.DATASET_VERSION_MISMATCH,
        EvalErrorCode.INVALID_PARAMETER,
        EvalErrorCode.INVALID_AGGREGATE,
        EvalErrorCode.INVALID_SAMPLE,
        EvalErrorCode.OUTPUT_TOO_LONG,
        EvalErrorCode.INVALID_MEDIA,
        EvalErrorCode.MEDIA_OBJECT_INVALID,
    }
)

#: code -> (next_action, recovery hint, cue already present in a server/transport message)
_RECOVERY: dict[EvalErrorCode, tuple[str, str, str]] = {
    EvalErrorCode.DIGEST_MISMATCH: (
        "fix_manifest_digest",
        "resolve the different content for this dataset version; replaying the same record will not succeed",
        "replaying the same record will not succeed",
    ),
    EvalErrorCode.EVAL_METRICS_IMMUTABLE: (
        "fix_declaration",
        "declared metrics are fixed per evalId; align with the stored metrics or use a new evalId",
        "declared metrics are fixed per evalId",
    ),
    EvalErrorCode.EVAL_ID_TAKEN: (
        "new_eval_id",
        "use a new evalId; this one already belongs to a different evaluation",
        "use a new evalId",
    ),
    EvalErrorCode.EVAL_NOT_FOUND: (
        "check_eval",
        "check evalId and projectId (or datasetVersionId when writing data) before retrying",
        "check evalId and projectId",
    ),
    EvalErrorCode.DATASET_VERSION_MISMATCH: (
        "fix_dataset_version",
        "use the manifest_digest that was declared when this evaluation was created",
        "use the manifest_digest",
    ),
    EvalErrorCode.INVALID_PARAMETER: (
        "fix_request",
        "fix the request fields reported by the server before sending them again",
        "fix the request fields",
    ),
    EvalErrorCode.INVALID_AGGREGATE: (
        "fix_aggregate",
        "fix the aggregate metrics/counts reported by the server before sending them again",
        "fix the aggregate",
    ),
    EvalErrorCode.INVALID_SAMPLE: (
        "fix_sample",
        "fix this sample and log_sample() it again",
        "fix this sample",
    ),
    EvalErrorCode.OUTPUT_TOO_LONG: (
        "shorten_output",
        "shorten output/reason and log_sample() again",
        "shorten output/reason",
    ),
    EvalErrorCode.INVALID_MEDIA: (
        "fix_media",
        "fix this media reference and log_sample() again",
        "fix this media reference",
    ),
    EvalErrorCode.MEDIA_OBJECT_INVALID: (
        "fix_media",
        "fix or re-upload the object and log_sample() again",
        "fix or re-upload",
    ),
    EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE: (
        "retry",
        "object storage is temporarily unavailable; the record and uploaded keys are kept — retry flush() later",
        "retry flush() later",
    ),
    EvalErrorCode.EVAL_SCOPE_UNAVAILABLE: (
        "retry",
        "the read-only eval scope check is temporarily unavailable; the record is kept — retry flush() later",
        "retry flush() later",
    ),
    EvalErrorCode.OUTCOME_UNKNOWN: (
        "retry",
        "the record is kept — retry flush() later",
        "retry flush() later",
    ),
}


class EvalServerRejection(Exception):
    """服务端按上述约定拒绝了一次上报。

    ``retryable`` 回答的是"**同一条记录原样重放**是否可能成功"：确定拒绝为 ``False``，记录
    若可丢弃会在 :meth:`EvalRun.flush` 中按类型出队；``MEDIA_STORAGE_UNAVAILABLE`` /
    ``EVAL_SCOPE_UNAVAILABLE`` / ``OUTCOME_UNKNOWN`` 为 ``True``，记录保留，稍后重放同一条即可。``next_action`` 给出
    简短下一步动作。

    :param code: 拒绝码
    :param metrics: 服务端记录在案的声明集合（``EVAL_METRICS_IMMUTABLE`` 时给出）
    :param primary_metric: 服务端记录在案的主指标（同上）
    :param sample_id: 触发媒体拒绝的样本 ID（House 回包带 ``sample`` 或调用点上下文）
    :param message: 服务端原始诊断
    """

    def __init__(
        self,
        code: EvalErrorCode,
        *,
        metrics: list[str] | None = None,
        primary_metric: str | None = None,
        sample_id: str | None = None,
        message: str | None = None,
    ) -> None:
        self.code = code
        self.metrics = metrics
        self.primary_metric = primary_metric
        self.sample_id = sample_id
        self.retryable = code not in _NON_RETRYABLE_CODES
        next_action, hint, existing_cue = _RECOVERY.get(code, ("inspect_error", "", ""))
        self.next_action = next_action
        text = message or f"server rejected the record: {code.value}"
        if code.value not in text:
            text = f"{code.value}: {text}"
        if hint and existing_cue not in text:
            text = f"{text} ({hint})"
        super().__init__(text)


class EvalMediaUploadError(Exception):
    """媒体证据上传失败；区分可重试的存储/网络失败与需要调用方排障的确定失败。"""

    def __init__(self, message: str, *, retryable: bool = True) -> None:
        self.retryable = retryable
        super().__init__(message)


__all__ = ["EvalErrorCode", "EvalServerRejection", "EvalMediaUploadError"]
