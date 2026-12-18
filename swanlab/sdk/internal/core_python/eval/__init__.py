"""评测（Eval）v1.1 SDK 侧：客户端接口、离线队列、修订号持久化、校验与直写 House 的传输层。

写路径：create 走 Server；samples / finish 直连 House 公开写路由。摘要由 House 从样本聚合，
因此不再有 summary 调用、队列项或 ``EvalRun.log()``。
"""

from __future__ import annotations

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .ids import EVAL_ID_PATTERN, is_valid_eval_id, new_eval_id
from .media import MAX_MEDIA_BYTES, MAX_MEDIA_PER_FIELD, MEDIA_ROLES
from .queue import EvalQueue, QueueRecord
from .revisions import RevisionCounter, RevisionStateError
from .run import FAILED, FINISHED, RUNNING, EvalRun
from .samples import MAX_SAMPLE_ID_BYTES, SampleRegistry, validate_sample_id
from .transport import EvalTransport, RecordingTransport
from .versioning import ensure_normalized_version, normalize_version

__all__ = [
    "EvalErrorCode",
    "EvalServerRejection",
    "EvalMediaUploadError",
    "MAX_MEDIA_BYTES",
    "MAX_MEDIA_PER_FIELD",
    "MEDIA_ROLES",
    "EVAL_ID_PATTERN",
    "new_eval_id",
    "is_valid_eval_id",
    "EvalQueue",
    "QueueRecord",
    "RevisionCounter",
    "RevisionStateError",
    "EvalRun",
    "RUNNING",
    "FINISHED",
    "FAILED",
    "MAX_SAMPLE_ID_BYTES",
    "SampleRegistry",
    "validate_sample_id",
    "EvalTransport",
    "RecordingTransport",
    "ensure_normalized_version",
    "normalize_version",
]
