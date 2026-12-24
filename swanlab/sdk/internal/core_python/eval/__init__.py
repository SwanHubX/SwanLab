"""评测（Eval v1.2）SDK 侧：客户端接口、离线队列、校验与直写 House 的传输层。

写路径：create / status 走 Server；aggregate / samples 直连 House 公开写路由。House 不做任何
从样本到 summary 的聚合，summary 只来自用户调用 :meth:`EvalRun.report` 上报的最终值；样本与
aggregate 完全解耦，不保存历史快照或陈旧状态。
"""

from __future__ import annotations

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .ids import EVAL_ID_PATTERN, is_valid_eval_id, new_eval_id
from .media import MAX_MEDIA_BYTES, MAX_MEDIA_PER_FIELD, MEDIA_ROLES
from .queue import EvalQueue, QueueRecord
from .run import EvalRun
from .run_status import FAILED, FINISHED, RUNNING
from .samples import MAX_SAMPLE_ID_BYTES, validate_sample_id
from .state import EvalStateError, EvalStateStore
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
    "EvalStateError",
    "EvalStateStore",
    "EvalRun",
    "RUNNING",
    "FINISHED",
    "FAILED",
    "MAX_SAMPLE_ID_BYTES",
    "validate_sample_id",
    "EvalTransport",
    "RecordingTransport",
    "ensure_normalized_version",
    "normalize_version",
]
