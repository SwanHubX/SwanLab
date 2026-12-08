"""评测（Eval）首版的 SDK 侧骨架。

范围严格限定在**不依赖路由形状**的部分：客户端接口、离线队列、修订号持久化、客户端校验。
真正发 HTTP 的一层等 Server 路由定稿后填（见 :mod:`transport`）。
"""

from __future__ import annotations

from .errors import EvalErrorCode, EvalServerRejection
from .ids import EVAL_ID_PATTERN, is_valid_eval_id, new_eval_id
from .queue import EvalQueue, QueueRecord
from .revisions import RevisionCounter, RevisionStateError
from .run import FAILED, FINISHED, RUNNING, EvalRun
from .samples import MAX_SAMPLE_ID_BYTES, SampleRegistry, validate_sample_id
from .transport import EvalTransport, RecordingTransport
from .versioning import ensure_normalized_version, normalize_version

__all__ = [
    "EvalErrorCode",
    "EvalServerRejection",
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
