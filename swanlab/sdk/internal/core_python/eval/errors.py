"""服务端拒绝的三种情形，以及客户端各自该怎么处置。

三种 409 的处置**完全不同**，所以必须用可区分的错误码，而不是一律"重试"：

===  ===================  ============================================
码   含义                  客户端处置
===  ===================  ============================================
     ``STALE_REVISION``   本地水位落后于服务端：**不能重试同一条**，要先采纳服务端的
                          修订号（:meth:`EvalRun.resync_revision`）再重放
     ``REVISION_CLOSED``  该修订已收尾：开一个更高的修订再来（:meth:`EvalRun.reopen_revision`）
     ``DIGEST_MISMATCH``  同一 ``(datasetId, version)`` 已登记了不同内容：**不是冲突重试**，
                          是内容寻址冲突，重试永远不会成功，直接失败
===  ===================  ============================================

``contentHash`` 不在客户端计算：规范化规则（``-0.0``/``0.0``、NaN payload、``1e3``/``1000``）
必须只有一份实现，放在 House。SDK 只发值。
"""

from __future__ import annotations

from enum import Enum


class EvalErrorCode(str, Enum):
    """与 House/路由约定一致的三种拒绝码。"""

    STALE_REVISION = "STALE_REVISION"
    REVISION_CLOSED = "REVISION_CLOSED"
    DIGEST_MISMATCH = "DIGEST_MISMATCH"


class EvalServerRejection(Exception):
    """服务端按上述约定拒绝了一次上报。

    :param code: 拒绝码
    :param server_revision: 服务端当前的修订号（``STALE_REVISION`` 时用于重同步）
    :param retryable: 客户端是否还有前进的路（``DIGEST_MISMATCH`` 为 False）
    """

    def __init__(
        self,
        code: EvalErrorCode,
        *,
        server_revision: int | None = None,
        message: str | None = None,
    ) -> None:
        self.code = code
        self.server_revision = server_revision
        self.retryable = code is not EvalErrorCode.DIGEST_MISMATCH
        super().__init__(message or f"server rejected the record: {code.value}")


__all__ = ["EvalErrorCode", "EvalServerRejection"]
