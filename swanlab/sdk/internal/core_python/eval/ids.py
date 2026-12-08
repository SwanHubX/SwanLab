"""评测 id 的生成与校验。

evalId 由**调用方生成**（见 PRD v3 与 Server `Eval.cuid` 注释），原因是离线时必须在创建请求
之前就有 id 才能排队。格式固定为 32 位小写 hex（uuid4），不依赖任何 cuid 实现。

Server 侧对形状的校验是 `^[0-9a-f]{32}$`，这里的正则与之逐字一致——两边用同一个形状，
避免"各自单测都过、联调才炸"。
"""

from __future__ import annotations

import uuid

EVAL_ID_PATTERN = r"^[0-9a-f]{32}$"
#: manifestDigest 的形状：sha256 小写 hex。Server 侧校验同一条正则。
MANIFEST_DIGEST_PATTERN = r"^[0-9a-f]{64}$"


def new_eval_id() -> str:
    """生成一个新的 evalId：32 位小写 hex。"""
    return uuid.uuid4().hex


def is_valid_eval_id(value: str) -> bool:
    """判断一个字符串是否是合法 evalId。"""
    import re

    return isinstance(value, str) and re.fullmatch(EVAL_ID_PATTERN, value) is not None


def is_valid_manifest_digest(value: str) -> bool:
    """判断一个字符串是否是合法 manifestDigest（sha256 小写 hex）。"""
    import re

    return isinstance(value, str) and re.fullmatch(MANIFEST_DIGEST_PATTERN, value) is not None


__all__ = [
    "EVAL_ID_PATTERN",
    "MANIFEST_DIGEST_PATTERN",
    "new_eval_id",
    "is_valid_eval_id",
    "is_valid_manifest_digest",
]
