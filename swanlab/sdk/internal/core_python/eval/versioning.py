"""数据集版本串的归一化与校验。

`DatasetVersion.version` 是幂等键与内容寻址的一部分，所以**两端都不改写**：调用方必须提交
已经归一化的值，Server 只校验 `version == normalize(version)`，否则 400。SDK 侧因此也不做
静默改写，而是拒绝并告诉调用方该传什么——否则同一个字符串在两次提交之间被某一端改过，
它就不再能当幂等键。
"""

from __future__ import annotations

import re

_WHITESPACE = re.compile(r"\s+")


def normalize_version(value: str) -> str:
    """归一化规则：去首尾空白，并把内部连续空白折叠成单个空格。

    这是唯一被允许的归一化形式；SDK 只把它用于**校验**，不用它改写用户输入。
    """
    if not isinstance(value, str):
        raise TypeError(f"dataset_version must be str, got {type(value).__name__}")
    return _WHITESPACE.sub(" ", value.strip())


def ensure_normalized_version(value: str) -> str:
    """校验版本串已归一化，未归一化则报错并给出可执行的修正值。

    返回原始值（不返回归一化后的值），这是刻意的：调用方传什么，后续就用什么。
    """
    if not isinstance(value, str):
        raise TypeError(f"dataset_version must be str, got {type(value).__name__}")
    if value == "":
        raise ValueError("dataset_version must not be empty")
    normalized = normalize_version(value)
    if value != normalized:
        raise ValueError(
            f"dataset_version {value!r} is not normalized; "
            f"pass the normalized form {normalized!r} instead. "
            "SwanLab treats this string as part of the idempotency key and never rewrites it."
        )
    return value


__all__ = ["normalize_version", "ensure_normalized_version"]
