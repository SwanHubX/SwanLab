"""`metric` 与 `scoring_rule_ref` 两个引用字段的客户端校验。

SwanArchitect 2026-12-08 定：两者首版「非空 + ≤128 字节」，`metric` 语义对应 `Series.key`
（规则与之一致），`scoring_rule_ref` 形如 `名字@版本`。这里刻意**只校验不改写**：

- `metric` 必须已经等于 SDK 清洗后的 Key。若不等就报错并给出规范形式，因为 eval 上的 metric
  与 `Series.key` 必须是同一个字符串——一边静默改写会让两者指向不同序列，而这种错配在界面上
  看起来完全正常。
- `scoring_rule_ref` 只检查形状，不做语义解析（版本含义由服务端/评测侧定义）。
"""

from __future__ import annotations

MAX_REF_BYTES = 128


def _byte_len(value: str) -> int:
    return len(value.encode("utf-8"))


def ensure_metric_id(value: str) -> str:
    """校验 metric 名，返回原值。"""
    if not isinstance(value, str):
        raise TypeError(f"metric must be str, got {type(value).__name__}")
    if value == "":
        raise ValueError("metric must not be empty")
    if _byte_len(value) > MAX_REF_BYTES:
        raise ValueError(f"metric is {_byte_len(value)} bytes; the limit is {MAX_REF_BYTES}")

    from swanlab.sdk.internal.run.fmt import validate_key

    canonical = validate_key(value)
    if canonical != value:
        raise ValueError(
            f"metric {value!r} is not a canonical Series key; pass {canonical!r} instead. "
            "An evaluation metric must match its Series key exactly, and SwanLab never rewrites "
            "an identity string server-side."
        )
    return value


def ensure_scoring_rule_ref(value: str) -> str:
    """校验 `名字@版本` 形状的计分规则引用，返回原值。"""
    if not isinstance(value, str):
        raise TypeError(f"scoring_rule_ref must be str, got {type(value).__name__}")
    if value == "":
        raise ValueError("scoring_rule_ref must not be empty")
    if _byte_len(value) > MAX_REF_BYTES:
        raise ValueError(f"scoring_rule_ref is {_byte_len(value)} bytes; the limit is {MAX_REF_BYTES}")
    if any(ch.isspace() for ch in value):
        raise ValueError(f"scoring_rule_ref {value!r} must not contain whitespace")
    name, sep, version = value.rpartition("@")
    if not sep or not name or not version:
        raise ValueError(f"scoring_rule_ref {value!r} must look like 'name@version', for example 'exact_match@v1'")
    return value


__all__ = ["MAX_REF_BYTES", "ensure_metric_id", "ensure_scoring_rule_ref"]
