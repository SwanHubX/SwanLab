"""逐题 sample_id 的校验。

约束来自 Server `DatasetVersion` 注释与 House 摄取校验：由打包方生成、≤64 字节、不含控制
字符、**在 DatasetVersion 内唯一**。同一格（``evalId + metric + sampleId``）现在允许后写覆盖，
所以 SDK 不再维护“已上报样本集合”，只保留格式校验；重报同一格由队列按顺序发送，服务端取
最后一次写入。
"""

from __future__ import annotations

MAX_SAMPLE_ID_BYTES = 64


def validate_sample_id(sample_id: str) -> str:
    """校验单个 sample_id。返回原值。"""
    if not isinstance(sample_id, str):
        raise TypeError(f"sample_id must be str, got {type(sample_id).__name__}")
    if sample_id == "":
        raise ValueError("sample_id must not be empty")
    size = len(sample_id.encode("utf-8"))
    if size > MAX_SAMPLE_ID_BYTES:
        raise ValueError(f"sample_id is {size} bytes when utf-8 encoded; the limit is {MAX_SAMPLE_ID_BYTES}")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in sample_id):
        raise ValueError("sample_id must not contain control characters")
    return sample_id


__all__ = ["MAX_SAMPLE_ID_BYTES", "validate_sample_id"]
