"""逐题 sample_id 的校验与版本内查重。

约束来自 Server `DatasetVersion` 注释与 House 摄取校验：由打包方生成、≤64 字节、不含控制
字符、**在 DatasetVersion 内唯一**。唯一性 SDK 侧随时可查，所以必须在 `log_sample` 时就报错，
而不是等 Server 登记时才发现——那时整批判分可能已经上传了一半。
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


class SampleRegistry:
    """在一个评测内维护已上报的 sample_id，保证不重复。"""

    def __init__(self) -> None:
        self._seen: set[str] = set()

    def register(self, sample_id: str) -> str:
        """校验并登记；重复则报错。"""
        validate_sample_id(sample_id)
        if sample_id in self._seen:
            raise ValueError(f"duplicate sample_id {sample_id!r} in this evaluation")
        self._seen.add(sample_id)
        return sample_id

    def adopt(self, sample_id: str) -> None:
        """把"已经上报过"的 sample_id 放回集合（续传时从队列回填用，不校验格式）。"""
        self._seen.add(sample_id)

    def __contains__(self, sample_id: object) -> bool:
        return sample_id in self._seen

    def __len__(self) -> int:
        return len(self._seen)


__all__ = ["MAX_SAMPLE_ID_BYTES", "validate_sample_id", "SampleRegistry"]
