"""逐题 sample_id 的校验与**同一修订内**查重。

约束来自 Server `DatasetVersion` 注释与 House 摄取校验：由打包方生成、≤64 字节、不含控制
字符、**在 DatasetVersion 内唯一**。同一修订内同一个 ``(metric, sample_id)`` 只报一次；
更高修订可以重写同一格（House 的修订/继承按整格语义），所以查重必须带上修订号。
唯一性 SDK 侧随时可查，所以必须在 `log_sample` 时就报错，而不是等 House 登记时才发现——
那时整批判分可能已经上传了一半。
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
    """在一个修订内维护"已上报过的 (metric, sample_id)"，保证同修订内不重复。

    键是**三元组**而不是 `sample_id` 本身：同一道题可以对多个指标各上报一次
    （accuracy 一次、f1 一次），那是两次独立的判分；把键写成 `sample_id` 会把这种
    合法上报误判成重复。再加一层修订号：同一道题在更高修订里重评是合法的新记录。
    """

    def __init__(self) -> None:
        self._seen: set[tuple[int, str, str]] = set()

    def check(self, metric: str, sample_id: str, revision: int) -> None:
        """只校验、不登记：给"先落盘再提交本地状态"的调用方用。

        分成两步是因为**入队可能失败**：先登记再落盘的话，写入失败会让这个样本被记成"已上报"，
        调用方重试时反而被报成重复——一个失败的写入变成了一次假冲突。
        """
        validate_sample_id(sample_id)
        key = (revision, metric, sample_id)
        if key in self._seen:
            raise ValueError(
                f"duplicate sample_id {sample_id!r} for metric {metric!r} in revision {revision} of this evaluation"
            )

    def register(self, metric: str, sample_id: str, revision: int) -> str:
        """校验并登记；同一指标下重复则报错。"""
        self.check(metric, sample_id, revision)
        self._seen.add((revision, metric, sample_id))
        return sample_id

    def adopt(self, metric: str, sample_id: str, revision: int) -> None:
        """把"已经上报过"的三元组放回集合（续传时从队列回填用，不校验格式）。"""
        self._seen.add((revision, metric, sample_id))

    def discard(self, metric: str, sample_id: str, revision: int) -> None:
        """撤销一个已登记但被服务端确定拒绝的样本，允许调用方修正后复用同一标识。"""
        self._seen.discard((revision, metric, sample_id))

    def __contains__(self, key: object) -> bool:
        return key in self._seen

    def __len__(self) -> int:
        return len(self._seen)


__all__ = ["MAX_SAMPLE_ID_BYTES", "validate_sample_id", "SampleRegistry"]
