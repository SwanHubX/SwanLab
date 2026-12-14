"""
@author: Nexisato
@file: stats.py
@time: 2026/12/9
@description: watch 权重和梯度张量的直方图分桶计算
"""

from __future__ import annotations

import math
import threading
from typing import Any, List, Optional, Set

from swanlab import vendor
from swanlab.sdk.internal.run.transforms.histogram import Histogram

from .utils import (
    bucket_of,
    constant_edges,
    equal_width_edges,
    iter_chunks,
    log_once,
    scale_implicit_zeros,
    subsample_tensor,
    to_local_tensor,
    unwrap_sparse,
    validate_bins,
    validate_positive_int,
)

__all__ = ["DEFAULT_MAX_SAMPLES", "tensor_to_histogram", "validate_bins"]

DEFAULT_MAX_SAMPLES = 262_144
"""默认单张量最大采样点数（256K，远小于 float32 精确整数计数上限 2**24）。"""

HISTC_FLOAT32_EXACT_LIMIT = 1 << 24
"""``torch.histc`` 在 ``float32`` 下的精确整数计数上限。"""

HISTC_FLOAT32_CHUNK_SIZE = 1 << 23
"""显式关闭采样且 ``float32`` 元素数超过 ``2**24`` 时，单次 ``histc`` 的安全分块大小。"""

DTYPE_MAX = {
    # 分桶前统一转为 float32 或 float64
    "torch.float32": float.fromhex("0x1.fffffep+127"),
    "torch.float64": float.fromhex("0x1.fffffffffffffp+1023"),
}
"""各浮点类型的最大有限值，用于检查 histc 是否会溢出。"""

UNSUPPORTED_HISTC_MARKERS = (
    "not implemented",
    "not supported",
    "unsupported",
    "could not run",
    "no kernel",
)

_DEVICE_LOCK = threading.Lock()
NO_HISTC_DEVICES: Set[str] = set()
"""不支持 ``torch.histc`` 的设备类型；后续直接使用 CPU，避免重复抛出相同异常。"""


def tensor_to_histogram(
    tensor: Any,
    bins: int = Histogram.DEFAULT_BINS,
    *,
    max_samples: Optional[int] = DEFAULT_MAX_SAMPLES,
) -> Optional[Histogram]:
    """将任意形状的 PyTorch 张量按等宽桶转换为 :class:`Histogram`。

    为减少主机与设备间的数据传输并控制超大张量显存开销：

    * 识别 ``DTensor`` 并提取当前 rank 的本地分片（``to_local()``），不在 hook 内发起跨卡通信；
    * 超过 ``max_samples`` 时在原布局与原 dtype 上直接无全量拷贝随机采样；
    * 正常路径使用 ``aminmax`` 合并一次极值回读，极值均有限时跳过 ``isfinite`` 掩码与全量副本；
    * 分桶在张量所在设备完成，最终只将 ``counts`` 和 ``edges`` 拷回主机。

    :param tensor: 待分桶的张量，通常是 ``param.grad`` 或 ``param.data``。
    :param bins: 等宽桶数量，取值 ``1..512``，上限与 :class:`Histogram` 一致。
    :param max_samples: 单张量最大采样元素数，默认 ``262_144``；传 ``None`` 表示不采样，做全量精确统计。
    :return: 可交给 ``swanlab.log()`` 的 :class:`Histogram`；空张量、全非有限值张量、
        复数张量和不支持免稠密化读取的稀疏布局返回 ``None``。
    """
    bins = validate_bins(bins)
    max_samples = validate_positive_int(max_samples, "max_samples", allow_none=True)
    # 只看类型名不强依赖 torch，保证没装 torch 时非张量入参仍抛语义清晰的 TypeError
    typename = type(tensor)
    if not (typename.__module__.split(".")[0] == "torch" and hasattr(tensor, "numel") and hasattr(tensor, "detach")):
        raise TypeError(f"tensor_to_histogram expects a torch.Tensor, got {typename.__name__}")
    torch = vendor.torch

    # 1. 脱离计算图并剥离 DTensor，避免后续算子隐式触发跨卡集合通信
    data = to_local_tensor(tensor.detach())

    # 2. 稀疏张量只读取实际存储的值并记录隐式零，绝不调用 to_dense()
    values, implicit_zeros = unwrap_sparse(torch, data)
    if values is None:
        return None

    # 3. 复数没有全序关系，无法构造直方图
    if values.is_complex():
        log_once("complex", "Complex tensors are not supported by histogram, skipping.")
        return None

    # 4. 空输入：稀疏张量的 values 为空但存在隐式零时，等价于全 0 张量
    stored_numel = int(values.numel())
    if stored_numel == 0:
        return degenerate_histogram(0.0, 0.0, implicit_zeros) if implicit_zeros > 0 else None

    # 5. 超大张量在原布局、原 dtype 下直接采样，避免非连续 reshape(-1) 或 .float() 触发全量拷贝
    if max_samples is not None and stored_numel > max_samples:
        values = subsample_tensor(torch, values, max_samples)
        if implicit_zeros > 0:
            # 按相同采样率无偏随机舍入缩放隐式零（允许缩放到 0），保持零桶与非零桶密度比例无偏
            implicit_zeros = scale_implicit_zeros(torch, implicit_zeros, max_samples, stored_numel)
        log_once(
            "subsampled",
            f"SwanLab watch subsampled large tensor(s) to {max_samples} elements for histogram calculation.",
        )

    # 6. 统一 dtype：histc / aminmax 统一使用 float32 或 float64
    if not (values.dtype.is_floating_point and values.dtype.itemsize in (4, 8)):
        values = values.float()

    # 7. 快速路径：一次 aminmax + stack().tolist() 合并单次主机同步，极值均有限时跳过 isfinite 副本
    tmin, tmax = (float(v) for v in torch.stack(values.aminmax()).tolist())
    if math.isfinite(tmin) and math.isfinite(tmax):
        finite = values
        finite_count = int(values.numel())
    else:
        finite = values[values.isfinite()]
        finite_count = int(finite.numel())
        if finite_count == 0:
            return degenerate_histogram(0.0, 0.0, implicit_zeros) if implicit_zeros > 0 else None
        tmin, tmax = (float(v) for v in torch.stack(finite.aminmax()).tolist())

    if implicit_zeros > 0:
        tmin, tmax = min(tmin, 0.0), max(tmax, 0.0)
    total = finite_count + implicit_zeros

    # 8. 常量张量，或窄到 float64 无法再细分的区间 → 单桶
    if tmin == tmax:
        return degenerate_histogram(tmin, tmin, total)
    edges = equal_width_edges(torch, tmin, tmax, bins)
    if edges is None:
        return degenerate_histogram(tmin, tmax, total)

    # 9. 在张量所在设备分桶，并把隐式零计入对应的桶
    counts = bincount(torch, finite, bins, tmin, tmax, finite_count)
    if implicit_zeros > 0:
        counts[bucket_of(edges, 0.0)] += implicit_zeros
    return Histogram(np_histogram=(counts, edges))


def degenerate_histogram(low: float, high: float, total: int) -> Histogram:
    """构造单桶直方图，用于常量张量与无法再细分的极窄区间。"""
    if low == high:
        low, high = constant_edges(low)
    return Histogram(np_histogram=([total], [low, high]))


def bincount(torch: Any, values: Any, bins: int, tmin: float, tmax: float, expected: int) -> List[int]:
    """在张量所在设备分桶，并检查所有有限值是否都已计数。"""
    if histc_overflows(values.dtype, tmin, tmax, bins):
        log_once("histc_overflow", "Histogram range is too wide for float binning, using a scaled fallback.")
        return bincount_scaled(torch, values, bins, tmin, tmax)
    if values.dtype.itemsize == 4 and expected > HISTC_FLOAT32_EXACT_LIMIT:
        # 分块调用 histc 并用 Python 精确整数累加，规避 float32 单桶 2**24 计数上限
        counts = [0] * bins
        for chunk in iter_chunks(values, HISTC_FLOAT32_CHUNK_SIZE):
            for idx, count in enumerate(histc(torch, chunk, bins, tmin, tmax)):
                counts[idx] += count
    else:
        counts = histc(torch, values, bins, tmin, tmax)
    if sum(counts) == expected:
        return counts
    log_once("histc_precision", "torch.histc dropped samples on an extreme range, rebinning in float64.")
    return bincount_scaled(torch, values, bins, tmin, tmax)


def histc_overflows(dtype: Any, tmin: float, tmax: float, bins: int) -> bool:
    """检查 ``histc`` 的区间计算是否可能超出 dtype 范围。"""
    span = tmax - tmin
    if not math.isfinite(span):
        return True
    limit = DTYPE_MAX.get(str(dtype))
    return limit is None or span * bins > limit


def histc(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """在张量所在设备执行 ``histc``，仅在设备明确不支持该算子时缓存并回退 CPU。"""
    device_type = values.device.type
    with _DEVICE_LOCK:
        unsupported = device_type in NO_HISTC_DEVICES
    if not unsupported:
        try:
            return [int(count) for count in torch.histc(values, bins, tmin, tmax).tolist()]
        except (RuntimeError, NotImplementedError) as exc:
            # 显存不足等瞬时 RuntimeError 不写入不支持缓存，直接向上抛出
            msg = str(exc).lower()
            is_unsupported = isinstance(exc, NotImplementedError) or (
                isinstance(exc, RuntimeError)
                and type(exc).__name__ != "OutOfMemoryError"
                and "out of memory" not in msg
                and any(marker in msg for marker in UNSUPPORTED_HISTC_MARKERS)
            )
            if not is_unsupported:
                raise
            with _DEVICE_LOCK:
                NO_HISTC_DEVICES.add(device_type)
    return [int(count) for count in torch.histc(values.cpu(), bins, tmin, tmax).tolist()]


def bincount_scaled(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """先缩放到 ``[-1, 1]`` 再按块计算桶号，避免极端区间溢出与单次巨额内存占用。"""
    scale = max(abs(tmin), abs(tmax)) or 1.0
    low, high = tmin / scale, tmax / scale
    span = high - low
    totals = [0] * bins
    for chunk in iter_chunks(values, HISTC_FLOAT32_CHUNK_SIZE):
        positions = (chunk.cpu().double() / scale - low) / span
        indices = (positions * bins).floor().clamp_(0, bins - 1).to(torch.int64).reshape(-1)
        for idx, count in enumerate(torch.bincount(indices, minlength=bins).tolist()):
            totals[idx] += int(count)
    return totals
