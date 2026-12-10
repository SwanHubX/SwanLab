"""
@author: Nexisato
@file: stats.py
@time: 2026/12/9
@description: 权重/梯度张量的直方图分桶计算，供 watch 采集 hook 复用
"""

from __future__ import annotations

import bisect
import math
from numbers import Integral
from typing import Any, List, Optional, Set, Tuple

from swanlab import vendor
from swanlab.sdk.internal.pkg import console
from swanlab.sdk.internal.run.transforms.histogram import Histogram

__all__ = ["tensor_to_histogram", "validate_bins"]

_CONSTANT_MIN_PAD = 0.5
"""常量张量（如全 0 初始化的 bias）构造有效区间时的最小半径，避免零宽桶。"""

_DTYPE_MAX = {
    # IEEE-754 的精确上界；分桶前会把结果统一成 float32 / float64，见 _normalize_dtype
    "torch.float32": float.fromhex("0x1.fffffep+127"),
    "torch.float64": float.fromhex("0x1.fffffffffffffp+1023"),
}
"""各浮点 dtype 的最大有限值，用于判断 histc 的中间计算是否会溢出。"""

_NO_HISTC_DEVICES: Set[str] = set()
"""不支持 ``torch.histc`` 的设备类型；命中过就固定走 CPU 分桶，避免每步重复付出异常开销。"""

_LOGGED_REASONS: Set[str] = set()
"""按原因去重的 debug 日志，保证同一进程内只提示一次。"""


def tensor_to_histogram(tensor: Any, bins: int = Histogram.DEFAULT_BINS) -> Optional[Histogram]:
    """将任意形状的 PyTorch 张量按等宽桶转换为 :class:`Histogram`。

    该函数是 ``watch`` 采集 hook 的分桶入口，设计目标是在 ``backward`` 这类高频路径上尽量
    少做主机-设备同步：极值只同步两次标量，分桶在张量所在设备原地完成（``torch.histc``），
    最终只有 ``bins`` 个计数与 ``bins + 1`` 个边界会拷回主机。

    :param tensor: 待分桶的张量，通常是 ``param.grad`` 或 ``param.data``。
    :param bins: 等宽桶数量，取值 ``1..512``，上限对齐 :class:`Histogram`。
    :return: 可直接交给 ``swanlab.log()`` 的 :class:`Histogram`；当张量没有可统计的数值
        （空张量、全 ``NaN``/``Inf``、复数张量）时返回 ``None``，调用方应跳过该张量。

    边界处理：

    * 稀疏张量（COO）先 ``coalesce``，只对实际存储的 ``values`` 分桶，隐式零回填到包含
      ``0.0`` 的桶；``CSR`` / ``BSR`` 等其余稀疏布局转为稠密后处理。
    * 非 ``float32`` / ``float64`` 的 dtype（``float16``、``bfloat16``、``float8``、整数、
      ``bool``）统一转 ``float32``：``torch.histc`` 不支持半精度，整数与 ``bool`` 也无法
      参与 ``isfinite`` 过滤。
    * ``NaN`` / ``±Inf`` 在分桶前剔除，计数只统计有限值。
    * 区间退化为单点（常量张量）或窄到 ``float64`` 无法再细分时返回单桶直方图，绝不产生
      零宽桶。
    * 设备不支持 ``histc`` 时自动回退 CPU，并记忆该设备类型。

    本函数不做异常兜底：``bins`` 非法等调用方错误会直接抛出，设备算子异常由
    :func:`_bincount` 内部回退消化；其余意外异常交由 hook 层的 ``safe.block`` 隔离，
    保证训练循环不受影响。
    """
    bins = validate_bins(bins)
    _ensure_tensor(tensor)
    torch = vendor.torch

    # 1. 脱离计算图；稀疏张量只保留实际存储的值，并记下隐式零数量
    values, implicit_zeros = _unwrap_sparse(torch, tensor.detach())

    # 2. 复数没有全序关系，无法构造直方图
    if values.is_complex():
        _debug_once("complex", "Complex tensors are not supported by histogram, skipping.")
        return None

    # 3. 空输入：稀疏张量的 values 为空但存在隐式零时，等价于全 0 张量
    if values.numel() == 0:
        return _constant_histogram(implicit_zeros) if implicit_zeros > 0 else None

    # 4. 展平并统一 dtype：histc 只支持单双精度（itemsize 4/8），
    #    半精度、float8、整数与 bool 都无法直接参与 histc / isfinite
    values = values.reshape(-1)
    if not (values.dtype.is_floating_point and values.dtype.itemsize in (4, 8)):
        values = values.float()

    # 5. 剔除 NaN / ±Inf，只对有限值分桶
    finite = values[values.isfinite()]
    if finite.numel() == 0:
        return _constant_histogram(implicit_zeros) if implicit_zeros > 0 else None

    # 6. 极值；存在隐式零时把区间扩展到包含 0.0
    tmin, tmax = float(finite.min().item()), float(finite.max().item())
    if implicit_zeros > 0:
        tmin, tmax = min(tmin, 0.0), max(tmax, 0.0)
    total = int(finite.numel()) + implicit_zeros

    # 7. 常量张量，或窄到 float64 无法再细分的区间 → 单桶
    if tmin == tmax:
        return _degenerate_histogram(tmin, tmin, total)
    edges = _equal_width_edges(torch, tmin, tmax, bins)
    if edges is None:
        return _degenerate_histogram(tmin, tmax, total)

    # 8. 设备原地分桶，隐式零回填到包含 0.0 的桶
    counts = _bincount(torch, finite, bins, tmin, tmax, int(finite.numel()))
    if implicit_zeros > 0:
        counts[_bucket_of(edges, 0.0)] += implicit_zeros
    return Histogram(np_histogram=(counts, edges))


# ----------------------------------
# 输入归一化
# ----------------------------------


def validate_bins(bins: Any) -> int:
    """校验桶数量，取值范围与 :class:`Histogram` 保持一致。"""
    if isinstance(bins, bool) or not isinstance(bins, Integral):
        raise TypeError(f"bins must be an integer bucket count, got {type(bins).__name__}")
    count = int(bins)
    if not (Histogram.MIN_BUCKETS <= count <= Histogram.MAX_BUCKETS):
        raise ValueError(
            f"The number of buckets must be between {Histogram.MIN_BUCKETS} and {Histogram.MAX_BUCKETS}, got {count}"
        )
    return count


def _ensure_tensor(tensor: Any) -> None:
    """校验入参是张量。

    只看类型名不看 ``isinstance``，这样在没装 torch 的环境里，非张量入参也能得到
    语义清晰的 ``TypeError`` 而不是 ``ImportError``。
    """
    typename = type(tensor)
    if typename.__module__.split(".")[0] == "torch" and hasattr(tensor, "numel") and hasattr(tensor, "detach"):
        return
    raise TypeError(f"tensor_to_histogram expects a torch.Tensor, got {typename.__name__}")


def _unwrap_sparse(torch: Any, data: Any) -> Tuple[Any, int]:
    """把稀疏张量拆成 ``(实际存储的值, 隐式零数量)``，其余布局原样返回。"""
    if data.layout == torch.strided:
        return data, 0
    if data.layout == torch.sparse_coo:
        coalesced = data.coalesce()
        stored = int(coalesced.values().numel())
        return coalesced.values(), int(coalesced.numel()) - stored
    # CSR / CSC / BSR 等布局无法原地 reshape，退化为稠密表示
    return data.to_dense(), 0


# ----------------------------------
# 分桶
# ----------------------------------


def _equal_width_edges(torch: Any, tmin: float, tmax: float, bins: int) -> Optional[List[float]]:
    """构造等宽边界，首尾精确锚定到 ``tmin`` / ``tmax``。

    ``linspace`` 内部按 ``tmin + (tmax - tmin) * i / bins`` 计算，区间接近 dtype 上界时
    中间结果会溢出，得到 ``inf`` / ``nan`` 或重复边界（例如 ``[-float64_max, float64_max]``
    直接算出 ``[nan, inf, -inf, inf, nan]``）。此时按与分桶一致的缩放因子把区间映射到
    ``[-1, 1]`` 再生成，最后还原，保证边界与桶号用的是同一套归一化方式。

    返回 ``None`` 表示区间窄到 ``float64`` 拆不出 ``bins`` 个非零宽桶（例如两个相邻浮点数
    之间的区间），调用方应退化为单桶。
    """
    scale = _range_scale(tmin, tmax)
    for factor in (1.0, scale) if scale != 1.0 else (1.0,):
        edges = _edges_with_scale(torch, tmin, tmax, bins, factor)
        if _strictly_increasing(edges):
            return edges
    return None


def _edges_with_scale(torch: Any, tmin: float, tmax: float, bins: int, scale: float) -> List[float]:
    """按给定缩放因子生成等宽边界，还原后把首尾精确锚定到原始极值。"""
    low, high = tmin / scale, tmax / scale
    edges = [value * scale for value in torch.linspace(low, high, bins + 1, dtype=torch.float64, device="cpu").tolist()]
    edges[0], edges[-1] = tmin, tmax
    return edges


def _strictly_increasing(edges: List[float]) -> bool:
    """边界必须是严格递增的有限值，否则 Histogram 会拒绝或产生零宽桶。"""
    return all(math.isfinite(edge) for edge in edges) and all(high > low for low, high in zip(edges, edges[1:]))


def _range_scale(tmin: float, tmax: float) -> float:
    """分桶与边界共用的缩放因子：把区间映射到 ``[-1, 1]``，避免 ``tmax - tmin`` 溢出。"""
    return max(abs(tmin), abs(tmax)) or 1.0


def _constant_edges(value: float) -> Tuple[float, float]:
    """为单点区间构造严格递增的有限边界。

    ``value ± pad`` 在 ``±DBL_MAX`` 附近会溢出为 ``inf`` 或退化成同一个浮点数，
    此时退回 ``nextafter`` 邻域。
    """
    pad = max(_CONSTANT_MIN_PAD, math.ulp(value))
    low, high = value - pad, value + pad
    if math.isfinite(low) and math.isfinite(high) and low < high:
        return low, high
    low = math.nextafter(value, -math.inf)
    if math.isfinite(low) and low < value:
        return low, value
    return value, math.nextafter(value, math.inf)


def _degenerate_histogram(low: float, high: float, total: int) -> Histogram:
    """构造单桶直方图，用于常量张量与无法再细分的极窄区间。"""
    if low == high:
        low, high = _constant_edges(low)
    return Histogram(np_histogram=([total], [low, high]))


def _constant_histogram(count: int) -> Histogram:
    """全 0 张量的直方图（稀疏张量只含隐式零时走这里）。"""
    return _degenerate_histogram(0.0, 0.0, count)


def _bincount(torch: Any, values: Any, bins: int, tmin: float, tmax: float, expected: int) -> List[int]:
    """在张量所在设备原地分桶，并保证每个有限值都被计入。

    ``histc`` 内部按 ``(val - min) * bins / (max - min)`` 定位桶号，量级极端时中间结果会
    溢出：轻则把样本分进错误或不存在的桶（``[0, float32_max]`` 统计成 2 个样本都在首桶），
    重则直接中断进程。因此区间过宽时根本不调用 ``histc``，直接走数值稳定的算法。

    正常区间仍然就地分桶，再用总数校验兜住其它丢样本的情况。
    """
    if _histc_overflows(values.dtype, tmin, tmax, bins):
        _debug_once("histc_overflow", "Histogram range is too wide for float binning, using a scaled fallback.")
        return _bincount_scaled(torch, values, bins, tmin, tmax)
    counts = _histc(torch, values, bins, tmin, tmax)
    if sum(counts) == expected:
        return counts
    _debug_once("histc_precision", "torch.histc dropped samples on an extreme range, rebinning in float64.")
    return _bincount_scaled(torch, values, bins, tmin, tmax)


def _histc_overflows(dtype: Any, tmin: float, tmax: float, bins: int) -> bool:
    """判断 ``histc`` 的中间计算是否会超出该 dtype 的表示范围。

    复刻 ``histc`` 的桶号公式 ``(val - min) * bins / (max - min)``：只要 ``span * bins``
    超过该 dtype 的最大有限值就会被调用。未知浮点类型按「会溢出」处理，宁可慢一点也要
    保证结果正确。
    """
    span = tmax - tmin
    if not math.isfinite(span):
        return True
    limit = _DTYPE_MAX.get(str(dtype))
    return limit is None or span * bins > limit


def _histc(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """设备原地分桶，只把 ``bins`` 个计数拷回主机。

    部分设备（如 MPS、异构 NPU）没有 ``histc`` 实现，首次失败后把设备类型记入
    :data:`_NO_HISTC_DEVICES`，后续步直接走 CPU 回退。
    """
    device_type = values.device.type
    if device_type not in _NO_HISTC_DEVICES:
        try:
            return [int(count) for count in torch.histc(values, bins, tmin, tmax).tolist()]
        except (RuntimeError, NotImplementedError):
            _NO_HISTC_DEVICES.add(device_type)
    return [int(count) for count in torch.histc(values.cpu(), bins, tmin, tmax).tolist()]


def _bincount_scaled(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """数值稳定的分桶回退：把区间缩放到 ``[-1, 1]`` 后再定位桶号。

    缩放后 ``high - low`` 不会溢出，每个元素恰好落进一个桶，总计数必然等于输入元素数；
    代价是要在 CPU 上转一次 ``float64``，只在总量校验失败时才走这条路径。
    """
    scale = _range_scale(tmin, tmax)
    low, high = tmin / scale, tmax / scale
    positions = (values.cpu().double() / scale - low) / (high - low)
    indices = (positions * bins).floor().clamp_(0, bins - 1).to(torch.int64)
    return [int(count) for count in torch.bincount(indices, minlength=bins).tolist()]


def _bucket_of(edges: List[float], value: float) -> int:
    """按已生成的桶边界定位数值所在桶，越界时收敛到首/末桶。

    直接对边界做二分，而不是重算等宽公式：桶号与最终上报的边界严格一致，也不会因为
    ``tmax - tmin`` 在极端量级下溢出，把稀疏张量的隐式零放进错误的桶（那会导致同一个
    张量的稀疏表示与稠密表示得到不同的直方图）。
    """
    index = bisect.bisect_right(edges, value) - 1
    return min(len(edges) - 2, max(0, index))


def _debug_once(reason: str, message: str) -> None:
    """同一原因在同一进程内只提示一次，避免高频 hook 刷屏。"""
    if reason in _LOGGED_REASONS:
        return
    _LOGGED_REASONS.add(reason)
    console.debug(message)
