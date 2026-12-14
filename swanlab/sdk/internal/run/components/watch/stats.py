"""
@author: Nexisato
@file: stats.py
@time: 2026/12/9
@description: watch 权重和梯度张量的直方图计算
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
"""常量张量使用的最小区间半径，避免零宽桶。"""

_DTYPE_MAX = {
    # 分桶前统一转为 float32 或 float64
    "torch.float32": float.fromhex("0x1.fffffep+127"),
    "torch.float64": float.fromhex("0x1.fffffffffffffp+1023"),
}
"""各浮点类型的最大有限值，用于检查 histc 是否会溢出。"""

_NO_HISTC_DEVICES: Set[str] = set()
"""不支持 ``torch.histc`` 的设备类型；后续直接使用 CPU，避免重复抛出相同异常。"""

_LOGGED_REASONS: Set[str] = set()
"""按原因去重的 debug 日志，保证同一进程内只提示一次。"""


def tensor_to_histogram(tensor: Any, bins: int = Histogram.DEFAULT_BINS) -> Optional[Histogram]:
    """将任意形状的 PyTorch 张量按等宽桶转换为 :class:`Histogram`。

    为减少主机与设备间的数据传输，极值只读取两次标量，分桶在张量所在设备完成，
    最终只将 ``counts`` 和 ``edges`` 拷回主机。

    :param tensor: 待分桶的张量，通常是 ``param.grad`` 或 ``param.data``。
    :param bins: 等宽桶数量，取值 ``1..512``，上限与 :class:`Histogram` 一致。
    :return: 可交给 ``swanlab.log()`` 的 :class:`Histogram`；空张量、全非有限值张量
        和复数张量返回 ``None``。

    边界处理：

    * 稀疏 COO 先 ``coalesce``，只统计实际存储的值，隐式零计入包含 ``0.0`` 的桶；
      其它稀疏布局先转为稠密张量。
    * 非 ``float32`` / ``float64`` 类型先转为 ``float32``，以支持 ``histc`` 和 ``isfinite``；
      大整数（超过 ``float32`` 精确表示范围 ``2**24``）可能出现精度损失或合并进同一桶，
      且 ``Histogram`` 边界本身以 ``float64`` 存储（上限精度 ``2**53``）。
    * ``NaN`` 和 ``±Inf`` 不参与计数。
    * 常量或过窄区间返回单桶，避免零宽桶。
    * 设备不支持 ``histc`` 时改用 CPU，并记录设备类型。

    参数错误会直接抛出；设备算子异常由 :func:`_bincount` 处理，其它异常由调用方处理。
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
    #    半精度、float8、整数与 bool 都无法直接参与 histc / isfinite；
    #    整数按 float32 近似分桶，超出 float32 精度（2**24）的大整数会存在精度损失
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

    # 8. 在张量所在设备分桶，并把隐式零计入对应的桶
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
    # CSR / CSC / BSR 等布局先转为稠密张量
    return data.to_dense(), 0


# ----------------------------------
# 分桶
# ----------------------------------


def _equal_width_edges(torch: Any, tmin: float, tmax: float, bins: int) -> Optional[List[float]]:
    """构造等宽边界，首尾保持为 ``tmin`` / ``tmax``。

    区间过大时，直接调用 ``linspace`` 可能产生 ``inf``、``nan`` 或重复边界，
    因此先把区间缩放到 ``[-1, 1]``，生成边界后再还原。

    如果缩放后仍无法生成严格递增的有限边界，则返回 ``None``。
    """
    scale = _range_scale(tmin, tmax)
    for factor in (1.0, scale) if scale != 1.0 else (1.0,):
        edges = _edges_with_scale(torch, tmin, tmax, bins, factor)
        if _strictly_increasing(edges):
            return edges
    return None


def _edges_with_scale(torch: Any, tmin: float, tmax: float, bins: int, scale: float) -> List[float]:
    """按缩放因子生成边界，并恢复首尾原始值。"""
    low, high = tmin / scale, tmax / scale
    edges = [value * scale for value in torch.linspace(low, high, bins + 1, dtype=torch.float64, device="cpu").tolist()]
    edges[0], edges[-1] = tmin, tmax
    return edges


def _strictly_increasing(edges: List[float]) -> bool:
    """边界必须是严格递增的有限值，否则 Histogram 会拒绝或产生零宽桶。"""
    return all(math.isfinite(edge) for edge in edges) and all(high > low for low, high in zip(edges, edges[1:]))


def _range_scale(tmin: float, tmax: float) -> float:
    """边界和分桶共用的缩放因子，避免区间差溢出。"""
    return max(abs(tmin), abs(tmax)) or 1.0


def _constant_edges(value: float) -> Tuple[float, float]:
    """为常量构造严格递增的有限边界，溢出时使用相邻浮点数。"""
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
    """为全 0 稀疏张量构造直方图。"""
    return _degenerate_histogram(0.0, 0.0, count)


def _bincount(torch: Any, values: Any, bins: int, tmin: float, tmax: float, expected: int) -> List[int]:
    """在张量所在设备分桶，并检查所有有限值是否都已计数。

    区间过大时，``histc`` 可能分错桶或中止进程，因此先检查溢出风险；
    有风险时直接使用缩放算法。正常区间仍使用 ``histc``，计数不足时也改用缩放算法。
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
    """检查 ``histc`` 的区间计算是否可能超出 dtype 范围。

    未知浮点类型按有溢出风险处理。
    """
    span = tmax - tmin
    if not math.isfinite(span):
        return True
    limit = _DTYPE_MAX.get(str(dtype))
    return limit is None or span * bins > limit


_UNSUPPORTED_HISTC_MARKERS = (
    "not implemented",
    "not supported",
    "unsupported",
    "could not run",
    "no kernel",
)


def _is_unsupported_histc_error(error: BaseException) -> bool:
    """判断异常是否明确表示当前设备不支持 ``torch.histc``。"""
    if isinstance(error, NotImplementedError):
        return True
    if not isinstance(error, RuntimeError):
        return False
    # torch.OutOfMemoryError / torch.cuda.OutOfMemoryError 继承自 RuntimeError，属于瞬时错误
    if type(error).__name__ == "OutOfMemoryError":
        return False
    message = str(error).lower()
    if "out of memory" in message:
        return False
    return any(marker in message for marker in _UNSUPPORTED_HISTC_MARKERS)


def _histc(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """在张量所在设备执行 ``histc``，只返回桶计数。

    仅在设备明确不支持该算子时记录设备类型并改用 CPU；瞬时错误（如显存不足）
    不写入缓存，直接向上抛出。
    """
    device_type = values.device.type
    if device_type not in _NO_HISTC_DEVICES:
        try:
            return [int(count) for count in torch.histc(values, bins, tmin, tmax).tolist()]
        except (RuntimeError, NotImplementedError) as exc:
            if not _is_unsupported_histc_error(exc):
                raise
            _NO_HISTC_DEVICES.add(device_type)
    return [int(count) for count in torch.histc(values.cpu(), bins, tmin, tmax).tolist()]


def _bincount_scaled(torch: Any, values: Any, bins: int, tmin: float, tmax: float) -> List[int]:
    """先缩放到 ``[-1, 1]`` 再计算桶号，避免区间差溢出。

    仅在 ``histc`` 有溢出风险或计数不足时使用，计算在 CPU 上以 ``float64`` 完成。
    """
    scale = _range_scale(tmin, tmax)
    low, high = tmin / scale, tmax / scale
    positions = (values.cpu().double() / scale - low) / (high - low)
    indices = (positions * bins).floor().clamp_(0, bins - 1).to(torch.int64)
    return [int(count) for count in torch.bincount(indices, minlength=bins).tolist()]


def _bucket_of(edges: List[float], value: float) -> int:
    """按实际上报的边界查找桶号，越界时使用第一个或最后一个桶。

    使用二分查找，避免重新计算区间公式导致稀疏和稠密结果不一致。
    """
    index = bisect.bisect_right(edges, value) - 1
    return min(len(edges) - 2, max(0, index))


def _debug_once(reason: str, message: str) -> None:
    """同一原因在每个进程中只提示一次。"""
    if reason in _LOGGED_REASONS:
        return
    _LOGGED_REASONS.add(reason)
    console.debug(message)
