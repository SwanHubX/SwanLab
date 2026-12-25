"""
@author: Nexisato
@file: utils.py
@time: 2026/12/14
@description: watch 公共工具函数：参数校验、过滤与抽样、wandb 兼容、张量采样/分块与边界计算
"""

from __future__ import annotations

import bisect
import fnmatch
import math
import threading
from collections.abc import Mapping as MappingABC
from collections.abc import Sequence as SequenceABC
from numbers import Integral
from typing import Any, Dict, Iterator, List, Literal, Optional, Set, Tuple, overload

from swanlab.sdk.internal.pkg import console, safe
from swanlab.sdk.internal.run.fmt import validate_key
from swanlab.sdk.internal.run.transforms.histogram import Histogram

__all__ = [
    "WATCH_LOG_TYPES",
    "ONCE_LOGGED_REASONS",
    "log_once",
    "validate_positive_int",
    "validate_bins",
    "validate_log",
    "normalize_patterns",
    "normalize_prefix",
    "is_model_sequence",
    "normalize_models",
    "matches_filter",
    "select_evenly",
    "resolve_compat_options",
    "validate_unique_key",
    "remove_handles",
    "to_local_tensor",
    "unwrap_sparse",
    "subsample_tensor",
    "scale_implicit_zeros",
    "iter_chunks",
    "equal_width_edges",
    "constant_edges",
    "bucket_of",
]

WATCH_LOG_TYPES = ("gradients", "parameters", "all")
"""``watch(log=...)`` 的合法取值；``None`` 表示不注册采集回调。"""

CONSTANT_MIN_PAD = 0.5
"""常量张量使用的最小区间半径，避免零宽桶。"""

_ONCE_LOCK = threading.Lock()
ONCE_LOGGED_REASONS: Set[Tuple[str, str]] = set()
"""进程级去重日志集合，元素为 ``(level, reason)``。"""

_RNG_LOCAL = threading.local()
"""线程私有的按设备隔离的 PyTorch Generator 缓存，避免污染全局 RNG 或跨线程竞争。"""

_SEED_LOCK = threading.Lock()
_SEED_COUNTER = 0x5EED_5A1B


# ==========================================
# 去重日志
# ==========================================


def log_once(reason: str, message: str, *, level: Literal["debug", "warning"] = "debug") -> None:
    """同一 ``(level, reason)`` 在每个进程中只输出一次日志。"""
    key = (level, reason)
    with _ONCE_LOCK:
        if key in ONCE_LOGGED_REASONS:
            return
        ONCE_LOGGED_REASONS.add(key)
    if level == "warning":
        console.warning(message)
    else:
        console.debug(message)


# ==========================================
# 入参校验与归一化（不导入 torch）
# ==========================================


@overload
def validate_positive_int(value: Any, name: str, *, allow_none: Literal[False] = ...) -> int: ...


@overload
def validate_positive_int(value: Any, name: str, *, allow_none: Literal[True]) -> Optional[int]: ...


def validate_positive_int(value: Any, name: str, *, allow_none: bool = False) -> Optional[int]:
    """校验正整数参数（排除 ``bool``）；``allow_none=True`` 时允许 ``None``。"""
    if value is None and allow_none:
        return None
    suffix = " or None" if allow_none else ""
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be a positive integer{suffix}, got {type(value).__name__}")
    result = int(value)
    if result < 1:
        raise ValueError(f"{name} must be a positive integer{suffix}, got {result}")
    return result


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


def validate_log(log: Any) -> Optional[str]:
    """校验 ``log`` 取值，返回归一化后的结果。"""
    if log is None:
        return None
    if not isinstance(log, str) or log not in WATCH_LOG_TYPES:
        raise ValueError(f"log must be one of {WATCH_LOG_TYPES} or None, got {log!r}")
    return log


def normalize_patterns(patterns: Any, name: str) -> Optional[Tuple[str, ...]]:
    """把 ``include`` / ``exclude`` 归一为 glob 模式元组。"""
    if patterns is None:
        return None
    if isinstance(patterns, str):
        if not patterns.strip():
            raise ValueError(f"{name} patterns must be non-empty strings")
        return (patterns,)
    if isinstance(patterns, SequenceABC) and not isinstance(patterns, (str, bytes, MappingABC)):
        normalized: List[str] = []
        for pattern in patterns:
            if not isinstance(pattern, str):
                raise TypeError(f"{name} patterns must be strings, got {type(pattern).__name__}")
            if not pattern.strip():
                raise ValueError(f"{name} patterns must be non-empty strings")
            normalized.append(pattern)
        return tuple(normalized)
    raise TypeError(f"{name} must be a string, a sequence of strings, or None, got {type(patterns).__name__}")


def normalize_prefix(prefix: Any) -> Optional[str]:
    """清洗自定义前缀：剥离首尾空白与 ``/``，空串视作未指定。"""
    if prefix is None:
        return None
    if not isinstance(prefix, str):
        raise TypeError(f"prefix must be a string or None, got {type(prefix).__name__}")
    return prefix.strip().strip("/").strip() or None


def is_model_sequence(models: Any) -> bool:
    """判断是否为模型序列；字符串、bytes 与映射都不算。"""
    return isinstance(models, SequenceABC) and not isinstance(models, (str, bytes, MappingABC))


def normalize_models(models: Any) -> List[Tuple[Optional[str], Any]]:
    """把 ``models`` 归一为 ``[(映射名或 None, 模型)]``，只做结构校验不导入 torch。"""
    if isinstance(models, MappingABC):
        if not models:
            raise ValueError("models must not be an empty mapping")
        pairs: List[Tuple[Optional[str], Any]] = []
        for name, model in models.items():
            if not isinstance(name, str) or not name.strip():
                raise TypeError(f"models keys must be non-empty strings, got {name!r}")
            pairs.append((name.strip(), model))
    elif is_model_sequence(models):
        if len(models) == 0:
            raise ValueError("models must not be an empty sequence")
        pairs = [(None, model) for model in models]
    else:
        pairs = [(None, models)]

    for _, model in pairs:
        if not hasattr(model, "named_parameters") or not hasattr(model, "register_forward_hook"):
            raise TypeError(f"watch() expects torch.nn.Module instances, got {type(model).__name__}")
    return pairs


# ==========================================
# 参数过滤、预算抽样、wandb 兼容与回调管理
# ==========================================


def matches_filter(
    param_name: str,
    include: Optional[Tuple[str, ...]],
    exclude: Optional[Tuple[str, ...]],
) -> bool:
    """按原始参数名执行 glob 过滤：``include`` 命中且未被 ``exclude`` 排除。"""
    if include is not None and not any(fnmatch.fnmatchcase(param_name, pattern) for pattern in include):
        return False
    if exclude is not None and any(fnmatch.fnmatchcase(param_name, pattern) for pattern in exclude):
        return False
    return True


def select_evenly(items: SequenceABC[Any], limit: int) -> List[Any]:
    """从有序候选中均匀抽取 ``limit`` 项，覆盖首尾且结果完全确定。"""
    total = len(items)
    if total <= limit:
        return list(items)
    if limit == 1:
        return [items[0]]
    return [items[round(index * (total - 1) / (limit - 1))] for index in range(limit)]


def resolve_compat_options(
    bins: Optional[int], prefix: Optional[str], extras: Dict[str, Any]
) -> Tuple[int, Optional[int]]:
    """解析 ``**kwargs`` 里的 wandb 兼容参数，返回 ``(bins, idx)``。"""
    log_graph = extras.pop("log_graph", False)
    num_bins = extras.pop("num_bins", None)
    raw_idx = extras.pop("idx", None)
    # wandb 的遗留参数，自身也不参与计算
    extras.pop("criterion", None)

    if log_graph:
        log_once(
            "log_graph",
            "swanlab.watch() does not support log_graph yet (no model topology protocol), ignoring it.",
            level="warning",
        )

    resolved_bins = Histogram.DEFAULT_BINS if bins is None else bins
    if num_bins is not None:
        if isinstance(num_bins, bool) or not isinstance(num_bins, Integral):
            log_once(
                "num_bins_type",
                f"swanlab.watch() expects an integer num_bins, got {type(num_bins).__name__}, ignoring it.",
                level="warning",
            )
        else:
            alias = validate_bins(int(num_bins))
            if bins is None:
                resolved_bins = alias
            elif alias != bins:
                log_once(
                    "num_bins_conflict",
                    f"Conflicting bins={bins} and num_bins={alias}, using bins={bins}.",
                    level="warning",
                )

    idx: Optional[int] = None
    if raw_idx is not None:
        if prefix:
            log_once("idx_with_prefix", "swanlab.watch() ignores `idx` when `prefix` is given.", level="warning")
        elif isinstance(raw_idx, bool) or not isinstance(raw_idx, Integral):
            log_once(
                "idx_type",
                f"swanlab.watch() only supports a non-negative integer idx, got {type(raw_idx).__name__}, ignoring it.",
                level="warning",
            )
        elif int(raw_idx) < 0:
            log_once(
                "idx_negative",
                f"swanlab.watch() expects a non-negative idx, got {int(raw_idx)}, ignoring it.",
                level="warning",
            )
        else:
            idx = int(raw_idx)

    if extras:
        log_once(
            "unknown_kwargs",
            f"swanlab.watch() does not support the argument(s) {sorted(extras)}, ignoring them.",
            level="warning",
        )
    return resolved_bins, idx


def validate_unique_key(raw_key: str, used_keys: Set[str]) -> str:
    """按 log 规则清洗单个指标名并检查重名，冲突时抛出 ``ValueError``。"""
    canonical = validate_key(raw_key)
    if canonical in used_keys:
        raise ValueError(
            f"watch() metric key {canonical!r} collides after sanitization; "
            "choose a shorter or distinct prefix, mapping name, or idx."
        )
    used_keys.add(canonical)
    return canonical


def remove_handles(handles: List[Any]) -> None:
    """移除已注册的 hook，可重复调用。"""
    for handle in handles:
        with safe.block(level="debug", message="SwanLab failed to remove watch hook"):
            handle.remove()
    handles.clear()


# ==========================================
# 张量预处理、无拷贝采样与视图分块
# ==========================================


def to_local_tensor(data: Any) -> Any:
    """若是 ``DTensor`` 则无通信提取本 rank 本地分片，其余张量原样返回。"""
    if not callable(getattr(data, "to_local", None)) or not any(
        base.__name__ == "DTensor" for base in type(data).__mro__
    ):
        return data
    log_once(
        "dtensor_local",
        "DTensor detected in watch(); collecting rank-local shard via to_local() to avoid collective communication.",
    )
    return data.to_local()


def unwrap_sparse(torch: Any, data: Any) -> Tuple[Optional[Any], int]:
    """把稀疏张量拆成 ``(实际存储的值, 隐式零数量)``；不支持免稠密化读取的布局返回 ``(None, 0)``。"""
    layout = data.layout
    if layout == torch.strided:
        return data, 0
    if layout == torch.sparse_coo:
        coalesced = data.coalesce()
        stored = int(coalesced.values().numel())
        return coalesced.values(), int(coalesced.numel()) - stored
    if layout in (getattr(torch, "sparse_csr", None), getattr(torch, "sparse_csc", None)):
        values = data.values()
        stored = int(values.numel())
        return values, int(data.numel()) - stored
    log_once(
        f"unsupported_layout:{layout}",
        f"Sparse layout {layout} is not supported by watch histogram without densification, skipping.",
    )
    return None, 0


def thread_generator(torch: Any, device: Any) -> Tuple[Any, Any]:
    """获取当前线程与设备绑定的私有 ``torch.Generator``，避免污染全局 RNG。"""
    global _SEED_COUNTER
    cache: Optional[Dict[str, Any]] = getattr(_RNG_LOCAL, "generators", None)
    if cache is None:
        cache = {}
        _RNG_LOCAL.generators = cache

    device_key = str(device)
    if device_key in cache:
        return cache[device_key]

    def next_seed() -> int:
        global _SEED_COUNTER
        with _SEED_LOCK:
            _SEED_COUNTER = (_SEED_COUNTER * 6364136223846793005 + 1442695040888963407) & ((1 << 63) - 1)
            return _SEED_COUNTER

    try:
        gen = torch.Generator(device=device)
        gen.manual_seed(next_seed())
        entry = (gen, device)
    except (RuntimeError, NotImplementedError, TypeError):
        cpu_device = torch.device("cpu")
        if "cpu" not in cache:
            cpu_gen = torch.Generator(device=cpu_device)
            cpu_gen.manual_seed(next_seed())
            cache["cpu"] = (cpu_gen, cpu_device)
        entry = cache["cpu"]
    cache[device_key] = entry
    return entry


def subsample_tensor(torch: Any, values: Any, max_samples: int) -> Any:
    """在原布局与原 dtype 下随机采样 ``max_samples`` 个元素，不产生全量拷贝。"""
    device = values.device
    gen, gen_device = thread_generator(torch, device)

    def draw(high: int) -> Any:
        indices = torch.randint(0, high, (max_samples,), dtype=torch.int64, device=gen_device, generator=gen)
        return indices if gen_device == device else indices.to(device)

    if values.ndim == 1:
        return values[draw(values.shape[0])]
    if values.is_contiguous():
        flat = values.view(-1)
        return flat[draw(flat.shape[0])]
    return values[tuple(draw(dim) for dim in values.shape)]


def scale_implicit_zeros(torch: Any, implicit_zeros: int, sample_size: int, stored_numel: int) -> int:
    """按采样率无偏缩放稀疏隐式零数量（随机舍入，允许缩放到 0，不污染全局 RNG）。"""
    expected = implicit_zeros * (sample_size / stored_numel)
    base = math.floor(expected)
    frac = expected - base
    if frac <= 0.0:
        return base
    gen, _ = thread_generator(torch, torch.device("cpu"))
    draw = float(torch.rand((), dtype=torch.float64, device="cpu", generator=gen).item())
    return base + (1 if draw < frac else 0)


def iter_chunks(values: Any, chunk_size: int) -> Iterator[Any]:
    """在不触发全量拷贝的前提下，将张量切分为元素数不超过 ``chunk_size`` 的视图块。"""
    numel = int(values.numel())
    if numel <= chunk_size:
        yield values
        return
    if values.ndim == 1:
        for start in range(0, numel, chunk_size):
            yield values[start : start + chunk_size]
        return
    if values.is_contiguous():
        flat = values.view(-1)
        for start in range(0, numel, chunk_size):
            yield flat[start : start + chunk_size]
        return
    outer = values.shape[0]
    per_slice = numel // outer
    if per_slice <= chunk_size:
        step = max(1, chunk_size // per_slice)
        for start in range(0, outer, step):
            yield values[start : start + step]
        return
    for index in range(outer):
        yield from iter_chunks(values[index], chunk_size)


# ==========================================
# 直方图边界数学
# ==========================================


def equal_width_edges(torch: Any, tmin: float, tmax: float, bins: int) -> Optional[List[float]]:
    """构造等宽边界，首尾保持为 ``tmin`` / ``tmax``；区间过大时先缩放再还原。"""
    scale = max(abs(tmin), abs(tmax)) or 1.0
    for factor in (1.0, scale) if scale != 1.0 else (1.0,):
        low, high = tmin / factor, tmax / factor
        edges = [
            value * factor for value in torch.linspace(low, high, bins + 1, dtype=torch.float64, device="cpu").tolist()
        ]
        edges[0], edges[-1] = tmin, tmax
        if all(math.isfinite(edge) for edge in edges) and all(b > a for a, b in zip(edges, edges[1:])):
            return edges
    return None


def constant_edges(value: float) -> Tuple[float, float]:
    """为常量构造严格递增的有限边界，溢出时使用相邻浮点数。"""
    pad = max(CONSTANT_MIN_PAD, math.ulp(value))
    low, high = value - pad, value + pad
    if math.isfinite(low) and math.isfinite(high) and low < high:
        return low, high
    low = math.nextafter(value, -math.inf)
    if math.isfinite(low) and low < value:
        return low, value
    return value, math.nextafter(value, math.inf)


def bucket_of(edges: List[float], value: float) -> int:
    """按实际上报的边界二分查找桶号，越界时落入首桶或末桶。"""
    index = bisect.bisect_right(edges, value) - 1
    return min(len(edges) - 2, max(0, index))
