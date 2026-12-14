"""
@author: Nexisato
@file: watcher.py
@time: 2026/12/9
@description: watch 模型回调注册、指标命名和待上报数据
"""

from __future__ import annotations

import threading
import weakref
from collections.abc import Mapping as MappingABC
from typing import Any, Callable, Dict, List, Optional, Protocol, Set, Tuple, runtime_checkable

from swanlab import vendor
from swanlab.sdk.internal.pkg import console, safe
from swanlab.sdk.internal.run.fmt import validate_key
from swanlab.sdk.internal.run.transforms.histogram import Histogram

from .stats import DEFAULT_MAX_SAMPLES, tensor_to_histogram
from .utils import (
    WATCH_LOG_TYPES,
    is_model_sequence,
    matches_filter,
    normalize_models,
    normalize_patterns,
    normalize_prefix,
    remove_handles,
    resolve_compat_options,
    select_evenly,
    validate_bins,
    validate_log,
    validate_positive_int,
    validate_unique_key,
)

__all__ = [
    "WatcherProtocol",
    "TorchWatcher",
    "NullWatcher",
    "WATCH_LOG_TYPES",
    "DEFAULT_MAX_SAMPLES",
    "DEFAULT_MAX_CONCURRENCY",
]

DEFAULT_MAX_CONCURRENCY = 2
"""默认同时执行直方图计算的并发上限，避免多线程反向传播时临时显存叠加。"""

HIGH_PARAM_WARNING_THRESHOLD = 1024
"""未指定 ``max_params`` 且单次 ``watch()`` 匹配参数超过该阈值时，提示使用过滤或预算控制。"""

_GRADIENTS = "gradients"
_PARAMETERS = "parameters"


# ==========================================
# 协议与空实现
# ==========================================


@runtime_checkable
class WatcherProtocol(Protocol):
    """watch 组件协议。

    Run 只依赖这层接口：``disabled`` 模式下整体替换为 :class:`NullWatcher`，
    调用方无需区分实现。
    """

    def watch(
        self,
        models: Any,
        log: Optional[str] = ...,
        log_freq: int = ...,
        bins: Optional[int] = ...,
        prefix: Optional[str] = ...,
        *,
        include: Any = ...,
        exclude: Any = ...,
        max_params: Optional[int] = ...,
        max_samples: Optional[int] = ...,
        **kwargs: Any,
    ) -> None:
        """为模型注册权重/梯度直方图采集 hook。"""
        ...

    def unwatch(self, models: Any = None) -> None:
        """卸载模型 hook；``models`` 为 ``None`` 时卸载全部。"""
        ...

    def close(self) -> None:
        """关闭采集并卸载全部 hook；关闭后不再向缓冲写入数据。"""
        ...

    def pop_pending(self) -> Dict[str, Histogram]:
        """取出并清空待上报的直方图。"""
        ...


class NullWatcher:
    """``disabled`` 模式的空实现：校验入参，但不注册回调或生成数据。"""

    def watch(
        self,
        models: Any,
        log: Optional[str] = "gradients",
        log_freq: int = 1000,
        bins: Optional[int] = None,
        prefix: Optional[str] = None,
        *,
        include: Any = None,
        exclude: Any = None,
        max_params: Optional[int] = None,
        max_samples: Optional[int] = DEFAULT_MAX_SAMPLES,
        **kwargs: Any,
    ) -> None:
        validate_log(log)
        validate_positive_int(log_freq, "log_freq", allow_none=False)
        resolved_bins = None if bins is None else validate_bins(bins)
        prefix = normalize_prefix(prefix)
        normalize_patterns(include, "include")
        normalize_patterns(exclude, "exclude")
        validate_positive_int(max_params, "max_params", allow_none=True)
        validate_positive_int(max_samples, "max_samples", allow_none=True)
        resolve_compat_options(resolved_bins, prefix, kwargs)
        normalize_models(models)

    def unwatch(self, models: Any = None) -> None:
        pass

    def close(self) -> None:
        pass

    def pop_pending(self) -> Dict[str, Histogram]:
        return {}


# ==========================================
# 状态与探针
# ==========================================


class ParamBudget:
    """单次 ``watch()`` 调用共享的参数数量剩余预算，由 watcher 锁保护。"""

    __slots__ = ("remaining",)

    def __init__(self, remaining: int) -> None:
        self.remaining = remaining


class WatchedModel:
    """单个模型在本 Run 下的注册信息，只持弱引用以避免延长模型生命周期。"""

    __slots__ = ("ref", "path", "keys", "param_keys", "include", "exclude", "budget", "handles")

    def __init__(
        self,
        model: Any,
        path: str,
        keys: Set[str],
        param_keys: Dict[str, Optional[str]],
        include: Optional[Tuple[str, ...]],
        exclude: Optional[Tuple[str, ...]],
        budget: Optional[ParamBudget],
        on_collected: Callable[[weakref.ref], None],
    ) -> None:
        self.ref: weakref.ref = weakref.ref(model, on_collected)
        self.path = path
        self.keys = keys
        self.param_keys = param_keys
        self.include = include
        self.exclude = exclude
        self.budget = budget
        self.handles: List[Any] = []

    @property
    def model(self) -> Any:
        return self.ref()


class ModelKeyPlan:
    """单个模型在注册前计算好的最终规范指标名。"""

    __slots__ = ("model", "path", "param_keys", "grad_keys", "all_keys", "include", "exclude", "budget")

    def __init__(
        self,
        model: Any,
        path: str,
        param_keys: Dict[str, Optional[str]],
        grad_keys: List[Tuple[Any, str]],
        all_keys: Tuple[str, ...],
        include: Optional[Tuple[str, ...]],
        exclude: Optional[Tuple[str, ...]],
        budget: Optional[ParamBudget],
    ) -> None:
        self.model = model
        self.path = path
        self.param_keys = param_keys
        self.grad_keys = grad_keys
        self.all_keys = all_keys
        self.include = include
        self.exclude = exclude
        self.budget = budget


class GradientProbe:
    """达到 ``log_freq`` 指定的反向传播次数时，采集单个参数的梯度直方图。"""

    __slots__ = ("_key", "_log_freq", "_count", "_lock", "_emit", "_model_ref")

    def __init__(
        self,
        key: str,
        log_freq: int,
        emit: Callable[[str, Any], None],
        model_ref: "weakref.ref",
    ) -> None:
        self._key = key
        self._log_freq = log_freq
        self._count = 0
        self._lock = threading.Lock()
        self._emit = emit
        self._model_ref = model_ref

    def __call__(self, grad: Any) -> None:
        # 必须返回 None：绝不修改梯度张量，也不影响 backward 结果
        model = self._model_ref()
        if model is None or not model.training:
            return None
        with self._lock:
            self._count += 1
            if self._count < self._log_freq:
                return None
            self._count = 0
        self._emit(self._key, grad)
        return None


class ParameterProbe:
    """模型级 forward hook：按训练态 forward 次数计数，采集全部已选参数的直方图。"""

    __slots__ = ("_prefix", "_param_keys", "_log_freq", "_count", "_lock", "_emit", "_is_alive", "_reserve_key")

    def __init__(
        self,
        prefix: str,
        param_keys: Dict[str, Optional[str]],
        log_freq: int,
        emit: Callable[[str, Any], None],
        is_alive: Callable[[], bool],
        reserve_key: Callable[[Any, str, str], Optional[str]],
    ) -> None:
        self._prefix = prefix
        self._param_keys = param_keys
        self._log_freq = log_freq
        self._count = 0
        self._lock = threading.Lock()
        self._emit = emit
        self._is_alive = is_alive
        self._reserve_key = reserve_key

    def __call__(self, module: Any, args: Any, output: Any) -> None:
        # eval / 推理阶段跳过：既不采集未更新的权重，也不消耗 log_freq 计数
        if not module.training or not self._is_alive():
            return None
        with self._lock:
            self._count += 1
            if self._count < self._log_freq:
                return None
            self._count = 0
        for name, param in module.named_parameters():
            if param.numel() == 0:
                continue
            if name in self._param_keys:
                key = self._param_keys[name]
            else:
                # 动态新增参数需在锁内应用过滤/预算并检查全局唯一性，避免覆盖已有指标
                key = self._reserve_key(module, name, f"{self._prefix}{name}")
            if key is None:
                continue
            self._emit(key, param)
        return None


# ==========================================
# TorchWatcher 实现
# ==========================================


class TorchWatcher:
    """PyTorch 模型权重和梯度直方图采集器。

    采集结果先进入线程安全缓冲，再由 ``Run.log()`` 与用户指标合并到同一条日志，
    使用同一个 step，不额外增加全局步数。同一个 key 只保留最新一份直方图。
    """

    def __init__(
        self,
        is_alive: Optional[Callable[[], bool]] = None,
        *,
        max_concurrency: int = DEFAULT_MAX_CONCURRENCY,
    ) -> None:
        """
        :param is_alive: Run 存活判定；返回 ``False`` 时不再采集或分桶。
        :param max_concurrency: 同时执行张量分桶的并发上限，避免多线程反向传播时临时显存叠加。
        """
        concurrency = validate_positive_int(max_concurrency, "max_concurrency", allow_none=False)
        self._is_alive = is_alive or (lambda: True)
        # 弱引用回调可能与持锁代码在同一线程运行，因此使用可重入锁
        self._lock = threading.RLock()
        # 限制并发分桶线程数；获取顺序严格在 self._lock 之外，避免死锁
        self._collect_sem = threading.BoundedSemaphore(concurrency)
        self._closed = False
        self._pending: Dict[str, Histogram] = {}
        self._models: Dict[int, WatchedModel] = {}
        self._model_counter = 0

    def watch(
        self,
        models: Any,
        log: Optional[str] = "gradients",
        log_freq: int = 1000,
        bins: Optional[int] = None,
        prefix: Optional[str] = None,
        *,
        include: Any = None,
        exclude: Any = None,
        max_params: Optional[int] = None,
        max_samples: Optional[int] = DEFAULT_MAX_SAMPLES,
        **kwargs: Any,
    ) -> None:
        """为模型注册权重/梯度直方图采集 hook。"""
        log = validate_log(log)
        log_freq = validate_positive_int(log_freq, "log_freq", allow_none=False)
        resolved_bins = None if bins is None else validate_bins(bins)
        prefix = normalize_prefix(prefix)
        include_patterns = normalize_patterns(include, "include")
        exclude_patterns = normalize_patterns(exclude, "exclude")
        max_params = validate_positive_int(max_params, "max_params", allow_none=True)
        max_samples = validate_positive_int(max_samples, "max_samples", allow_none=True)
        final_bins, idx = resolve_compat_options(resolved_bins, prefix, kwargs)
        named = isinstance(models, MappingABC)
        sequence = is_model_sequence(models)
        pairs = normalize_models(models)
        # 在注册前检查依赖，避免训练过程中才发现缺少 torch 或 numpy
        torch = vendor.torch
        for _, model in pairs:
            if not isinstance(model, torch.nn.Module):
                raise TypeError(f"watch() expects torch.nn.Module instances, got {type(model).__name__}")
        if log is None:
            return
        _ = vendor.np
        emit = self._emit(final_bins, max_samples)

        with self._lock:
            if self._closed:
                raise RuntimeError("Cannot watch models after the watcher has been closed.")
            self._ensure_not_watched(pairs)
            counter = self._model_counter
            registered: List[Tuple[Any, WatchedModel]] = []
            try:
                plans = self._plan(pairs, named=named, sequence=sequence, prefix=prefix, start=idx)
                self._ensure_unique_paths(plans)
                key_plans = self._prepare_key_plans(
                    plans,
                    log,
                    include=include_patterns,
                    exclude=exclude_patterns,
                    max_params=max_params,
                )
                for key_plan in key_plans:
                    registered.append((key_plan.model, self._register(key_plan, log, log_freq, emit)))
            except BaseException:
                for _, entry in registered:
                    remove_handles(entry.handles)
                self._model_counter = counter
                raise
            for model, entry in registered:
                self._models[id(model)] = entry

    def unwatch(self, models: Any = None) -> None:
        """卸载模型 hook；``models`` 为 ``None`` 时卸载全部并归零自动编号。"""
        if models is None:
            with self._lock:
                entries = list(self._models.values())
                self._models.clear()
                self._model_counter = 0
            for entry in entries:
                remove_handles(entry.handles)
            return
        if is_model_sequence(models) and len(models) == 0:
            return
        for model in (model for _, model in normalize_models(models)):
            entry = self._take_model(model)
            if entry is None:
                console.debug(f"SwanLab watch: {type(model).__name__} is not watched, skip unwatch.")
                continue
            remove_handles(entry.handles)

    def close(self) -> None:
        """关闭采集并卸载全部 hook；关闭后在途回调不会再写入缓冲。"""
        with self._lock:
            self._closed = True
            entries = list(self._models.values())
            self._models.clear()
            self._model_counter = 0
        for entry in entries:
            remove_handles(entry.handles)

    def pop_pending(self) -> Dict[str, Histogram]:
        """取出并清空待上报的直方图，由 ``Run.log()`` 在算出 step 之后调用。"""
        with self._lock:
            if not self._pending:
                return {}
            pending, self._pending = self._pending, {}
            return pending

    def _take_model(self, model: Any) -> Optional[WatchedModel]:
        with self._lock:
            entry = self._models.get(id(model))
            if entry is None:
                return None
            if entry.model is not model:
                self._models.pop(id(model), None)
                return None
            self._models.pop(id(model), None)
            if not self._models:
                self._model_counter = 0
            return entry

    def _emit(self, bins: int, max_samples: Optional[int]) -> Callable[[str, Any], None]:
        """生成采集回调：不捕获模型强引用，分桶受 ``_collect_sem`` 并发上限约束。"""

        def emit(key: str, tensor: Any) -> None:
            if self._closed or not self._is_alive():
                return
            with safe.block(level="debug", message="SwanLab failed to collect histogram for watch"):
                with self._collect_sem:
                    if self._closed or not self._is_alive():
                        return
                    histogram = tensor_to_histogram(tensor, bins, max_samples=max_samples)
                if histogram is None:
                    return
                with self._lock:
                    if self._closed or not self._is_alive():
                        return
                    self._pending[key] = histogram

        return emit

    def _ensure_not_watched(self, pairs: List[Tuple[Optional[str], Any]]) -> None:
        seen = set()
        for _, model in pairs:
            identity = id(model)
            if identity in seen or identity in self._models:
                raise ValueError(
                    f"{type(model).__name__} is already watched in this run, "
                    "call `unwatch(model)` before watching it again."
                )
            seen.add(identity)

    def _ensure_unique_paths(self, plans: List[Tuple[Any, str]]) -> None:
        used = {entry.path for entry in self._models.values()}
        for _, path in plans:
            if path in used:
                display_path = path or "<default>"
                raise ValueError(
                    f"watch() model prefix {display_path!r} is already in use; "
                    "choose a different prefix, mapping name, or idx."
                )
            used.add(path)

    def _plan(
        self,
        pairs: List[Tuple[Optional[str], Any]],
        *,
        named: bool,
        sequence: bool,
        prefix: Optional[str],
        start: Optional[int] = None,
    ) -> List[Tuple[Any, str]]:
        plans: List[Tuple[Any, str]] = []
        base = self._model_counter if start is None else start
        for offset, (name, model) in enumerate(pairs):
            segments = [prefix] if prefix else []
            if named and name:
                segments.append(name)
            else:
                index = base + offset
                if (sequence and prefix) or index > 0:
                    segments.append(f"model_{index}")
            plans.append((model, "/".join(seg.strip("/") for seg in segments if seg)))
        if not named:
            self._model_counter = max(self._model_counter, base + len(pairs))
        return plans

    def _prepare_key_plans(
        self,
        plans: List[Tuple[Any, str]],
        log: str,
        *,
        include: Optional[Tuple[str, ...]],
        exclude: Optional[Tuple[str, ...]],
        max_params: Optional[int],
    ) -> List[ModelKeyPlan]:
        """在注册前按过滤条件与参数预算筛选目标参数，再生成并清洗所有最终指标名。"""
        used_keys: Set[str] = {key for entry in self._models.values() if entry.model is not None for key in entry.keys}

        # 1. 按原始参数名执行 include / exclude 过滤（在 key 清洗与 hook 注册前完成）
        unfiltered_count = 0
        matched: List[Tuple[int, str, Any]] = []
        skipped_by_model: List[Set[str]] = [set() for _ in plans]
        for model_index, (model, _) in enumerate(plans):
            for name, param in model.named_parameters():
                if param.numel() == 0:
                    continue
                if log == _GRADIENTS and not param.requires_grad:
                    continue
                unfiltered_count += 1
                if matches_filter(name, include, exclude):
                    matched.append((model_index, name, param))
                else:
                    skipped_by_model[model_index].add(name)

        if (include is not None or exclude is not None) and unfiltered_count > 0 and not matched:
            console.warning("SwanLab watch() matched 0 parameters after include/exclude filtering.")

        # 2. 应用注册期静态参数预算，超出时按层序均匀抽取固定子集，保证跨 step 指标连续
        if max_params is not None and len(matched) > max_params:
            selected = select_evenly(matched, max_params)
            selected_ids = {(model_index, name) for model_index, name, _ in selected}
            for model_index, name, _ in matched:
                if (model_index, name) not in selected_ids:
                    skipped_by_model[model_index].add(name)
            console.warning(
                f"SwanLab watch() matched {len(matched)} parameters, truncated to max_params={max_params} "
                "(evenly sampled across model parameters)."
            )
            budget: Optional[ParamBudget] = ParamBudget(0)
        else:
            selected = matched
            if max_params is None and len(selected) > HIGH_PARAM_WARNING_THRESHOLD:
                console.warning(
                    f"SwanLab watch() is registering {len(selected)} parameters "
                    f"(above {HIGH_PARAM_WARNING_THRESHOLD}); consider passing `include`/`exclude` or "
                    "`max_params` to reduce overhead."
                )
            budget = None if max_params is None else ParamBudget(max_params - len(selected))

        selected_by_model: List[List[Tuple[str, Any]]] = [[] for _ in plans]
        for model_index, name, param in selected:
            selected_by_model[model_index].append((name, param))

        # 3. 仅对已选中的参数生成并校验最终规范指标名
        key_plans: List[ModelKeyPlan] = []
        for model_index, (model, path) in enumerate(plans):
            param_keys: Dict[str, Optional[str]] = {}
            grad_keys: List[Tuple[Any, str]] = []
            model_keys: List[str] = []
            param_prefix = f"{_PARAMETERS}/{path}/" if path else f"{_PARAMETERS}/"
            grad_prefix = f"{_GRADIENTS}/{path}/" if path else f"{_GRADIENTS}/"

            if log in (_PARAMETERS, "all"):
                for skipped_name in skipped_by_model[model_index]:
                    param_keys[skipped_name] = None
                for name, _ in selected_by_model[model_index]:
                    key = validate_unique_key(f"{param_prefix}{name}", used_keys)
                    param_keys[name] = key
                    model_keys.append(key)

            if log in (_GRADIENTS, "all"):
                for name, param in selected_by_model[model_index]:
                    if not param.requires_grad:
                        continue
                    key = validate_unique_key(f"{grad_prefix}{name}", used_keys)
                    grad_keys.append((param, key))
                    model_keys.append(key)

            if not model_keys and path:
                validate_key(f"{param_prefix}param")

            key_plans.append(
                ModelKeyPlan(model, path, param_keys, grad_keys, tuple(model_keys), include, exclude, budget)
            )
        return key_plans

    def _register(
        self, key_plan: ModelKeyPlan, log: str, log_freq: int, emit: Callable[[str, Any], None]
    ) -> WatchedModel:
        model, path = key_plan.model, key_plan.path
        entry = WatchedModel(
            model,
            path,
            set(key_plan.all_keys),
            dict(key_plan.param_keys),
            key_plan.include,
            key_plan.exclude,
            key_plan.budget,
            self._on_collected(id(model)),
        )
        model_ref = weakref.ref(model)
        try:
            if log in (_PARAMETERS, "all"):
                param_prefix = f"{_PARAMETERS}/{path}/" if path else f"{_PARAMETERS}/"
                entry.handles.append(
                    model.register_forward_hook(
                        ParameterProbe(
                            param_prefix,
                            entry.param_keys,
                            log_freq,
                            emit,
                            self._is_alive,
                            self._reserve_dynamic_key,
                        )
                    )
                )
            if log in (_GRADIENTS, "all"):
                for param, key in key_plan.grad_keys:
                    entry.handles.append(param.register_hook(GradientProbe(key, log_freq, emit, model_ref)))
        except BaseException:
            remove_handles(entry.handles)
            raise
        return entry

    def _reserve_dynamic_key(self, model: Any, name: str, raw_key: str) -> Optional[str]:
        """在锁内校验并预留动态新增参数的指标名，同步遵守过滤、预算与全局唯一性。"""
        with self._lock:
            if self._closed:
                return None
            entry = self._models.get(id(model))
            if entry is None or entry.model is not model:
                return None
            if name in entry.param_keys:
                return entry.param_keys[name]
            if not matches_filter(name, entry.include, entry.exclude):
                entry.param_keys[name] = None
                return None
            if entry.budget is not None and entry.budget.remaining <= 0:
                entry.param_keys[name] = None
                return None
            try:
                canonical = validate_key(raw_key)
            except ValueError as exc:
                console.debug(f"SwanLab watch skipped invalid dynamic parameter key {raw_key!r}: {exc}")
                entry.param_keys[name] = None
                return None
            used_keys = {key for item in self._models.values() if item.model is not None for key in item.keys}
            if canonical in used_keys:
                console.warning(
                    f"SwanLab watch skipped dynamic parameter key {raw_key!r}: "
                    f"sanitized key {canonical!r} collides with an existing watched metric."
                )
                entry.param_keys[name] = None
                return None
            if entry.budget is not None:
                entry.budget.remaining -= 1
            entry.keys.add(canonical)
            entry.param_keys[name] = canonical
            return canonical

    def _on_collected(self, identity: int) -> Callable[[weakref.ref], None]:
        models, lock = self._models, self._lock

        def cleanup(ref: weakref.ref) -> None:
            with lock:
                entry = models.get(identity)
                if entry is not None and entry.ref() is None:
                    models.pop(identity, None)

        return cleanup
