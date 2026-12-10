"""
@author: Nexisato
@file: watcher.py
@time: 2026/12/9
@description: watch 组件主体：模型 hook 注册、key 命名与待上报缓冲
"""

from __future__ import annotations

import threading
import weakref
from collections.abc import Mapping as MappingABC
from collections.abc import Sequence as SequenceABC
from numbers import Integral
from typing import Any, Callable, Dict, List, Optional, Protocol, Tuple, runtime_checkable

from swanlab import vendor
from swanlab.sdk.internal.pkg import console, safe
from swanlab.sdk.internal.run.transforms.histogram import Histogram

from .stats import tensor_to_histogram, validate_bins

__all__ = ["WatcherProtocol", "TorchWatcher", "NullWatcher", "WATCH_LOG_TYPES"]

WATCH_LOG_TYPES = ("gradients", "parameters", "all")
"""``watch(log=...)`` 的合法取值；``None`` 表示不挂直方图 hook。"""

_GRADIENTS = "gradients"
_PARAMETERS = "parameters"

_WARNED_COMPAT: set = set()
"""wandb 兼容参数的告警去重：同一提示在进程内只出现一次。"""


# ==========================================
# 入参归一化与校验（不导入 torch）
# ==========================================


def validate_log(log: Any) -> Optional[str]:
    """校验 ``log`` 取值，返回归一化后的结果。"""
    if log is None:
        return None
    if not isinstance(log, str) or log not in WATCH_LOG_TYPES:
        raise ValueError(f"log must be one of {WATCH_LOG_TYPES} or None, got {log!r}")
    return log


def validate_log_freq(log_freq: Any) -> int:
    """校验采集频率，必须是正整数。"""
    if isinstance(log_freq, bool) or not isinstance(log_freq, Integral):
        raise TypeError(f"log_freq must be a positive integer, got {type(log_freq).__name__}")
    value = int(log_freq)
    if value < 1:
        raise ValueError(f"log_freq must be a positive integer, got {value}")
    return value


def normalize_prefix(prefix: Any) -> Optional[str]:
    """清洗自定义前缀：剥离首尾空白与 ``/``，空串视作未指定。"""
    if prefix is None:
        return None
    if not isinstance(prefix, str):
        raise TypeError(f"prefix must be a string or None, got {type(prefix).__name__}")
    cleaned = prefix.strip().strip("/").strip()
    return cleaned or None


def normalize_models(models: Any) -> List[Tuple[Optional[str], Any]]:
    """把 ``models`` 归一为 ``[(映射名或 None, 模型)]``。

    这里只做结构校验：判断 ``torch.nn.Module`` 需要导入 torch，权威校验留在
    :class:`TorchWatcher` 内完成，这样 ``disabled`` 模式的空实现也能零依赖地校验入参。
    """
    if isinstance(models, MappingABC):
        if not models:
            raise ValueError("models must not be an empty mapping")
        pairs: List[Tuple[Optional[str], Any]] = []
        for name, model in models.items():
            if not isinstance(name, str) or not name.strip():
                raise TypeError(f"models keys must be non-empty strings, got {name!r}")
            _ensure_module(model)
            pairs.append((name.strip(), model))
        return pairs
    if _is_model_sequence(models):
        if len(models) == 0:
            raise ValueError("models must not be an empty sequence")
        for model in models:
            _ensure_module(model)
        return [(None, model) for model in models]
    _ensure_module(models)
    return [(None, models)]


def _is_model_sequence(models: Any) -> bool:
    """判断是否为模型序列；字符串、bytes 与映射都不算。"""
    return isinstance(models, SequenceABC) and not isinstance(models, (str, bytes, MappingABC))


def _ensure_module(model: Any) -> None:
    """结构校验：模型必须具备参数枚举与 forward hook 注册能力。"""
    if not hasattr(model, "named_parameters") or not hasattr(model, "register_forward_hook"):
        raise TypeError(f"watch() expects torch.nn.Module instances, got {type(model).__name__}")


# ==========================================
# wandb 兼容参数
# ==========================================


def resolve_compat_options(bins: int, prefix: Optional[str], extras: Dict[str, Any]) -> Tuple[int, Optional[int]]:
    """解析 ``**kwargs`` 里的 wandb 兼容参数，返回 ``(bins, idx)``。

    * ``log_graph``：暂不支持，打印一次 warning 后忽略；
    * ``num_bins``：``bins`` 保持默认值时作为别名生效；两者都自定义且冲突时以 ``bins``
      为准并 warning（与 :class:`~swanlab.sdk.internal.run.transforms.histogram.Histogram`
      的别名规则一致）；
    * ``idx``：作用同起始模型编号，仅在未传 ``prefix`` 时生效；
    * ``criterion``：wandb 自身也不使用它，静默忽略；
    * 其余未知参数：视为当前无法支持的采集能力，打印一次 warning 后忽略。

    无法支持的能力一律降级为“提示 + 忽略”，不让调用方因为多传一个 wandb 参数而崩掉。
    """
    log_graph = extras.pop("log_graph", False)
    num_bins = extras.pop("num_bins", None)
    idx = extras.pop("idx", None)
    # wandb 的遗留参数，自身也不参与计算
    extras.pop("criterion", None)

    if log_graph:
        _warn_once(
            "log_graph",
            "swanlab.watch() does not support log_graph yet (no model topology protocol), ignoring it.",
        )

    if num_bins is not None:
        bins = _resolve_num_bins(bins, num_bins)

    if idx is not None:
        if prefix:
            _warn_once("idx_with_prefix", "swanlab.watch() ignores `idx` when `prefix` is given.")
            idx = None
        else:
            idx = _resolve_idx(idx)

    if extras:
        _warn_once(
            "unknown_kwargs",
            f"swanlab.watch() does not support the argument(s) {sorted(extras)}, ignoring them.",
        )
    return bins, idx


def _resolve_num_bins(bins: int, num_bins: Any) -> int:
    """``num_bins`` 别名解析：默认值可被覆盖，显式 ``bins`` 优先。"""
    if isinstance(num_bins, bool) or not isinstance(num_bins, Integral):
        _warn_once(
            "num_bins_type",
            f"swanlab.watch() expects an integer num_bins, got {type(num_bins).__name__}, ignoring it.",
        )
        return bins
    alias = validate_bins(int(num_bins))
    if bins == Histogram.DEFAULT_BINS:
        return alias
    if alias != bins:
        _warn_once(
            "num_bins_conflict",
            f"Conflicting bins={bins} and num_bins={alias}, using bins={bins}.",
        )
    return bins


def _resolve_idx(idx: Any) -> Optional[int]:
    """``idx`` 只接受非负整数，其它形态（如 wandb 的列表）降级为忽略。"""
    if isinstance(idx, bool) or not isinstance(idx, Integral):
        _warn_once(
            "idx_type",
            f"swanlab.watch() only supports a non-negative integer idx, got {type(idx).__name__}, ignoring it.",
        )
        return None
    value = int(idx)
    if value < 0:
        _warn_once("idx_negative", f"swanlab.watch() expects a non-negative idx, got {value}, ignoring it.")
        return None
    return value


def _warn_once(reason: str, message: str) -> None:
    """同一提示在同一进程内只打印一次，避免每个 step 刷屏。"""
    if reason in _WARNED_COMPAT:
        return
    _WARNED_COMPAT.add(reason)
    console.warning(message)


# ==========================================
# 协议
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
        bins: int = ...,
        prefix: Optional[str] = ...,
        **kwargs: Any,
    ) -> None:
        """为模型注册权重/梯度直方图采集 hook。"""
        ...

    def unwatch(self, models: Any = None) -> None:
        """卸载模型 hook；``models`` 为 ``None`` 时卸载全部。"""
        ...

    def pop_pending(self) -> Dict[str, Histogram]:
        """取出并清空待上报的直方图。"""
        ...


# ==========================================
# 空实现
# ==========================================


class NullWatcher:
    """``disabled`` 模式的空实现。

    入参校验照旧执行，便于尽早暴露调用错误；但不注册任何 PyTorch hook、不产生待上报
    数据，保证被动模式下零运行时开销。
    """

    def watch(
        self,
        models: Any,
        log: Optional[str] = "gradients",
        log_freq: int = 1000,
        bins: int = Histogram.DEFAULT_BINS,
        prefix: Optional[str] = None,
        **kwargs: Any,
    ) -> None:
        validate_log(log)
        validate_log_freq(log_freq)
        bins = validate_bins(bins)
        prefix = normalize_prefix(prefix)
        resolve_compat_options(bins, prefix, kwargs)
        normalize_models(models)

    def unwatch(self, models: Any = None) -> None:
        pass

    def pop_pending(self) -> Dict[str, Histogram]:
        return {}


# ==========================================
# 实现
# ==========================================


class _WatchedModel:
    """单个模型在本 Run 下的注册信息。

    只持弱引用：用户丢掉模型后 hook 随模型一起销毁，条目由弱引用回调清理，
    避免 ``id`` 被复用时误伤新模型。
    """

    __slots__ = ("ref", "path", "handles")

    def __init__(self, model: Any, path: str, on_collected: Callable[[weakref.ref], None]) -> None:
        self.ref: weakref.ref = weakref.ref(model, on_collected)
        self.path = path
        self.handles: List[Any] = []

    @property
    def model(self) -> Any:
        return self.ref()


class _GradientProbe:
    """单个参数的梯度 hook：按 backward 次数计数，命中 ``log_freq`` 时上报直方图。

    ``eval()`` 期间同样跳过且不消耗计数：验证集、对抗样本等场景仍可能对模型求导，
    但它们反映的不是训练状态。训练态以根模型为准（``model.eval()`` 会递归切换子模块），
    因此这里只持有根模型的弱引用，既不延长模型生命周期，也不写入任何模型属性。
    """

    __slots__ = ("_key", "_log_freq", "_count", "_emit", "_model_ref")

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
        self._emit = emit
        self._model_ref = model_ref

    def __call__(self, grad: Any) -> None:
        # 必须返回 None：绝不修改梯度张量，也不影响 backward 结果
        model = self._model_ref()
        if model is None or not model.training:
            return None
        self._count += 1
        if self._count < self._log_freq:
            return None
        self._count = 0
        self._emit(self._key, grad)
        return None


class _ParameterProbe:
    """模型级 forward hook：按训练态 forward 次数计数，采集全部参数的直方图。"""

    __slots__ = ("_prefix", "_log_freq", "_count", "_emit", "_is_alive")

    def __init__(
        self,
        prefix: str,
        log_freq: int,
        emit: Callable[[str, Any], None],
        is_alive: Callable[[], bool],
    ) -> None:
        self._prefix = prefix
        self._log_freq = log_freq
        self._count = 0
        self._emit = emit
        self._is_alive = is_alive

    def __call__(self, module: Any, args: Any, output: Any) -> None:
        # eval / 推理阶段跳过：既不采集未更新的权重，也不消耗 log_freq 计数
        if not module.training or not self._is_alive():
            return None
        self._count += 1
        if self._count < self._log_freq:
            return None
        self._count = 0
        for name, param in module.named_parameters():
            if param.numel() == 0:
                continue
            self._emit(f"{self._prefix}{name}", param)
        return None


class TorchWatcher:
    """PyTorch 模型权重/梯度直方图采集器。

    采集结果先写入线程安全的 ``_pending`` 缓冲，再由 ``Run.log()`` 取出、与用户指标合并进
    同一条日志事件，因此直方图与用户指标天然共享同一个 step，也不会推进全局步数。

    同一个 key 在缓冲内互相覆盖，所以同一 step 内多次 forward/backward 只会留下最新一份。
    """

    def __init__(self, is_alive: Optional[Callable[[], bool]] = None) -> None:
        """
        :param is_alive: Run 存活判定；返回 ``False`` 时 hook 立即短路，不再采集也不分桶。
        """
        self._is_alive = is_alive or _always_alive
        # 可重入：模型的弱引用回调在 GC 时机触发，可能与持锁线程同线程，重入不会死锁
        self._lock = threading.RLock()
        self._pending: Dict[str, Histogram] = {}
        self._models: Dict[int, _WatchedModel] = {}
        self._model_counter = 0

    # ----------------------------------
    # 注册与卸载
    # ----------------------------------

    def watch(
        self,
        models: Any,
        log: Optional[str] = "gradients",
        log_freq: int = 1000,
        bins: int = Histogram.DEFAULT_BINS,
        prefix: Optional[str] = None,
        **kwargs: Any,
    ) -> None:
        """为模型注册权重/梯度直方图采集 hook。

        直接调用不会产生数据：hook 只在后续 forward / backward 中按 ``log_freq`` 采集。

        :param models: 单个模型、模型序列或 ``{名字: 模型}`` 映射。
        :param log: ``"gradients"`` 记录梯度、``"parameters"`` 记录权重、``"all"`` 两者都记，
            ``None`` 不挂直方图 hook。
        :param log_freq: 采集频率，以 forward / backward 次数为单位，默认 1000。
        :param bins: 直方图桶数，取值 ``1..512``。
        :param prefix: 可选自定义前缀，出现在 ``gradients/`` 之后，首尾 ``/`` 与空白会被清洗。
        :param kwargs: wandb 兼容参数：``log_graph`` 暂不支持（提示一次后忽略）、``num_bins``
            是 ``bins`` 的别名、``idx`` 用作起始模型编号、``criterion`` 静默忽略；其余未知
            参数按「暂不支持的采集能力」提示一次后忽略。
        :raises ValueError: 模型已被 watch 且未 unwatch、生成的模型前缀冲突，
            或 ``log`` / ``log_freq`` / ``bins`` 非法。
        :raises TypeError: ``models`` 不是 ``torch.nn.Module``，或其它参数类型非法。
        :raises ImportError: 未安装 ``torch``，或启用采集但未安装 ``numpy``。
        """
        log = validate_log(log)
        log_freq = validate_log_freq(log_freq)
        bins = validate_bins(bins)
        prefix = normalize_prefix(prefix)
        bins, idx = resolve_compat_options(bins, prefix, kwargs)
        named = isinstance(models, MappingABC)
        sequence = _is_model_sequence(models)
        pairs = normalize_models(models)
        # torch 懒导入：未安装时给出清晰的 ImportError，也不让 Run 初始化阶段就拉起 torch
        _ensure_torch_models(vendor.torch, pairs)
        if log is not None:
            _ = vendor.np
        emit = self._emit(bins)

        with self._lock:
            self._ensure_not_watched(pairs)
            counter = self._model_counter
            registered: List[Tuple[Any, _WatchedModel]] = []
            try:
                plans = self._plan(pairs, named=named, sequence=sequence, prefix=prefix, start=idx)
                self._ensure_unique_paths(plans)
                for model, path in plans:
                    registered.append((model, self._register(model, path, log, log_freq, emit)))
            except BaseException:
                # 本次调用已挂上的 hook 全部回滚，追踪表与编号复位，不留半残状态
                for _, entry in registered:
                    _remove_handles(entry.handles)
                self._model_counter = counter
                raise
            for model, entry in registered:
                self._models[id(model)] = entry

    def unwatch(self, models: Any = None) -> None:
        """卸载模型 hook。

        :param models: ``None`` 表示卸载全部已注册模型的 hook 并清空追踪表（自动编号归零）；
            指定模型时只卸载对应模型，未注册过的模型安全 no-op。
        """
        if models is None:
            with self._lock:
                entries = list(self._models.values())
                self._models.clear()
                self._model_counter = 0
            for entry in entries:
                _remove_handles(entry.handles)
            return
        if _is_model_sequence(models) and len(models) == 0:
            return
        for model in (model for _, model in normalize_models(models)):
            entry = self._take_model(model)
            if entry is None:
                console.debug(f"SwanLab watch: {type(model).__name__} is not watched, skip unwatch.")
                continue
            _remove_handles(entry.handles)

    def _take_model(self, model: Any) -> Optional[_WatchedModel]:
        """从追踪表移除并返回模型条目；未注册或身份不匹配时返回 ``None``。"""
        with self._lock:
            entry = self._models.get(id(model))
            if entry is None:
                return None
            if entry.model is not model:
                # 弱引用已失效但条目尚未清理，或 id 已被新模型复用
                self._models.pop(id(model), None)
                return None
            self._models.pop(id(model), None)
            if not self._models:
                # 追踪表清空后编号归零，避免「watch → unwatch → watch」莫名变成 model_1
                self._model_counter = 0
            return entry

    # ----------------------------------
    # 采集缓冲
    # ----------------------------------

    def pop_pending(self) -> Dict[str, Histogram]:
        """取出并清空待上报的直方图，由 ``Run.log()`` 在算出 step 之后调用。"""
        with self._lock:
            if not self._pending:
                return {}
            pending, self._pending = self._pending, {}
            return pending

    def _emit(self, bins: int) -> Callable[[str, Any], None]:
        """生成采集回调：先判存活再分桶，单次失败只跳过当前张量。

        回调刻意不捕获模型对象，避免在 hook 里形成对模型的强引用。
        """

        def emit(key: str, tensor: Any) -> None:
            if not self._is_alive():
                return
            with safe.block(level="debug", message="SwanLab failed to collect histogram for watch"):
                histogram = tensor_to_histogram(tensor, bins)
                if histogram is None:
                    return
                with self._lock:
                    self._pending[key] = histogram

        return emit

    # ----------------------------------
    # 内部：命名与注册
    # ----------------------------------

    def _ensure_not_watched(self, pairs: List[Tuple[Optional[str], Any]]) -> None:
        """同一 Run 内不允许重复 watch 同一模型实例，避免静默叠加双份 hook。"""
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
        """拒绝与现有或同批模型重复的指标前缀，避免缓冲互相覆盖。"""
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
        """按方案第 3 节的前缀规则为每个模型分配 key 前缀。

        映射自带名字，不消耗自动编号；序列与单模型的编号挂在 Run 实例上，因此多次
        ``watch()`` 与一次传入多个模型的编号结果一致。

        ``model_{n}`` 的规则：

        * 映射：用 key 作段，不带编号；
        * 单模型：只在编号不为 0（前面已 watch 过）时带上编号，``prefix`` 不参与；
        * 序列：带 ``prefix`` 时全部编号（从 ``model_0`` 起），否则与单模型一致。
        """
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
            plans.append((model, _join(*segments)))
        if not named:
            self._model_counter = max(self._model_counter, base + len(pairs))
        return plans

    def _register(
        self, model: Any, path: str, log: Optional[str], log_freq: int, emit: Callable[[str, Any], None]
    ) -> _WatchedModel:
        """挂载 hook；失败时回滚本模型已挂上的 handle，异常继续上抛给调用方。"""
        entry = _WatchedModel(model, path, self._on_collected(id(model)))
        model_ref = weakref.ref(model)
        try:
            if log in (_PARAMETERS, "all"):
                entry.handles.append(
                    model.register_forward_hook(
                        _ParameterProbe(_join(_PARAMETERS, path) + "/", log_freq, emit, self._is_alive)
                    )
                )
            if log in (_GRADIENTS, "all"):
                for name, param in model.named_parameters():
                    if not param.requires_grad or param.numel() == 0:
                        continue
                    entry.handles.append(
                        param.register_hook(_GradientProbe(_join(_GRADIENTS, path, name), log_freq, emit, model_ref))
                    )
        except BaseException:
            _remove_handles(entry.handles)
            raise
        return entry

    def _on_collected(self, identity: int) -> Callable[[weakref.ref], None]:
        """模型被回收时的清理回调：只捕获追踪表与锁，不反向持有 watcher 或模型。"""
        models, lock = self._models, self._lock

        def cleanup(ref: weakref.ref) -> None:
            with lock:
                entry = models.get(identity)
                if entry is not None and entry.ref() is None:
                    models.pop(identity, None)

        return cleanup


# ==========================================
# 工具函数
# ==========================================


def _always_alive() -> bool:
    return True


def _join(*parts: Optional[str]) -> str:
    """拼接 key 片段，跳过空片段。"""
    return "/".join(part.strip("/") for part in parts if part)


def _ensure_torch_models(torch: Any, pairs: List[Tuple[Optional[str], Any]]) -> None:
    """权威的模块类型校验，需要 torch 才能判断 ``nn.Module``。"""
    for _, model in pairs:
        if not isinstance(model, torch.nn.Module):
            raise TypeError(f"watch() expects torch.nn.Module instances, got {type(model).__name__}")


def _remove_handles(handles: List[Any]) -> None:
    """移除已注册的 hook，可重复调用。"""
    for handle in handles:
        with safe.block(level="debug", message="SwanLab failed to remove watch hook"):
            handle.remove()
    handles.clear()
