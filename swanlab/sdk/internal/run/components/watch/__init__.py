"""
@author: Nexisato
@file: __init__.py
@time: 2026/12/9
@description: watch 组件：模型权重/梯度采集与分桶
"""

from .stats import DEFAULT_MAX_SAMPLES, tensor_to_histogram, validate_bins
from .watcher import DEFAULT_MAX_CONCURRENCY, NullWatcher, TorchWatcher, WatcherProtocol

__all__ = [
    "DEFAULT_MAX_SAMPLES",
    "DEFAULT_MAX_CONCURRENCY",
    "tensor_to_histogram",
    "validate_bins",
    "WatcherProtocol",
    "TorchWatcher",
    "NullWatcher",
]
