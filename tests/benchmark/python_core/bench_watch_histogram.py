"""watch 直方图大张量与多参数性能基准（独立脚本，不阻塞单元测试 CI）。

运行示例：
    uv run python tests/benchmark/python_core/bench_watch_histogram.py --numel 20000000 --repeats 5
"""

from __future__ import annotations

import argparse
import gc
import os
import resource
import statistics
import sys
import time
from typing import Any, Callable, Optional

import psutil
import torch as _torch

from swanlab.sdk.internal.run.components.watch import DEFAULT_MAX_SAMPLES, TorchWatcher, tensor_to_histogram

torch: Any = _torch
_PROC = psutil.Process(os.getpid())
_MIB = 1024 * 1024


def _max_rss_mib() -> float:
    """获取进程历史最大 RSS（macOS 为字节，Linux 为 KiB）。"""
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return raw / _MIB if sys.platform == "darwin" else raw / 1024.0


def _measure(label: str, fn: Callable[[], Any], *, repeats: int) -> None:
    gc.collect()
    # 预热一次，排除首次算子初始化与 allocator 建池抖动
    result = fn()
    if torch.cuda.is_available():
        torch.cuda.synchronize()

    rss_before_mib = _PROC.memory_info().rss / _MIB
    cuda_baseline_mib = torch.cuda.memory_allocated() / _MIB if torch.cuda.is_available() else 0.0
    if torch.cuda.is_available():
        torch.cuda.reset_peak_memory_stats()

    latencies_ms = []
    rss_peak_delta_mib = 0.0
    for _ in range(repeats):
        t0 = time.perf_counter()
        result = fn()
        if torch.cuda.is_available():
            torch.cuda.synchronize()
        latencies_ms.append((time.perf_counter() - t0) * 1000.0)
        rss_now_mib = _PROC.memory_info().rss / _MIB
        rss_peak_delta_mib = max(rss_peak_delta_mib, rss_now_mib - rss_before_mib)

    latencies_ms.sort()
    median_ms = statistics.median(latencies_ms)
    p95_ms = latencies_ms[min(len(latencies_ms) - 1, int(len(latencies_ms) * 0.95))]

    mem_info = f"rss_delta={rss_peak_delta_mib:+.1f} MiB, max_rss={_max_rss_mib():.1f} MiB"
    if torch.cuda.is_available():
        cuda_peak_mib = torch.cuda.max_memory_allocated() / _MIB
        cuda_delta_mib = cuda_peak_mib - cuda_baseline_mib
        mem_info += f", cuda_base={cuda_baseline_mib:.1f} MiB, cuda_peak_delta={cuda_delta_mib:+.1f} MiB"

    count = sum(result.values) if result is not None else 0
    print(f"[{label:30s}] median={median_ms:7.2f} ms, p95={p95_ms:7.2f} ms | {mem_info} | count={count}")


def run_benchmark(numel: int, device_str: str, max_samples: Optional[int], repeats: int) -> None:
    device = torch.device(device_str)
    print(
        f"=== watch histogram benchmark: numel={numel:,}, device={device}, "
        f"max_samples={max_samples}, repeats={repeats} ==="
    )

    contig = torch.randn(numel, dtype=torch.bfloat16, device=device)
    _measure(
        "contig bf16 (sampled)",
        lambda t=contig: tensor_to_histogram(t, bins=64, max_samples=max_samples),
        repeats=repeats,
    )
    _measure(
        "contig bf16 (exact)",
        lambda t=contig: tensor_to_histogram(t, bins=64, max_samples=None),
        repeats=repeats,
    )
    del contig
    gc.collect()

    rows = 4096
    cols = max(1, numel // rows)
    non_contig = torch.randn(cols, rows, dtype=torch.bfloat16, device=device).T
    assert not non_contig.is_contiguous()
    _measure(
        "non-contig bf16 (sampled)",
        lambda t=non_contig: tensor_to_histogram(t, bins=64, max_samples=max_samples),
        repeats=repeats,
    )
    del non_contig
    gc.collect()

    tiny = torch.tensor([-2.0, -0.5, 0.0, 0.5, 2.0], dtype=torch.bfloat16, device=device)
    expanded = tiny.expand(100_000, 100_000, 5)
    _measure(
        "expanded 50B view (sampled)",
        lambda t=expanded: tensor_to_histogram(t, bins=64, max_samples=max_samples),
        repeats=repeats,
    )

    moe = torch.nn.Sequential(*[torch.nn.Linear(16, 16) for _ in range(1000)])
    watcher = TorchWatcher()
    t0 = time.perf_counter()
    watcher.watch(moe, log="gradients", log_freq=100, include=["0.*", "500.*", "999.*"], max_params=64)
    reg_ms = (time.perf_counter() - t0) * 1000.0
    print(f"[{'watch reg 2000 -> filtered':30s}] {reg_ms:6.2f} ms")
    watcher.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark SwanLab watch histogram on large tensors.")
    parser.add_argument("--numel", type=int, default=20_000_000, help="Number of elements for dense tensors.")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--max-samples", type=int, default=DEFAULT_MAX_SAMPLES)
    parser.add_argument("--repeats", type=int, default=5, help="Timed repeats after warmup.")
    args = parser.parse_args()
    run_benchmark(args.numel, args.device, args.max_samples, args.repeats)


if __name__ == "__main__":
    main()
