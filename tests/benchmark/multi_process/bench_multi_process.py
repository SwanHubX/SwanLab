"""
@author: nexisato
@file: bench_multi_process.py
@description: 多进程并行基准：N 个 SDK 进程写同一个实验（parallel="shared"），对比
              Go 共享模式 / Go 独占模式 / Python core 三种运行方式。

三组用来分离两件事：
  - core 实现差异：Go 独占（N 个 core 进程） vs Python core（每进程各自实现）
  - 运行方式差异：Go 共享（1 个 core 进程） vs Go 独占（N 个 core 进程）

注意 detach=True 只共享 Go 进程、HTTP 连接池和站点探测结果；本地写入、上传队列、
预算、心跳、步数去重都是每个会话各一份，所以 N 个 rank 是「1 个进程 + N 套会话资源」。

用法::

    uv run python tests/benchmark/multi_process/bench_multi_process.py --ranks 4 --steps 20 --keys 200
    uv run python tests/benchmark/multi_process/bench_multi_process.py --ranks 16 --steps 100 --keys 1000
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import common as H  # noqa: E402

# 三种运行方式；go-shared 用 detach=True，go-owner 用默认的每进程独占。
TOPOLOGIES: Dict[str, Dict[str, Any]] = {
    "go-shared": {"core": "go", "detach": True, "expected_cores": "shared"},
    "go-owner": {"core": "go", "detach": False, "expected_cores": "per-rank"},
    "python": {"core": "python", "detach": False, "expected_cores": 0},
}

DEFAULT_STEPS = 100
DEFAULT_KEYS = 1000
DEFAULT_RANKS = 4


# ===========================================================================
# 子进程 Worker
# ===========================================================================


def _emit_phase(name: str, **extra: Any) -> None:
    payload = {"name": name, "t": time.monotonic(), "rank": extra.pop("rank", -1)}
    payload.update(extra)
    print(H.PHASE_MARK + json.dumps(payload), flush=True)


def _cores_seen(detach: bool) -> List[int]:
    """返回本进程实际连着的 core pid。

    共享模式下 core 不是本进程的子进程，直接读共享 port-file；
    独占模式下 core 是子进程，按 ppid 反查。
    """
    if detach:
        getuid = getattr(os, "getuid", None)
        uid = getuid() if getuid is not None else 0
        port = Path(f"/tmp/swanlab-core-{uid}") / "core.port"
        pid = H.read_port_file_pid(port)
        return [pid] if pid else []
    return H.core_pids(parent_pid=os.getpid())


def _wait_barrier(path: Path, timeout: float = 120.0) -> None:
    """等待父进程释放启动屏障，确保所有 rank 在 init 完成后同时开始记录。"""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if path.exists():
            content = path.read_text(encoding="utf-8", errors="replace").strip()
            if content == "abort":
                raise RuntimeError("barrier aborted")
            if content == "go":
                return
        time.sleep(0.005)
    raise TimeoutError(f"barrier timeout waiting for {path}")


def run_worker(args: argparse.Namespace) -> None:
    import swanlab

    core_impl = H.backend_kind()
    violations = H.isolation_problems()
    _emit_phase("ready", rank=args.rank, core_impl=core_impl)

    settings = swanlab.Settings(
        core=swanlab.Settings.Core(
            detach=bool(args.detach),
            record_batch=int(args.record_batch),
            record_interval=float(args.record_interval),
        ),
        probe=swanlab.Settings.Probe(monitor=False),
    )

    t_init_start = time.perf_counter()
    run = swanlab.init(
        mode="online",
        project=args.project,
        experiment_name=args.experiment,
        id=args.run_id,
        parallel="shared",
        settings=settings,
    )
    init_ms = (time.perf_counter() - t_init_start) * 1000.0
    env_info = H.runtime_env_info(run, core_binary=H.resolve_core_binary(args.core_binary))
    cores_seen = _cores_seen(bool(args.detach))
    _emit_phase("init_done", rank=args.rank, init_ms=round(init_ms, 2), cores_seen=cores_seen)

    if args.barrier_file:
        _wait_barrier(Path(args.barrier_file), timeout=120.0)

    probe = H.StatsProbe(run)
    probe.start()

    combine_keys = [f"combine/train_{index}" for index in range(int(args.keys))]
    independent_keys = [f"independent_{args.rank}/train_{index}" for index in range(int(args.keys))]
    ranks = int(args.ranks)
    latencies: List[float] = []
    error: Optional[str] = None

    try:
        t_total_start = time.perf_counter()
        for step in range(int(args.steps)):
            combine = {key: 0.5 + (step % 1000) * 1e-4 for key in combine_keys}
            independent = {key: 0.25 + (step % 1000) * 1e-4 for key in independent_keys}
            t0 = time.perf_counter()
            run.log(combine, step=step * ranks + args.rank)
            run.log(independent, step=step)
            latencies.append((time.perf_counter() - t0) * 1e6)
            if args.sleep:
                time.sleep(float(args.sleep))
            if step % 20 == 0:
                _emit_phase("progress", rank=args.rank, step=step)

        producer_s = time.perf_counter() - t_total_start
        _emit_phase("producer_done", rank=args.rank, producer_s=round(producer_s, 4))

        t_finish_start = time.perf_counter()
        run.finish()
        finish_ms = (time.perf_counter() - t_finish_start) * 1000.0
        total_s = time.perf_counter() - t_total_start
        _emit_phase("finish_done", rank=args.rank, finish_ms=round(finish_ms, 2))

        probe.stop()
        run_dir = Path(run._ctx.run_dir)
        run_file_bytes = sum(path.stat().st_size for path in run_dir.glob("run-*.swanlab"))
        run_file = next(iter(sorted(run_dir.glob("run-*.swanlab")))).name if run_file_bytes else ""
    except BaseException as exc:  # noqa: BLE001 - 带上下文回传父进程
        error = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        probe.stop()

    result = {
        "ok": error is None,
        "error": error,
        "rank": int(args.rank),
        "ranks": ranks,
        "steps": int(args.steps),
        "keys": int(args.keys),
        "sleep": float(args.sleep),
        "detach": bool(args.detach),
        "core_impl": core_impl,
        "core_class": env_info["core_class"],
        "env_info": env_info,
        "isolation_problems": violations,
        "init_ms": round(init_ms, 2),
        "producer_s": round(producer_s, 4),
        "finish_ms": round(finish_ms, 2),
        "total_s": round(total_s, 4),
        "scalar_expected": int(args.steps) * int(args.keys) * 2,
        "latency_us": H.latency_stats(latencies),
        "run_dir": str(run_dir),
        "local_records": {},
        "run_file": run_file,
        "run_file_bytes": run_file_bytes,
        "upload": probe.summary(),
        "cores_seen": cores_seen,
        "cores_seen_at_exit": _cores_seen(bool(args.detach)),
    }
    print(H.RESULT_MARK + json.dumps(result), flush=True)


# ===========================================================================
# 父进程编排
# ===========================================================================


def _child_argv(
    script: Path,
    args: argparse.Namespace,
    rank: int,
    interpreter: str,
    detach: bool,
    barrier_file: Optional[Path] = None,
) -> List[str]:
    return [
        interpreter,
        str(script),
        "--worker",
        "--rank",
        str(rank),
        "--ranks",
        str(args.ranks),
        "--steps",
        str(args.steps),
        "--keys",
        str(args.keys),
        "--sleep",
        str(args.sleep),
        "--run-id",
        args.run_id,
        "--project",
        args.project,
        "--experiment",
        args.experiment,
        "--record-batch",
        str(args.record_batch),
        "--record-interval",
        str(args.record_interval),
        *(["--detach"] if detach else []),
        *(["--barrier-file", str(barrier_file)] if barrier_file else []),
    ]


def run_case(args: argparse.Namespace, topology: str, workdir: Path, interpreter: str) -> Dict[str, Any]:
    import threading

    spec = TOPOLOGIES[topology]
    H.cleanup_stale_cores()

    case_dir = workdir / f"{topology}-{int(time.time() * 1000) % 100000}"
    mock_dir = case_dir / "mock"
    mock_dir.mkdir(parents=True, exist_ok=True)
    barrier_path = case_dir / "start.barrier"
    checks = H.Checks()
    script = Path(__file__).resolve()
    procs: List[subprocess.Popen] = []
    child_pids: List[int] = []
    stderr_paths: List[Path] = []
    stdout_lines: List[str] = []
    phases: Dict[str, float] = {}
    core_ever_seen: set[int] = set()
    init_done_ranks: set[int] = set()
    finish_done_ranks: set[int] = set()
    state_lock = threading.Lock()
    all_init_event = threading.Event()
    all_finish_event = threading.Event()
    poller_stop = threading.Event()

    def _write_barrier(value: str) -> None:
        tmp = barrier_path.with_suffix(".tmp")
        tmp.write_text(value, encoding="utf-8")
        os.replace(tmp, barrier_path)

    def _drain(proc: subprocess.Popen) -> None:
        assert proc.stdout is not None
        for line in proc.stdout:
            with state_lock:
                stdout_lines.append(line)
            if line.startswith(H.PHASE_MARK):
                payload = json.loads(line[len(H.PHASE_MARK) :])
                name = str(payload.get("name"))
                rank = int(payload.get("rank", -1))
                now = time.monotonic()
                with state_lock:
                    phases[f"{rank}:{name}"] = now
                    if name == "init_done":
                        for pid in payload.get("cores_seen") or []:
                            if pid:
                                core_ever_seen.add(int(pid))
                        if rank >= 0:
                            init_done_ranks.add(rank)
                            if len(init_done_ranks) >= args.ranks:
                                all_init_event.set()
                    elif name == "finish_done":
                        if rank >= 0:
                            finish_done_ranks.add(rank)
                            if len(finish_done_ranks) >= args.ranks:
                                all_finish_event.set()

    def _poll_cores() -> None:
        while not poller_stop.is_set():
            found = H.core_pids()
            if found:
                with state_lock:
                    core_ever_seen.update(found)
            poller_stop.wait(0.05)

    mock = H.MockCloud(mock_dir, latency_ms=args.latency_ms)
    with mock:

        def pids_fn() -> List[int]:
            with state_lock:
                pids = list(child_pids) + sorted(core_ever_seen)
            if mock.pid:
                pids.append(mock.pid)
            return pids

        core_poller = threading.Thread(target=_poll_cores, daemon=True, name="bench-core-poller")
        core_poller.start()
        sampler = H.Sampler(pids_fn, interval=0.05)
        sampler.start()
        spawn_at = sampler.capture()

        readers: List[threading.Thread] = []
        for rank in range(args.ranks):
            rank_dir = case_dir / f"rank{rank}"
            (rank_dir / "cwd").mkdir(parents=True, exist_ok=True)
            (rank_dir / "root").mkdir(parents=True, exist_ok=True)
            env = H.build_child_env(
                mock.url,
                root=rank_dir / "root",
                cwd=rank_dir / "cwd",
                core_impl=spec["core"],
                core_binary=H.resolve_core_binary(args.core_binary),
            )
            stderr_path = rank_dir / "child.stderr.log"
            stderr_paths.append(stderr_path)
            handle = stderr_path.open("w", encoding="utf-8")
            proc = subprocess.Popen(
                _child_argv(script, args, rank, interpreter, bool(spec["detach"]), barrier_file=barrier_path),
                cwd=str(rank_dir / "cwd"),
                env=env,
                stdout=subprocess.PIPE,
                stderr=handle,
                text=True,
                bufsize=1,
            )
            procs.append(proc)
            with state_lock:
                child_pids.append(proc.pid)
            reader = threading.Thread(target=_drain, args=(proc,), daemon=True)
            reader.start()
            readers.append(reader)
            # 让 rank 依次启动，避免同时抢启动锁（真实 DDP 也是逐个拉起）。
            if args.stagger > 0 and rank < args.ranks - 1:
                time.sleep(args.stagger)

        # 等待所有 rank init 完成；若有 rank 提前退出则立刻终止屏障避免死等。
        init_deadline = time.monotonic() + 120.0
        aborted = False
        while not all_init_event.is_set():
            if any(proc.poll() is not None for proc in procs):
                _write_barrier("abort")
                aborted = True
                break
            if time.monotonic() >= init_deadline:
                _write_barrier("abort")
                aborted = True
                break
            all_init_event.wait(0.05)

        if not aborted:
            found = H.core_pids()
            if found:
                with state_lock:
                    core_ever_seen.update(found)
            barrier_at = sampler.capture()
            _write_barrier("go")

            finish_deadline = time.monotonic() + args.timeout
            while not all_finish_event.is_set():
                if all(proc.poll() is not None for proc in procs):
                    break
                if time.monotonic() >= finish_deadline:
                    break
                all_finish_event.wait(0.05)
            all_finish_at = sampler.capture()
        else:
            barrier_at = spawn_at
            all_finish_at = sampler.capture()

        for proc in procs:
            proc.wait(timeout=args.timeout)
        exit_at = time.monotonic()
        for reader in readers:
            reader.join(timeout=10)
        poller_stop.set()
        core_poller.join(timeout=5)
        final_core_pids = H.core_pids()
        with state_lock:
            core_ever_seen.update(final_core_pids)
            ever_seen_snapshot = set(core_ever_seen)
        sampler.stop()
        stderr_text = "".join(H.stderr_for_pid(pid) for pid in sorted(ever_seen_snapshot))
        mock_stats = mock.stats()

    for proc in procs:
        if proc.stderr is not None:
            proc.stderr.close()

    results: List[Dict[str, Any]] = []
    for line in stdout_lines:
        if line.startswith(H.RESULT_MARK):
            results.append(json.loads(line[len(H.RESULT_MARK) :]))
    results.sort(key=lambda item: item["rank"])

    if len(results) != args.ranks:
        child_stderr = "\n".join(path.read_text(encoding="utf-8", errors="replace")[-1500:] for path in stderr_paths)
        raise RuntimeError(
            f"仅 {len(results)}/{args.ranks} 个 rank 产出结果（topology={topology}）\n"
            f"--- child stderr ---\n{child_stderr}\n--- core stderr ---\n{stderr_text[-3000:]}"
        )

    # 在全部 rank finish 之后由父进程离线扫描本地文件，避免先行结束的 rank 抢占磁盘和 CPU。
    for item in results:
        item["local_records"] = H.scan_local_records(Path(item["run_dir"]))

    # ---- 校验 -------------------------------------------------------------
    expected_scalars = args.ranks * args.steps * args.keys * 2
    local_scalars = sum(item["local_records"].get("scalar", 0) for item in results)
    mock_scalars = mock_stats["metrics_by_type"]["scalar"]

    if spec["core"] != "none":
        checks.add(
            "实际使用的 core 与预期一致",
            all(item["core_impl"] == spec["core"] for item in results),
            str(sorted({item["core_impl"] for item in results})),
        )
        checks.add(
            "子进程未连真实后端",
            all(not item["isolation_problems"] for item in results),
            str([item["isolation_problems"] for item in results if item["isolation_problems"]]),
        )
        expect_class = "CorePython" if spec["core"] == "python" else "CoreGo"
        checks.add(
            "后端实现类名与预期一致",
            all(item.get("core_class") == expect_class for item in results),
            str(sorted({str(item.get("core_class")) for item in results})),
        )
        if args.expect_version:
            versions = sorted({str((item.get("env_info") or {}).get("swanlab_version")) for item in results})
            checks.equal("子进程 swanlab 版本", versions, [args.expect_version])
        if args.expect_path:
            target = str(Path(args.expect_path).expanduser().resolve())
            files = [str((item.get("env_info") or {}).get("swanlab_file") or "") for item in results]
            checks.add("子进程 swanlab 导入路径", all(f.startswith(target) for f in files), f"{sorted(set(files))}")
        if spec["core"] == "python":
            grpc_flags = {(item.get("env_info") or {}).get("grpc_installed") for item in results}
            checks.add("纯 Python core 环境无 grpcio", grpc_flags == {False}, f"{grpc_flags}")
    # 判断依据是子进程自己上报的 pid；父进程轮询可能错过短命进程。
    reported: List[int] = []
    for item in results:
        reported.extend(item.get("cores_seen") or [])
    if spec["expected_cores"] == "shared":
        checks.equal("共享模式下只有 1 个 core 进程", len(set(reported)), 1)
        checks.add("所有 rank 连的是同一个 core", len(set(reported)) == 1, f"pids={sorted(set(reported))}")
    elif spec["expected_cores"] == "per-rank":
        checks.equal("每个 rank 各启动 1 个 core 进程", len(reported), args.ranks)
        checks.equal("各 rank 用的 core 进程互不相同", len(set(reported)), args.ranks)
    else:
        checks.equal("Python core 不应启动 core 进程", len(set(reported)), 0)
    checks.equal("mock 收到标量条数", mock_scalars, expected_scalars)
    checks.equal("本地落盘标量条数合计", local_scalars, expected_scalars)
    if args.latency_ms == 0:
        checks.add(
            "各 rank 均无上传暂停",
            not any(item["upload"]["paused_seen"] for item in results),
            "出现 upload.paused=true",
        )
    checks.add(
        "core stderr 无错误",
        not any(token in stderr_text for token in ("panic", "store errored", "Error")),
        stderr_text[-800:],
    )
    checks.add(
        "各 rank 落盘条数与预期一致",
        _local_counts_ok(results, args),
        f"每 rank 期望 {args.steps * args.keys * 2} 条标量",
    )

    tracked_core_pids = sorted((ever_seen_snapshot | set(reported)) if spec["core"] == "go" else set())
    child_pids_final = [proc.pid for proc in procs]
    all_pids = child_pids_final + tracked_core_pids
    mock_pids = [mock.pid] if mock.pid else []

    wall_s = max(all_finish_at - barrier_at, 1e-9)
    wall_total_s = max(exit_at - spawn_at, 1e-9)
    cpu_core_s = sampler.cpu_seconds(tracked_core_pids, barrier_at, all_finish_at)
    cpu_s = sampler.cpu_seconds(all_pids, barrier_at, all_finish_at)
    mock_cpu_s = sampler.cpu_seconds(mock_pids, barrier_at, all_finish_at)
    p99 = max(item["latency_us"]["p99"] for item in results)

    record = {
        "topology": topology,
        "core": spec["core"],
        "detach": bool(spec["detach"]),
        "ranks": args.ranks,
        "steps": args.steps,
        "keys": args.keys,
        "sleep": float(args.sleep),
        "record_batch": int(args.record_batch),
        "record_interval": float(args.record_interval),
        "wall_s": round(wall_s, 4),
        "wall_total_s": round(wall_total_s, 4),
        "scalar_expected": expected_scalars,
        "throughput_rec_per_s": round(expected_scalars / wall_s, 1),
        "init_ms_median": _median([item["init_ms"] for item in results]),
        "producer_s_max": max(item["producer_s"] for item in results),
        "finish_ms_max": max(item["finish_ms"] for item in results),
        "latency_p99_max_us": p99,
        "has_phys_footprint": sampler.has_phys_footprint,
        "rss_children_peak": sampler.peak_rss(child_pids_final, spawn_at, all_finish_at),
        "rss_core_peak": sampler.peak_rss(tracked_core_pids, spawn_at, all_finish_at),
        "rss_total_peak": sampler.peak_rss(all_pids, spawn_at, all_finish_at),
        "phys_children_peak": sampler.peak_phys(child_pids_final, spawn_at, all_finish_at),
        "phys_core_peak": sampler.peak_phys(tracked_core_pids, spawn_at, all_finish_at),
        "phys_total_peak": sampler.peak_phys(all_pids, spawn_at, all_finish_at),
        "cpu_core_s": round(cpu_core_s, 2),
        "cpu_total_s": round(cpu_s, 2),
        "cpu_pct_total": round(100.0 * cpu_s / wall_s, 1),
        "core_count": len(set(reported)),
        "core_pids": sorted(set(reported)),
        "core_class": sorted({str(item.get("core_class")) for item in results}),
        "env_info": results[0].get("env_info", {}) if results else {},
        "disk_bytes": sum(item["run_file_bytes"] for item in results),
        "mock": {
            "by_type": mock_stats["metrics_by_type"],
            "house_total": mock_stats["house_metrics_total"],
            "batches": mock_stats["metrics_batches"],
            "experiments": len(mock_stats["experiments"]),
            "heartbeats": mock_stats["heartbeats"],
            "files_completed": mock_stats["files_completed"],
            "cpu_s": round(mock_cpu_s, 2),
            "cpu_pct": round(100.0 * mock_cpu_s / wall_s, 1),
            "rss_peak": sampler.peak_rss(mock_pids, spawn_at, all_finish_at),
            "phys_peak": sampler.peak_phys(mock_pids, spawn_at, all_finish_at),
        },
        "per_rank": [
            {
                "rank": item["rank"],
                "init_ms": item["init_ms"],
                "producer_s": item["producer_s"],
                "finish_ms": item["finish_ms"],
                "p99_us": item["latency_us"]["p99"],
                "scalar_local": item["local_records"].get("scalar", 0),
                "uploaded_records": item["upload"]["max_uploaded_records"],
                "max_buffered_bytes": item["upload"]["max_buffered_bytes"],
                "max_pending_records": item["upload"]["max_pending_records"],
                "paused": item["upload"]["paused_seen"],
            }
            for item in results
        ],
        "checks": [{"name": c.name, "ok": c.ok, "detail": c.detail} for c in checks.items],
        "ok": checks.ok(),
    }
    H.cleanup_stale_cores()
    if not args.keep:
        shutil.rmtree(case_dir, ignore_errors=True)
    return record


def _local_counts_ok(results: List[Dict[str, Any]], args: argparse.Namespace) -> bool:
    """每个 rank 每步写两类指标各 keys 条，本地标量条数应为 steps * keys * 2。

    共享指标用 step * ranks + rank 生成，各 rank 的 step 互不重叠，因此只要条数
    对得上就不会互相覆盖。
    """
    expected = args.steps * args.keys * 2
    return expected > 0 and all(item["local_records"].get("scalar", 0) == expected for item in results)


# ===========================================================================
# 报告
# ===========================================================================


def _median(values: List[float]) -> float:
    ordered = sorted(values)
    return ordered[len(ordered) // 2] if ordered else 0.0


def _spread(values: List[float]) -> float:
    """同一配置多次重复的相对离散度：(max-min)/中位数，百分比。"""
    if len(values) < 2:
        return 0.0
    middle = _median(values)
    return round((max(values) - min(values)) / middle * 100, 1) if middle else 0.0


def pick_best(records: List[Dict[str, Any]]) -> Dict[str, Any]:
    """同一拓扑多次重复：取墙钟中位数那一次作为代表。"""
    if len(records) == 1:
        return records[0]
    target = _median([rec["wall_s"] for rec in records])
    return min(records, key=lambda rec: abs(rec["wall_s"] - target))


def _fmt_bytes(value: int) -> str:
    for unit, scale in (("GB", 1 << 30), ("MB", 1 << 20), ("KB", 1 << 10)):
        if value >= scale:
            return f"{value / scale:.1f} {unit}"
    return f"{value} B"


def render(records: List[Dict[str, Any]]) -> str:
    rows = []
    for rec in records:
        rows.append(
            [
                rec["topology"],
                rec["ranks"],
                rec["core_count"],
                rec["wall_s"],
                f"{rec['spread_pct']}%",
                rec["throughput_rec_per_s"],
                rec["init_ms_median"],
                rec["finish_ms_max"],
                rec["latency_p99_max_us"],
                _fmt_bytes(rec["rss_children_peak"]),
                _fmt_bytes(rec["rss_core_peak"]),
                _fmt_bytes(rec["rss_total_peak"]),
                _fmt_bytes(rec.get("phys_total_peak", 0)) if rec.get("has_phys_footprint") else "—",
                f"{rec['cpu_pct_total']}%",
                f"{rec['mock'].get('cpu_pct', 0.0)}%",
                f"{sum(1 for c in rec['checks'] if c['ok'])}/{len(rec['checks'])}",
            ]
        )
    headers = [
        "topology",
        "ranks",
        "cores",
        "wall(s)",
        "spread",
        "rec/s",
        "init(ms)",
        "finish(ms)",
        "p99(us)",
        "rss py",
        "rss core",
        "rss total",
        "phys tot",
        "cpu",
        "mock cpu",
        "checks",
    ]
    out = [
        H.render_table(
            headers,
            rows,
            widths=[14, 7, 7, 10, 8, 12, 10, 12, 11, 10, 10, 11, 11, 9, 10, 9],
        )
    ]
    out.append("")
    detail = []
    for rec in records:
        detail.append(
            [
                rec["topology"],
                rec["mock"]["by_type"]["scalar"],
                rec["mock"]["house_total"],
                rec["mock"]["batches"],
                rec["mock"]["experiments"],
                rec["mock"]["heartbeats"],
                _fmt_bytes(rec["disk_bytes"]),
            ]
        )
    out.append(
        H.render_table(
            ["topology", "mock scalar", "mock total", "batches", "experiments", "heartbeats", "disk"],
            detail,
            widths=[14, 13, 12, 10, 13, 12, 11],
        )
    )
    # per-rank 上传队列深度：max 为该拓扑各 rank 的峰值，用来判断 p99 抬升是否来自队列满。
    queue_rows = []
    for rec in records:
        ranks = rec.get("per_rank") or []
        queue_rows.append(
            [
                rec["topology"],
                rec["ranks"],
                max((item["max_buffered_bytes"] for item in ranks), default=0),
                max((item["max_pending_records"] for item in ranks), default=0),
                max((item["uploaded_records"] for item in ranks), default=0),
                sum(1 for item in ranks if item["paused"]),
            ]
        )
    out.append("")
    out.append(
        H.render_table(
            ["topology", "ranks", "max buf(B)", "max pending", "uploaded max", "paused ranks"],
            queue_rows,
            widths=[14, 7, 13, 13, 14, 13],
        )
    )
    return "\n".join(out)


# ===========================================================================
# CLI
# ===========================================================================


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="SwanLab L3 multi-process benchmark (shared experiment)")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--rank", type=int, default=0, help=argparse.SUPPRESS)
    parser.add_argument("--detach", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--barrier-file", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--ranks", type=int, default=DEFAULT_RANKS)
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--keys", type=int, default=DEFAULT_KEYS, help="每步每类指标数（共享/独立各一份）")
    parser.add_argument("--sleep", type=float, default=0.0, help="每步 sleep 秒数；0.2 贴近真实训练")
    parser.add_argument("--stagger", type=float, default=0.15, help="rank 拉起错峰间隔秒数（仅作用于 init 阶段）")
    parser.add_argument("--topology", choices=sorted(TOPOLOGIES) + ["all"], default="all")
    parser.add_argument("--record-batch", type=int, default=10_000, help=argparse.SUPPRESS)
    parser.add_argument("--record-interval", type=float, default=1.5, help=argparse.SUPPRESS)
    parser.add_argument("--run-id", default=None, help="共享实验 id，默认自动生成")
    parser.add_argument("--project", default="bench-project")
    parser.add_argument("--experiment", default="bench-mp")
    parser.add_argument("--latency-ms", type=int, default=0)
    parser.add_argument("--repeats", type=int, default=1, help="每个拓扑正式重复次数，取墙钟中位数")
    parser.add_argument("--warmup", type=int, default=0, help="每个拓扑正式计时前丢弃的预热轮数")
    parser.add_argument("--interpreter", default=None)
    parser.add_argument(
        "--core-binary",
        default=None,
        help="swanlab-core 路径；none 表示不注入 SWANLAB_CORE_BINARY（用被测包自带二进制）",
    )
    parser.add_argument("--expect-version", default=None, help="校验子进程 swanlab.__version__")
    parser.add_argument("--expect-path", default=None, help="校验子进程 swanlab.__file__ 位于该目录下")
    parser.add_argument("--output-dir", default=None, help="结果 JSON 落盘目录")
    parser.add_argument("--timeout", type=float, default=3600.0)
    parser.add_argument("--keep", action="store_true")
    parser.add_argument("--json", default=None)
    args = parser.parse_args(argv)
    args.run_id = args.run_id or f"bench-mp-{int(time.time())}"
    return args


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    if args.worker:
        run_worker(args)
        return 0

    interpreter = args.interpreter or sys.executable
    topologies = sorted(TOPOLOGIES) if args.topology == "all" else (args.topology,)
    workdir = Path(tempfile.mkdtemp(prefix="swanlab-bench-mp-"))
    print(
        f"  SwanLab L3 multi-process benchmark  ranks={args.ranks} steps={args.steps} "
        f"keys={args.keys} sleep={args.sleep} run_id={args.run_id}"
    )
    print(f"  topologies={','.join(topologies)}  workdir={workdir}")
    print(f"  interpreter={interpreter}  core_binary={args.core_binary or '(repo default)'}")

    environment = H.environment_info(core_binary=H.resolve_core_binary(args.core_binary))
    probe = H.probe_runtime(interpreter, args.expect_version, args.expect_path)
    environment["runtime_probe"] = probe
    print(
        f"  自检：ver={probe['swanlab_version']} py={probe['python_version']} "
        f"grpc={probe['grpc_installed']} path={probe['swanlab_file']}"
    )
    records: List[Dict[str, Any]] = []
    try:
        for topology in topologies:
            runs: List[Dict[str, Any]] = []
            for index in range(max(0, int(args.warmup))):
                print(f"  ... topology={topology} warmup={index + 1}/{args.warmup}（不计入结果）", flush=True)
                run_case(args, topology, workdir, interpreter)
            for index in range(max(1, args.repeats)):
                print(f"  ... topology={topology} repeat={index + 1}/{args.repeats}", flush=True)
                runs.append(run_case(args, topology, workdir, interpreter))
            best = pick_best(runs)
            best["all_wall_s"] = [rec["wall_s"] for rec in runs]
            best["spread_pct"] = _spread([rec["wall_s"] for rec in runs])
            records.append(best)
    finally:
        if not args.keep:
            shutil.rmtree(workdir, ignore_errors=True)

    print()
    print(render(records))
    print()
    for rec in records:
        failed = [c for c in rec["checks"] if not c["ok"]]
        if failed:
            print(f"  ✗ {rec['topology']}: {len(failed)}/{len(rec['checks'])} 项校验未通过")
            for item in failed:
                print(f"    - {item['name']}: {item['detail']}")
        else:
            print(f"  ✓ {rec['topology']}: 校验全部通过（{len(rec['checks'])} 项）")

    payload = {"env": environment, "args": vars(args), "records": records}
    name = args.json or f"mp-{args.ranks}rank-sleep{args.sleep}"
    path = H.write_result(payload, name, output_dir=args.output_dir)
    print(f"\n  结果已写入 {path}")
    return 0 if all(rec["ok"] for rec in records) else 1


if __name__ == "__main__":
    sys.exit(main())
