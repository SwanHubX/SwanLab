"""
@author: nexisato
@file: common.py
@description: bench 公共工具：分位统计、进程查找、内存/CPU 采样、子进程环境、结果落盘。

约束：
  - 只用标准库，不引入 psutil 等依赖；
  - 不修改生产代码，只用现成入口：helper.get_core_impl() 判断实际使用的 core，
    /tmp/swanlab-core-*/core.port 定位 Go 进程，run._core.get_operation_stats() 读上传状态；
  - 路径以仓库根为基准，脚本可在任意 cwd 下运行。
"""

from __future__ import annotations

import ctypes
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

__all__ = [
    "API_KEY",
    "REPO_ROOT",
    "RESULTS_DIR",
    "BENCH_ROOT",
    "MOCK_SCRIPT",
    "CORE_BINARY",
    "Check",
    "Checks",
    "MockCloud",
    "Sampler",
    "backend_kind",
    "build_child_env",
    "core_pids",
    "environment_info",
    "resolve_core_binary",
    "runtime_env_info",
    "probe_runtime",
    "process_memory",
    "file_sha256",
    "latency_stats",
    "parse_ps_time",
    "read_port_file_pid",
    "percentile",
    "cleanup_stale_cores",
    "runtime_dir_for_pid",
    "stderr_for_pid",
    "write_result",
    "render_table",
    "scan_local_records",
    "isolation_problems",
    "StatsProbe",
]

BENCH_ROOT = Path(__file__).resolve().parent
REPO_ROOT = BENCH_ROOT.parents[1]
MOCK_SCRIPT = BENCH_ROOT / "mock_cloud" / "server.py"
RESULTS_DIR = BENCH_ROOT / "results"
CORE_BINARY = REPO_ROOT / "swanlab" / "bin" / "swanlab-core"

# Mock Cloud 与测试子进程共用的假凭证；仅在本机回环地址上生效。
API_KEY = "bench-local-api-key"

# 子进程向父进程汇报阶段边界的前缀，父进程据此切分内存采样窗口。
PHASE_MARK = "##PHASE## "
RESULT_MARK = "##BENCH_JSON## "

# --- 子进程环境：阻断所有指向真实后端的配置 ---


def resolve_core_binary(value: Optional[str]) -> Optional[Path]:
    """把 ``--core-binary`` 的取值解析为路径。

    ``None``（未传参）回退到仓库内 ``swanlab/bin/swanlab-core``；``none`` 表示不注入
    ``SWANLAB_CORE_BINARY``，让被测包使用自带二进制（对比 PyPI 上发布的旧版本时必须这样，
    否则旧客户端会拿到新版 Go core 而因通信协议不同直接失败）。
    """
    if value is None:
        return CORE_BINARY
    text = str(value).strip()
    if not text or text.lower() == "none":
        return None
    return Path(text).expanduser().resolve()


def build_child_env(
    mock_url: str,
    root: Optional[Path] = None,
    cwd: Optional[Path] = None,
    core_impl: Optional[str] = None,
    extra: Optional[Dict[str, str]] = None,
    core_binary: Optional[Path] = CORE_BINARY,
) -> Dict[str, str]:
    """构造被测子进程的环境：只允许访问本机 mock，且与宿主凭证完全隔离。

    SWANLAB_ROOT 只覆盖用户级配置目录，cwd 下的 .swanlab/.netrc 需要把 cwd 指到
    临时目录才能隔离，两者都要设置。

    ``core_binary=None`` 时不设置 ``SWANLAB_CORE_BINARY``；同时清空 ``PYTHONPATH`` /
    ``PYTHONHOME``，避免当前仓库路径串进另一个虚拟环境的子进程。
    """
    env = {k: v for k, v in os.environ.items() if not k.startswith("SWANLAB_")}
    # 清空所有可能的外联通道
    for key in (
        "HTTP_PROXY",
        "HTTPS_PROXY",
        "ALL_PROXY",
        "http_proxy",
        "https_proxy",
        "all_proxy",
        "SWANLAB_WEBHOOK_URL",
        "SWANLAB_CONFIG_DIR",
        "SWANLAB_SECRETS_DIR",
        # 交叉虚拟环境运行：任何继承的 Python 路径注入都会让子进程导入错版本的 swanlab
        "PYTHONPATH",
        "PYTHONHOME",
        "PYTHONSTARTUP",
    ):
        env.pop(key, None)
    env.update(
        {
            "SWANLAB_API_HOST": mock_url,
            "SWANLAB_WEB_HOST": mock_url,
            "SWANLAB_API_KEY": API_KEY,
            "SWANLAB_ON_ONLINE_ERROR": "raise",
            "SWANLAB_ROOT": str(root or (BENCH_ROOT / ".tmp-root")),
            "NO_PROXY": "127.0.0.1,localhost",
            "no_proxy": "127.0.0.1,localhost",
            # 关掉可能拖慢 init 的网络/代理探测
            "PYTHONUNBUFFERED": "1",
            "PYTHONNOUSERSITE": "1",
        }
    )
    if core_binary is not None:
        env["SWANLAB_CORE_BINARY"] = str(core_binary)
    if cwd is not None:
        env["PWD"] = str(cwd)
    if core_impl == "python":
        env["SWANLAB_REQUIRE"] = "core_python"
    elif core_impl == "go":
        env["SWANLAB_REQUIRE"] = "core"
    if extra:
        env.update(extra)
    return env


def isolation_problems() -> List[str]:
    """在子进程内回读解析后的配置，返回所有仍指向真实后端的项（空列表表示隔离成功）。"""
    from swanlab.sdk.internal.settings import Settings

    settings = Settings()
    violations: List[str] = []
    for name, value in (("api_host", settings.api_host), ("web_host", settings.web_host)):
        text = str(value or "")
        if "127.0.0.1" not in text and "localhost" not in text:
            violations.append(f"{name}={text!r} 未指向本机 mock")
    if settings.api_key != API_KEY:
        violations.append(f"api_key 未使用注入值（实际 {settings.api_key!r}）")
    if str(settings.on_online_error) != "raise":
        violations.append(f"on_online_error={settings.on_online_error!r}，失败时不会报错")
    return violations


def backend_kind() -> str:
    """在子进程内调用：返回实际生效的 core 实现（"go" / "python"）。"""
    from swanlab.sdk.internal.pkg import helper

    return helper.get_core_impl()


# --- 统计 ---------------------------------------------------------------------


def percentile(sorted_data: Sequence[float], pct: float) -> float:
    if not sorted_data:
        return 0.0
    idx = int(len(sorted_data) * pct / 100.0)
    return sorted_data[min(idx, len(sorted_data) - 1)]


def latency_stats(values: Sequence[float]) -> Dict[str, float]:
    """微秒延迟的均值与分位；空输入返回全 0。"""
    if not values:
        return {"mean": 0.0, "p50": 0.0, "p95": 0.0, "p99": 0.0}
    ordered = sorted(values)
    return {
        "mean": round(sum(ordered) / len(ordered), 2),
        "p50": round(percentile(ordered, 50), 2),
        "p95": round(percentile(ordered, 95), 2),
        "p99": round(percentile(ordered, 99), 2),
    }


# --- 进程发现 -----------------------------------------------------------------

_PS_TIME_RE = re.compile(r"^(?:(\d+)-)?(?:(\d+):)?(\d+):(\d+(?:\.\d+)?)$")


def parse_ps_time(text: str) -> float:
    """解析 ``ps -o time=`` 的 ``[[dd-]hh:]mm:ss[.cc]`` 为秒。"""
    match = _PS_TIME_RE.match(text.strip())
    if not match:
        return 0.0
    days, hours, minutes, seconds = match.groups()
    return int(days or 0) * 86400 + int(hours or 0) * 3600 + int(minutes or 0) * 60 + float(seconds)


def _run_ps(columns: str) -> List[List[str]]:
    """执行一次 ``ps``，返回按空白切分的行；失败返回空列表。"""
    try:
        out = subprocess.run(
            ["ps", "-axo", columns],
            capture_output=True,
            text=True,
            timeout=15,
        )
    except (OSError, subprocess.SubprocessError):
        return []
    rows: List[List[str]] = []
    for line in out.stdout.splitlines()[1:]:
        parts = line.split(None, 2)
        if len(parts) >= 2:
            rows.append(parts)
    return rows


def list_processes() -> List[Tuple[int, int, str]]:
    """返回 ``(pid, ppid, command)`` 三元组。"""
    procs: List[Tuple[int, int, str]] = []
    for row in _run_ps("pid=,ppid=,command="):
        try:
            pid, ppid = int(row[0]), int(row[1])
        except ValueError:
            continue
        command = row[2] if len(row) > 2 else ""
        procs.append((pid, ppid, command))
    return procs


def _runtime_dirs() -> List[Path]:
    root = Path("/tmp")
    if not root.is_dir():
        return []
    return sorted(p for p in root.glob("swanlab-core-*") if p.is_dir())


def read_port_file_pid(path: Path) -> Optional[int]:
    """解析 port-file 的 ``pid=`` 行；文件缺失或格式不完整返回 None。"""
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    for line in text.splitlines():
        if line.startswith("pid="):
            try:
                return int(line[4:])
            except ValueError:
                return None
    return None


def runtime_dir_for_pid(pid: int) -> Optional[Path]:
    """按 core pid 反查其 runtime 目录（内含 port-file 与 stderr）。"""
    for directory in _runtime_dirs():
        if read_port_file_pid(directory / "core.port") == pid:
            return directory
    return None


def stderr_for_pid(pid: int) -> str:
    """读取 core 的 stderr 末尾 8 KiB，用于判断本轮是否出错。"""
    directory = runtime_dir_for_pid(pid)
    if directory is None:
        return ""
    path = directory / "core.stderr.log"
    try:
        with path.open("rb") as handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            handle.seek(max(0, size - 8192))
            return handle.read().decode("utf-8", "replace")
    except OSError:
        return ""


def _ancestor_pids() -> set:
    """返回当前进程及其祖先进程 pid。

    ``core_pids`` 是模糊匹配命令行中的 ``swanlab-core``，如果调用方自己的命令行里
    带了这个路径（比如 ``--core-binary /path/swanlab/bin/swanlab-core``），会把测试
    进程本身当成 core 杀掉。这里显式排除自身与祖先进程。
    """
    excluded = {os.getpid()}
    pid = os.getppid()
    while pid and pid > 1:
        excluded.add(pid)
        try:
            out = subprocess.run(["ps", "-o", "ppid=", "-p", str(pid)], capture_output=True, text=True, timeout=5)
            pid = int(out.stdout.strip() or 0)
        except (OSError, ValueError, subprocess.SubprocessError):
            break
    return excluded


def core_pids(parent_pid: Optional[int] = None) -> List[int]:
    """返回存活的 swanlab-core 进程 pid；``parent_pid`` 非空时只返回其子进程。"""
    excluded = _ancestor_pids()
    found: List[int] = []
    for pid, ppid, command in list_processes():
        if pid in excluded:
            continue
        if "swanlab-core" not in command:
            continue
        if parent_pid is not None and ppid != parent_pid:
            continue
        found.append(pid)
    return found


def cleanup_stale_cores(timeout: float = 10.0) -> List[int]:
    """结束残留的 core 进程并清理独占模式的临时目录。

    detach=True 的 core 默认要空闲 30s 才退出，残留实例会带着上一轮的指标状态
    和内存继续服务，必须先清掉再开测。
    """
    pids = core_pids()
    for pid in pids:
        try:
            os.kill(pid, signal.SIGTERM)
        except OSError:
            pass
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if not core_pids():
            break
        time.sleep(0.1)
    for pid in core_pids():
        try:
            os.kill(pid, getattr(signal, "SIGKILL", signal.SIGTERM))
        except OSError:
            pass
    for directory in _runtime_dirs():
        if "-own-" in directory.name:
            shutil.rmtree(directory, ignore_errors=True)
    return pids


# --- Mock Cloud ---------------------------------------------------------------


class MockCloud:
    """压测专用 Mock Cloud 子进程。

    独立进程而非线程：既避免与 Python SDK 抢 GIL，也让它不出现在被测进程树的
    内存统计里（它的开销单独采样上报）。
    """

    def __init__(self, workdir: Path, latency_ms: int = 0) -> None:
        self.workdir = workdir
        self.latency_ms = latency_ms
        self.port_file = workdir / "mock.port"
        self.log_path = workdir / "mock.log"
        self.process: Optional[subprocess.Popen] = None
        self.port = 0
        self._log: Optional[Any] = None

    def __enter__(self) -> "MockCloud":
        self.workdir.mkdir(parents=True, exist_ok=True)
        self._log = self.log_path.open("w", encoding="utf-8")
        argv = [sys.executable, str(MOCK_SCRIPT), "--port", "0", "--port-file", str(self.port_file)]
        if self.latency_ms:
            argv.extend(["--latency-ms", str(self.latency_ms)])
        self.process = subprocess.Popen(
            argv,
            cwd=str(self.workdir),
            env={**os.environ, "PYTHONUNBUFFERED": "1"},
            stdout=self._log,
            stderr=subprocess.STDOUT,
        )
        self.port = self._wait_port()
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        if self.process is not None and self.process.poll() is None:
            self.process.terminate()
            try:
                self.process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self.process.kill()
                self.process.wait(timeout=5)
        if self._log is not None:
            self._log.close()

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self.port}"

    @property
    def pid(self) -> Optional[int]:
        return self.process.pid if self.process is not None else None

    def _wait_port(self, timeout: float = 20.0) -> int:
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            if self.process is not None and self.process.poll() is not None:
                raise RuntimeError(f"Mock Cloud 提前退出，日志见 {self.log_path}")
            if self.port_file.exists():
                text = self.port_file.read_text(encoding="utf-8").strip()
                if text:
                    return int(text)
            time.sleep(0.02)
        raise RuntimeError(f"Mock Cloud 端口文件未就绪：{self.port_file}")

    def stats(self) -> Dict[str, Any]:
        """拉取 mock 的计数快照（只含计数与体积，不含任何记录明细）。"""
        import urllib.request

        with urllib.request.urlopen(f"{self.url}/__mock/stats", timeout=30) as resp:
            return json.loads(resp.read().decode("utf-8"))


# --- 内存 / CPU 采样 -----------------------------------------------------------

Sample = Dict[str, Any]

_RUSAGE_INFO_V4 = 4


class _MachTimebaseInfo(ctypes.Structure):
    _fields_ = [("numer", ctypes.c_uint32), ("denom", ctypes.c_uint32)]


class _RUsageInfoV4(ctypes.Structure):
    """对应 macOS <sys/resource.h> 中的 ``struct rusage_info_v4``（共 36 个字段）。"""

    _fields_ = [
        ("ri_uuid", ctypes.c_uint8 * 16),
        ("ri_user_time", ctypes.c_uint64),
        ("ri_system_time", ctypes.c_uint64),
        ("ri_pkg_idle_wkups", ctypes.c_uint64),
        ("ri_interrupt_wkups", ctypes.c_uint64),
        ("ri_pageins", ctypes.c_uint64),
        ("ri_wired_size", ctypes.c_uint64),
        ("ri_resident_size", ctypes.c_uint64),
        ("ri_phys_footprint", ctypes.c_uint64),
        ("ri_proc_start_abstime", ctypes.c_uint64),
        ("ri_proc_exit_abstime", ctypes.c_uint64),
        ("ri_child_user_time", ctypes.c_uint64),
        ("ri_child_system_time", ctypes.c_uint64),
        ("ri_child_pkg_idle_wkups", ctypes.c_uint64),
        ("ri_child_interrupt_wkups", ctypes.c_uint64),
        ("ri_child_pageins", ctypes.c_uint64),
        ("ri_child_elapsed_abstime", ctypes.c_uint64),
        ("ri_diskio_bytesread", ctypes.c_uint64),
        ("ri_diskio_byteswritten", ctypes.c_uint64),
        ("ri_cpu_time_qos_default", ctypes.c_uint64),
        ("ri_cpu_time_qos_maintenance", ctypes.c_uint64),
        ("ri_cpu_time_qos_background", ctypes.c_uint64),
        ("ri_cpu_time_qos_utility", ctypes.c_uint64),
        ("ri_cpu_time_qos_legacy", ctypes.c_uint64),
        ("ri_cpu_time_qos_user_initiated", ctypes.c_uint64),
        ("ri_cpu_time_qos_user_interactive", ctypes.c_uint64),
        ("ri_billed_system_time", ctypes.c_uint64),
        ("ri_serviced_system_time", ctypes.c_uint64),
        ("ri_logical_writes", ctypes.c_uint64),
        ("ri_lifetime_max_phys_footprint", ctypes.c_uint64),
        ("ri_instructions", ctypes.c_uint64),
        ("ri_cycles", ctypes.c_uint64),
        ("ri_billed_energy", ctypes.c_uint64),
        ("ri_serviced_energy", ctypes.c_uint64),
        ("ri_interval_max_phys_footprint", ctypes.c_uint64),
        ("ri_runnable_time", ctypes.c_uint64),
    ]


def _init_darwin_sampler() -> Optional[Tuple[Any, int, int]]:
    if sys.platform != "darwin":
        return None
    try:
        lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
        proc_pid_rusage = lib.proc_pid_rusage
        proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(_RUsageInfoV4)]
        proc_pid_rusage.restype = ctypes.c_int

        mach_timebase_info = lib.mach_timebase_info
        mach_timebase_info.argtypes = [ctypes.POINTER(_MachTimebaseInfo)]
        mach_timebase_info.restype = ctypes.c_int

        tb = _MachTimebaseInfo()
        if mach_timebase_info(ctypes.byref(tb)) != 0 or tb.denom == 0:
            return None
        return proc_pid_rusage, int(tb.numer), int(tb.denom)
    except (OSError, AttributeError):
        return None


_DARWIN_SAMPLER = _init_darwin_sampler()


def _darwin_sample_pid(pid: int) -> Optional[Tuple[int, int, float]]:
    """通过 macOS ``proc_pid_rusage`` 采样单进程；已退出时静默返回 None。"""
    if _DARWIN_SAMPLER is None:
        return None
    proc_pid_rusage, numer, denom = _DARWIN_SAMPLER
    info = _RUsageInfoV4()
    if proc_pid_rusage(int(pid), _RUSAGE_INFO_V4, ctypes.byref(info)) != 0:
        return None
    # Apple Silicon 上 ri_user_time / ri_system_time 为 Mach ticks，需按 timebase 换算成秒。
    cpu_ns = (int(info.ri_user_time) + int(info.ri_system_time)) * numer / denom
    return int(info.ri_resident_size), int(info.ri_phys_footprint), cpu_ns / 1e9


class Sampler(threading.Thread):
    """按固定间隔采集一组 pid 的常驻内存、物理占用与累计 CPU 时间。

    macOS 上优先调用 ``proc_pid_rusage`` 获取精确的 Mach timebase CPU 时间、
    ``ri_resident_size`` 与不含共享代码页重复计费的 ``ri_phys_footprint``；
    其余平台回退到 ``ps -o pid=,rss=,time=``。
    """

    def __init__(self, pids_fn: Callable[[], Iterable[int]], interval: float = 0.05) -> None:
        super().__init__(daemon=True, name="bench-sampler")
        self._pids_fn = pids_fn
        self._interval = interval
        self._halt = threading.Event()
        self._lock = threading.Lock()
        self.has_phys_footprint = _DARWIN_SAMPLER is not None
        self.samples: List[Sample] = []

    def run(self) -> None:
        while not self._halt.is_set():
            self.capture()
            self._halt.wait(self._interval)

    def stop(self) -> None:
        self._halt.set()
        self.join(timeout=5)
        self.capture()

    def capture(self) -> float:
        """立即执行一次采样并追加到样本序列，返回本次采样时间戳。"""
        pids = sorted({int(p) for p in self._pids_fn() if p})
        sample = self._sample(pids)
        with self._lock:
            self.samples.append(sample)
        return float(sample["t"])

    @staticmethod
    def _sample(pids: List[int]) -> Sample:
        started = time.monotonic()
        rss: Dict[int, int] = {}
        phys: Dict[int, int] = {}
        cpu: Dict[int, float] = {}
        if pids:
            if _DARWIN_SAMPLER is not None:
                for pid in pids:
                    sampled = _darwin_sample_pid(pid)
                    if sampled is not None:
                        pid_rss, pid_phys, pid_cpu = sampled
                        rss[pid] = pid_rss
                        phys[pid] = pid_phys
                        cpu[pid] = pid_cpu
            else:
                try:
                    out = subprocess.run(
                        ["ps", "-o", "pid=,rss=,time=", "-p", ",".join(str(p) for p in pids)],
                        capture_output=True,
                        text=True,
                        timeout=10,
                    )
                    for line in out.stdout.splitlines():
                        parts = line.split()
                        if len(parts) < 3:
                            continue
                        try:
                            pid = int(parts[0])
                        except ValueError:
                            continue
                        rss[pid] = int(parts[1]) * 1024
                        cpu[pid] = parse_ps_time(parts[2])
                except (OSError, subprocess.SubprocessError):
                    pass
        return {"t": started, "rss": rss, "phys": phys, "cpu": cpu}

    # -- 查询辅助 --------------------------------------------------------------

    def _peak_metric(self, metric: str, pids: Sequence[int], start: float = 0.0, end: float = 1e18) -> int:
        with self._lock:
            samples = list(self.samples)
        peak = 0
        for sample in samples:
            if not (start <= sample["t"] <= end):
                continue
            bucket = sample.get(metric) or {}
            peak = max(peak, sum(bucket.get(pid, 0) for pid in pids))
        return peak

    def peak_rss(self, pids: Sequence[int], start: float = 0.0, end: float = 1e18) -> int:
        return self._peak_metric("rss", pids, start=start, end=end)

    def peak_phys(self, pids: Sequence[int], start: float = 0.0, end: float = 1e18) -> int:
        return self._peak_metric("phys", pids, start=start, end=end)

    def cpu_seconds(self, pids: Sequence[int], start: float = 0.0, end: float = 1e18) -> float:
        """各 pid 在 ``[start, end]`` 窗口内的累计 CPU 时间之和；进程退出后保留末次最大值。"""
        with self._lock:
            samples = list(self.samples)
        if start <= 0.0 and end >= 1e17:
            totals: Dict[int, float] = {}
            for sample in samples:
                for pid in pids:
                    value = sample["cpu"].get(pid)
                    if value is not None:
                        totals[pid] = max(totals.get(pid, 0.0), value)
            return sum(totals.values())

        bases: Dict[int, float] = {}
        peaks: Dict[int, float] = {}
        for sample in samples:
            t = sample["t"]
            if t > end:
                continue
            for pid in pids:
                value = sample["cpu"].get(pid)
                if value is None:
                    continue
                if t <= start:
                    bases[pid] = max(bases.get(pid, 0.0), value)
                peaks[pid] = max(peaks.get(pid, 0.0), value)
        return sum(max(0.0, peaks.get(pid, 0.0) - bases.get(pid, 0.0)) for pid in pids)


# --- 校验与报告 ---------------------------------------------------------------


class Check:
    """一条校验结果。"""

    def __init__(self, name: str, ok: bool, detail: str = "") -> None:
        self.name = name
        self.ok = ok
        self.detail = detail

    def __repr__(self) -> str:  # pragma: no cover - 调试输出
        return f"Check({self.name!r}, ok={self.ok}, detail={self.detail!r})"


class Checks:
    def __init__(self) -> None:
        self.items: List[Check] = []

    def add(self, name: str, ok: bool, detail: str = "") -> None:
        self.items.append(Check(name, ok, detail))

    def equal(self, name: str, actual: Any, expected: Any) -> None:
        self.add(name, actual == expected, f"期望 {expected!r}，实际 {actual!r}")

    def ok(self) -> bool:
        return all(item.ok for item in self.items)

    def failures(self) -> List[Check]:
        return [item for item in self.items if not item.ok]


def file_sha256(path: Optional[Path]) -> str:
    """返回文件的 SHA256；路径为空或不可读时返回空串。"""
    if not path:
        return ""
    import hashlib

    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return ""


def runtime_env_info(run: Any = None, core_binary: Optional[Path] = None) -> Dict[str, Any]:
    """子进程内回读真实运行环境，用来证伪「装错版本/回退 Python core」这类假数据。"""
    import importlib.util

    import swanlab

    module_path = Path(swanlab.__file__).resolve()
    env_binary = os.environ.get("SWANLAB_CORE_BINARY", "").strip()
    binary: Optional[Path] = Path(env_binary) if env_binary else None
    if binary is None:
        # 未注入环境变量时，以被测包自己的定位结果为准（包内自带二进制）。
        # 不能用父进程传入的仓库路径：跨环境运行时那个二进制属于另一个版本。
        try:
            from swanlab.sdk.internal.core_go.runtime import locate_core_binary

            binary = Path(locate_core_binary()).resolve()
        except Exception:  # noqa: BLE001 - 纯 Python core 或二进制缺失都到这里
            binary = Path(core_binary).resolve() if core_binary else None
    return {
        "swanlab_version": getattr(swanlab, "__version__", ""),
        "swanlab_file": str(module_path),
        "swanlab_package_dir": str(module_path.parent),
        "python_version": sys.version.split()[0],
        "python_executable": sys.executable,
        "grpc_installed": importlib.util.find_spec("grpc") is not None,
        "core_impl": backend_kind(),
        "core_class": type(run._core).__name__ if run is not None and hasattr(run, "_core") else "",
        "core_binary_env": env_binary,
        "core_binary_path": str(binary) if binary else "",
        "core_binary_sha256": file_sha256(binary),
    }


def probe_runtime(
    interpreter: str,
    expect_version: Optional[str] = None,
    expect_path: Optional[str] = None,
) -> Dict[str, Any]:
    """父进程在正式计时前用目标解释器做一次极短自检，避免整轮跑在错版本上。

    只打印一个 JSON 行，不触发 swanlab.init()。
    """
    code = (
        "import importlib.util, json, pathlib, sys, swanlab\n"
        "print(json.dumps({\n"
        "  'swanlab_version': getattr(swanlab, '__version__', ''),\n"
        "  'swanlab_file': str(pathlib.Path(swanlab.__file__).resolve()),\n"
        "  'python_version': sys.version.split()[0],\n"
        "  'python_executable': sys.executable,\n"
        "  'grpc_installed': importlib.util.find_spec('grpc') is not None,\n"
        "}))\n"
    )
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP")}
    env["PYTHONNOUSERSITE"] = "1"
    out = subprocess.run(
        [interpreter, "-c", code],
        cwd=tempfile.gettempdir(),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    info: Dict[str, Any] = {}
    for line in out.stdout.splitlines():
        line = line.strip()
        if line.startswith("{"):
            info = json.loads(line)
    if not info:
        raise RuntimeError(f"解释器自检失败：{interpreter}\nstdout={out.stdout[-2000:]}\nstderr={out.stderr[-2000:]}")
    problems: List[str] = []
    if expect_version and info.get("swanlab_version") != expect_version:
        problems.append(f"swanlab.__version__={info.get('swanlab_version')!r} 期望 {expect_version!r}")
    if expect_path:
        target = str(Path(expect_path).expanduser().resolve())
        actual = str(info.get("swanlab_file") or "")
        if not actual.startswith(target):
            problems.append(f"swanlab.__file__={actual!r} 不在 {target!r} 下")
    if problems:
        raise RuntimeError(f"解释器自检不通过（{interpreter}）：" + "；".join(problems))
    return info


def process_memory(pid: Optional[int] = None) -> Dict[str, int]:
    """采样单个进程当前的 RSS 与真实物理内存（macOS ``phys_footprint``）。"""
    target = int(pid or os.getpid())
    sampled = _darwin_sample_pid(target)
    if sampled is not None:
        return {"rss": int(sampled[0]), "phys": int(sampled[1])}
    try:
        out = subprocess.run(
            ["ps", "-o", "rss=", "-p", str(target)],
            capture_output=True,
            text=True,
            timeout=10,
        )
        return {"rss": int(out.stdout.strip() or 0) * 1024, "phys": 0}
    except (OSError, ValueError, subprocess.SubprocessError):
        return {"rss": 0, "phys": 0}


def environment_info(core_binary: Optional[Path] = CORE_BINARY) -> Dict[str, Any]:
    """收集解释跨天、跨机差异所需的环境信息。"""
    import platform

    def _git(*args: str) -> str:
        try:
            return subprocess.run(
                ["git", *args], cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=15
            ).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            return ""

    binary = Path(core_binary) if core_binary else None

    return {
        "git_sha": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain")),
        "core_binary": str(binary) if binary else "(package default)",
        "core_binary_sha256": file_sha256(binary),
        "machine": platform.machine(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "cpu_count": os.cpu_count(),
        "GOGC": os.environ.get("GOGC", ""),
        "GOMEMLIMIT": os.environ.get("GOMEMLIMIT", ""),
    }


def write_result(payload: Dict[str, Any], name: str, output_dir: Optional[str] = None) -> Path:
    """落盘结果；``output_dir`` 非空时直接写入该目录，便于按对比组隔离归档。"""
    directory = Path(output_dir).expanduser().resolve() if output_dir else RESULTS_DIR
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{name}.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    if directory == RESULTS_DIR:
        latest = RESULTS_DIR / "latest.json"
        latest.write_text(path.read_text(encoding="utf-8"), encoding="utf-8")
    return path


def render_table(headers: Sequence[str], rows: Sequence[Sequence[Any]], widths: Optional[Sequence[int]] = None) -> str:
    """左对齐制表；首列为标签列。"""
    cols = widths or [max(len(str(headers[i])), *(len(str(r[i])) for r in rows)) + 2 for i in range(len(headers))]
    lines = ["  " + "".join(str(headers[i]).ljust(cols[i]) for i in range(len(headers)))]
    lines.append("  " + "-" * (sum(cols) + 2))
    for row in rows:
        lines.append("  " + "".join(str(row[i]).ljust(cols[i]) for i in range(len(headers))))
    return "\n".join(lines)


# --- 子进程内的采集与回读 -----------------------------------------------------


def scan_local_records(run_dir: Path) -> Dict[str, int]:
    """回读 run-*.swanlab，按 record 类型计数。"""
    from swanlab.proto.swanlab.record.v1 import record_pb2
    from swanlab.sdk.internal.core_python.store import DataStoreReader

    counts: Dict[str, int] = {}
    for path in sorted(Path(run_dir).glob("run-*.swanlab")):
        reader = DataStoreReader()
        reader.open(path)
        try:
            for raw in reader:
                record = record_pb2.Record()
                record.ParseFromString(raw)
                kind = record.WhichOneof("record_type") or "unknown"
                counts[kind] = counts.get(kind, 0) + 1
        finally:
            reader.close()
    return counts


class StatsProbe(threading.Thread):
    """周期性读取 core 的 OperationStats（在子进程内运行，因为需要 Run 对象）。

    间隔 0.2s 而不是 1s：大场景运行时间只有几十秒，1s 会漏掉 finish 阶段的峰值，
    而单次调用只是一次本地 gRPC。
    """

    def __init__(self, run: Any, interval: float = 0.2) -> None:
        super().__init__(daemon=True, name="bench-stats")
        self._run = run
        self._interval = interval
        self._halt = threading.Event()
        self.samples: List[Dict[str, Any]] = []
        self.errors: List[str] = []

    def run(self) -> None:
        while not self._halt.is_set():
            self._poll()
            self._halt.wait(self._interval)

    def _poll(self) -> None:
        try:
            response = self._run._core.get_operation_stats()
        except Exception as exc:  # noqa: BLE001 - 采样失败不应影响被测链路
            self.errors.append(f"{type(exc).__name__}: {exc}")
            return
        if not response.success or not response.HasField("stats"):
            return
        stats = response.stats
        upload = stats.upload
        self.samples.append(
            {
                "paused": bool(upload.paused),
                "buffered_bytes": int(upload.buffered_bytes),
                "pending_records": int(upload.pending_records),
                "uploaded_records": int(stats.uploaded_records),
                "state": int(stats.state),
            }
        )

    def stop(self) -> None:
        self._halt.set()
        self.join(timeout=5)

    def summary(self) -> Dict[str, Any]:
        return {
            "paused_seen": any(sample["paused"] for sample in self.samples),
            "max_buffered_bytes": max((s["buffered_bytes"] for s in self.samples), default=0),
            "max_pending_records": max((s["pending_records"] for s in self.samples), default=0),
            "max_uploaded_records": max((s["uploaded_records"] for s in self.samples), default=0),
            "samples": len(self.samples),
            "errors": self.errors[:5],
        }
