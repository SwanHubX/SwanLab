"""
@author: mx
@file: checks.py
@time: 2026/12/7 13:10
@description: swanlab verify 的各项检查：鉴权、服务健康、探针实验写入、回读比对、对象存储与网关
"""

import csv
import io
import shutil
import tempfile
import threading
import time
from datetime import datetime
from functools import partial
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Optional, Tuple, TypeVar
from urllib.parse import urlsplit

import requests

import swanlab
from swanlab import sdk
from swanlab.api.helper import (
    build_export_payload,
    build_histogram_payload,
    build_media_payload,
    build_scalar_payload,
)
from swanlab.exceptions import ApiError, AuthenticationError
from swanlab.sdk.internal.run.fmt import flatten_dict
from swanlab.sdk.internal.settings import Settings, resolve_hosts
from swanlab.utils.experiment import generate_id
from swanlab.utils.time import parse_resp_timestamp_s

from .types import CheckResult, CheckSeverity, CheckStatus, VerifyContext

if TYPE_CHECKING:
    from swanlab.sdk.internal.pkg.client import Client

T = TypeVar("T")
# 各检查函数用它构造自身的检查结果：id、名称与级别固定，状态与说明由检查过程决定
Done = Callable[..., CheckResult]

# 探针实验按 step 依次写入的标量，嵌套字典经 SDK 展平后得到 verify/val1 这类指标 key
SCALAR_LOGS: List[Dict[str, Any]] = [
    {"loss": 0.9, "verify": {"val1": 1.0, "val2": 2.0}},
    {"loss": 0.5, "verify": {"val1": 1.5, "val2": 2.5}},
    {"loss": 0.1, "verify": {"val1": 2.0, "val2": 3.0}},
]
# 回读时逐点比对的期望序列：指标 key → 各 step 的取值
EXPECTED_SCALARS: Dict[str, List[float]] = {
    key: [flatten_dict(logs)[key] for logs in SCALAR_LOGS] for key in flatten_dict(SCALAR_LOGS[0])
}
# 探针实验在 step 0 写入的媒体：指标 key → (媒体类型, 文件内容模板)
MEDIA_PROBES = {
    "verify_text": (swanlab.Text, "swanlab-verify-text:{token}"),
    "verify_html": (swanlab.Html, "<p>swanlab-verify-html:{token}</p>"),
}
HISTOGRAM_KEY = "verify_histogram"
LOG_LINE = "[swanlab-verify] token={token}"
# 结束探针实验时等待上传完成的时间上限，单位为秒
WRITE_TIMEOUT = 60
# 探针实验的元数据没有读到时，依赖项目与实验 ID 的检查都无法进行
METADATA_UNREADABLE = "probe experiment metadata was not readable"


def check_id(check: Callable) -> str:
    """检查项的 id 取自函数名：check_storage_cors 对应 storage_cors。"""
    return check.__name__.removeprefix("check_")


def _done(check: Callable, name: str, severity: CheckSeverity) -> Done:
    return partial(CheckResult, check_id(check), name, severity=severity)


def poll(fetch: Callable[[], T], ready: Callable[[T], bool], timeout: float, interval: float) -> T:
    """重复请求直到 ready 返回 True，返回最后一次拿到的数据；超时后返回的同样是最后一次的数据，由调用方判定缺了什么。

    首次等待 0.5 秒，之后每轮等待 interval 秒。fetch 抛出的异常原样向上传递，HTTP 5xx 与网络错误因此不会被轮询掩盖。
    """
    deadline = time.monotonic() + timeout
    wait = min(interval, 0.5)
    while True:
        data = fetch()
        if ready(data) or time.monotonic() >= deadline:
            return data
        time.sleep(wait)
        wait = interval


def _require_client(ctx: VerifyContext) -> "Client":
    assert ctx.client is not None, "verify checks require an authenticated client"
    return ctx.client


def _get(ctx: VerifyContext, url: str, params: Optional[Dict[str, Any]] = None) -> Any:
    """回读请求统一关闭重试与错误日志，HTTP 5xx 以异常形式直接交给检查项归因；House 查询不到数据时返回 204，这里统一返回 None。"""
    resp = _require_client(ctx).get(url, params=params, retries=0, log_error=False)
    return None if resp.raw.status_code == 204 else resp.data


def _post(ctx: VerifyContext, url: str, data: Dict[str, Any]) -> Any:
    resp = _require_client(ctx).post(url, data=data, retries=0, log_error=False)
    return None if resp.raw.status_code == 204 else resp.data


def _status_of(exc: Optional[BaseException]) -> Optional[int]:
    """取出异常携带的 HTTP 状态码，没有响应对象的异常返回 None。"""
    return getattr(getattr(exc, "response", None), "status_code", None)


def _is_legacy_not_found(exc: BaseException) -> bool:
    """判断一次 404 是否由旧版本的指标服务返回。

    旧版本的指标服务对不存在的接口返回固定正文 404 page not found。
    网关找不到指标服务时会把请求转给其他服务，这些服务返回的 404 说明请求没有到达指标服务，不能据此认为后端是旧版本。
    """
    response = getattr(exc, "response", None)
    return _status_of(exc) == 404 and getattr(response, "text", "").strip() == "404 page not found"


def _describe(exc: Optional[BaseException]) -> str:
    """HTTP 错误给出状态码，网络错误给出异常类型，其余异常给出类型与信息。"""
    status = _status_of(exc)
    if status is not None:
        return f"HTTP {status}"
    if isinstance(exc, requests.RequestException):
        return type(exc).__name__
    return f"{type(exc).__name__}: {exc}"


def _http_failure(done: Done, exc: Exception, hint: str) -> CheckResult:
    """把请求异常转换成当前检查项的失败结果。"""
    return done(CheckStatus.FAIL, detail=_describe(exc), hint=hint)


def _presigned(ctx: VerifyContext, url: str, data: Dict[str, Any]) -> List[str]:
    """向签名服务换取对象存储的预签名下载地址，地址数量与请求的文件数量不一致时视为异常响应。"""
    resp = _post(ctx, url, data)
    urls = resp.get("urls") if isinstance(resp, dict) else None
    if not isinstance(urls, list) or len(urls) != len(data["paths"]):
        raise ValueError("the count of presigned urls does not match the requested files")
    return [str(item) for item in urls]


def _download(url: str) -> str:
    """用不带 Cookie 的独立会话下载对象存储文件并返回正文，非 2xx 与网络错误以异常形式抛出。"""
    with sdk.pkg.client.session.create(timeout=30, default_retry=0) as storage:
        response = storage.get(url, log_error=False)
    response.encoding = "utf-8"
    return response.text


def _origin(url: str) -> Tuple[str, str, int]:
    """浏览器判定同源所依据的三元组：协议、主机与端口，缺省端口按协议补齐。"""
    parts = urlsplit(url)
    return (
        parts.scheme.lower(),
        (parts.hostname or "").lower(),
        parts.port or {"http": 80, "https": 443}.get(parts.scheme, 0),
    )


def _run_location(run_path: str) -> Tuple[str, str, str]:
    """从云端实验路径中取出用户名、项目名与实验 ID。"""
    parts = PurePosixPath("/" + run_path.lstrip("/@")).parts
    return parts[-3], parts[-2], parts[-1]


# ----------------------------------
# 鉴权与服务状态
# ----------------------------------


def check_auth(ctx: VerifyContext, local: bool) -> CheckResult:
    """读取本地保存的凭证并完成一次严格鉴权，产出的 Client 供后续检查复用。"""
    done = _done(check_auth, "Auth & Connectivity", CheckSeverity.FATAL)
    ctx.login_command = "swanlab login --local" if local else "swanlab login"
    nrc_path = sdk.cmd_utils.get_nrc_path(save="local" if local else "root")
    try:
        credentials = sdk.pkg.nrc.read(nrc_path) if nrc_path.exists() else None
    except OSError as e:
        return done(CheckStatus.FAIL, detail=str(e))
    if credentials is None:
        return done(CheckStatus.FAIL, detail=f"You are not logged in. Use `{ctx.login_command}` to login.")
    api_key, ctx.api_host, ctx.web_host = credentials
    try:
        # 鉴权期间的 SDK 日志降级为 debug，终端只保留当前检查项给出的归因
        ctx.client = sdk.pkg.client.Client(api_key=api_key, base_url=ctx.api_host, quiet_transient=True)
    except AuthenticationError as e:
        status = _status_of(e.__cause__)
        if status in (401, 403):
            detail = f"HTTP {status}"
            hint = f"The API key is invalid or has expired. Run `{ctx.login_command} --relogin` to sign in again."
        elif status is not None:
            detail = f"HTTP {status}"
            hint = "The gateway or authentication service responded abnormally."
        elif isinstance(e.__cause__, (requests.ConnectionError, requests.Timeout)):
            detail = _describe(e.__cause__)
            hint = (
                "Check that the api host is correct, then check DNS resolution, the TLS certificate "
                "and network connectivity."
            )
        else:
            detail = _describe(e.__cause__)
            hint = "The gateway or authentication service returned a response that cannot be recognized."
        return done(CheckStatus.FAIL, detail=detail, hint=hint)
    ctx.username = ctx.client.username
    ctx.is_cloud = (
        resolve_hosts(api_host=ctx.api_host, web_host=ctx.web_host)[0] == Settings.model_fields["api_host"].default
    )
    return done(CheckStatus.PASS, detail=f"OK ({ctx.username})")


def check_metrics_health(ctx: VerifyContext) -> CheckResult:
    """写入实验之前先探活指标服务：3 秒超时且不重试，旧版本后端没有这个接口时跳过。"""
    done = _done(check_metrics_health, "Metrics Service Health", CheckSeverity.ADVISORY)
    hint = "The metrics service health check failed. Check the server side before writing experiments."
    try:
        with sdk.pkg.client.session.create(timeout=3, default_retry=0) as session:
            status: int = session.get(f"{ctx.api_host}/api/house/health", log_error=False).status_code
    except ApiError as e:
        if _is_legacy_not_found(e):
            return done(CheckStatus.SKIP, detail="HTTP 404, not supported by this server")
        return done(CheckStatus.WARN, detail=f"HTTP {_status_of(e)}", hint=hint)
    except requests.RequestException as e:
        return done(CheckStatus.WARN, detail=_describe(e), hint=hint)
    if 200 <= status < 300:
        return done(CheckStatus.PASS, detail="OK")
    return done(CheckStatus.WARN, detail=f"HTTP {status}", hint=hint)


def check_self_hosted_info(ctx: VerifyContext) -> CheckResult:
    """查询私有化 License 状态，公有云与不提供这个接口的后端跳过。"""
    done = _done(check_self_hosted_info, "Self-Hosted License", CheckSeverity.ADVISORY)
    if ctx.is_cloud:
        return done(CheckStatus.SKIP, detail="not applicable to SwanLab Cloud")
    try:
        info = _get(ctx, "/self_hosted/info")
    except (ApiError, requests.RequestException) as e:
        if _status_of(e) in (403, 404):
            return done(CheckStatus.SKIP, detail=f"HTTP {_status_of(e)}, not supported by this server")
        return done(
            CheckStatus.WARN,
            detail=_describe(e),
            hint="The self-hosted license status could not be read. Check the server side.",
        )
    info = info if isinstance(info, dict) else {}
    if info.get("expired"):
        return done(
            CheckStatus.WARN,
            detail="expired",
            hint="The self-hosted license has expired. Renew it, otherwise writing experiments may be rejected.",
        )
    return done(CheckStatus.PASS, detail=f"active (plan: {info.get('plan')})")


# ----------------------------------
# 探针实验写入
# ----------------------------------


def _finish_within(seconds: float, **finish_kwargs: Any) -> bool:
    """在独立线程中结束 Run 并等待上传，返回上传是否在 seconds 之内完成；finish_kwargs 原样传给 finish()。

    SDK 对失败的上传会一直重试，finish() 也随之一直等待，因此等待必须有上限。
    超时后结束 Run 的线程继续留在后台：Run 的状态在 finish() 开始时已经置为结束，进程退出时不会再触发收尾。
    finish() 抛出的异常在调用线程重新抛出。
    """
    finished = threading.Event()
    failure: List[Exception] = []

    def finish() -> None:
        try:
            swanlab.finish(**finish_kwargs)
        except Exception as e:
            failure.append(e)
        finally:
            finished.set()

    threading.Thread(target=finish, name="SwanLab·VerifyFinish", daemon=True).start()
    # 分段等待，用户按下 Ctrl+C 时等待能及时中断
    deadline = time.monotonic() + seconds
    while not finished.wait(0.2):
        if time.monotonic() >= deadline:
            return False
    if failure:
        raise failure[0]
    return True


def _mark_crashed(ctx: VerifyContext) -> None:
    """SDK 来不及上报终态，直接把探针实验标记为 CRASHED；依赖回读的检查随之跳过。"""
    username, project, run_ref = _run_location(ctx.run_path)
    ctx.run_path = ""
    with sdk.pkg.safe.block(message="Failed to mark the probe experiment as crashed"):
        _require_client(ctx).put(
            f"/project/{username}/{project}/runs/{run_ref}/state", data={"state": "CRASHED"}, log_error=False
        )


def check_run_write(ctx: VerifyContext, write_timeout: float = WRITE_TIMEOUT) -> CheckResult:
    """经由公开 SDK 写入一次极简的真实实验，覆盖 config、标量、嵌套字典、媒体、直方图与终端日志。"""
    done = _done(check_run_write, "Run Write (SDK E2E)", CheckSeverity.REQUIRED)
    now = datetime.now()
    ctx.project = f"swanlab-verify-{now:%Y%m%d}"
    ctx.experiment_name = f"verify-{now:%H%M%S}"
    ctx.token = f"verify-{generate_id(8)}"
    ctx.config = {"verify_token": ctx.token, "verify_num": 42, "nested": {"flag": True}}
    try:
        histogram = swanlab.Histogram([0.1, 0.2, 0.5, 0.8, 0.9], num_bins=5)
    except ImportError:
        # numpy 属于可选依赖，缺失时直方图检查跳过
        histogram = None
    ctx.histogram_values = histogram.values if histogram is not None else None
    # 探针实验的运行目录放在临时目录里，验收结束后删除
    tmp_dir = tempfile.mkdtemp(prefix="swanlab-verify-")
    # finish() 是否执行完成：没有完成时诊断日志文件仍然被 SDK 占用
    finished = False
    try:
        run = swanlab.init(
            project=ctx.project,
            name=ctx.experiment_name,
            public=False,
            config=ctx.config,
            settings=Settings(
                mode="online",
                api_key=_require_client(ctx).api_key,
                api_host=ctx.api_host,
                web_host=ctx.web_host,
                log_dir=Path(tmp_dir) / "swanlog",
                interactive=False,
                on_online_error="raise",
                core=Settings.Core(detach=False, record_interval=0.5),
                probe=Settings.Probe(
                    hardware=False,
                    runtime=False,
                    requirements=False,
                    conda=False,
                    git=False,
                    swanlab=False,
                    monitor=False,
                ),
                terminal=Settings.Terminal(proxy_type="stdout"),
                # 探针实验不向用户配置的 webhook 地址发送通知
                integration=Settings.Integration(webhook=Settings.Integration.Webhook(url="")),
            ),
        )
        ctx.run_path, ctx.experiment_url = run.path, run.url
        try:
            for step, scalars in enumerate(SCALAR_LOGS):
                data: Dict[str, Any] = dict(scalars)
                if step == 0:
                    for key, (media_cls, template) in MEDIA_PROBES.items():
                        data[key] = media_cls(template.format(token=ctx.token), caption="verify")
                    if histogram is not None:
                        data[HISTOGRAM_KEY] = histogram
                swanlab.log(data, step=step)
            print(LOG_LINE.format(token=ctx.token))
        except BaseException:
            # 写入中途失败时也要结束 Run，释放全局实例；上传同样可能一直没有完成，所以这里也限时等待
            if swanlab.has_run():
                with sdk.pkg.safe.block(message="Failed to finish the probe experiment"):
                    finished = _finish_within(
                        write_timeout,
                        state="crashed",
                        error="swanlab verify failed to write the probe experiment",
                    )
                if not finished:
                    _mark_crashed(ctx)
            raise
        finished = _finish_within(write_timeout)
        if not finished:
            _mark_crashed(ctx)
            return done(
                CheckStatus.FAIL,
                detail=f"upload did not finish within {write_timeout:g} seconds",
                hint="The SDK keeps retrying uploads that the server rejects. "
                "Check the metrics write endpoint and the SDK output above.",
            )
        ctx.finish_time = time.perf_counter()
    except Exception as e:
        # 写入没有成功完成，依赖探针实验的回读检查随之跳过
        ctx.run_path = ""
        if isinstance(e, AuthenticationError):
            hint = (
                "The probe experiment was rejected while signing in. "
                f"Run `{ctx.login_command} --relogin` to sign in again."
            )
        else:
            hint = "The online service did not accept the probe experiment. Check the SDK output above."
        return done(CheckStatus.FAIL, detail=f"{type(e).__name__}: {e}", hint=hint)
    finally:
        # finish() 没有执行完成时诊断日志文件仍然被 SDK 占用，关闭之后才能删除运行目录
        if not finished:
            sdk.pkg.console.reset()
        shutil.rmtree(tmp_dir, ignore_errors=True)
    return done(CheckStatus.PASS, detail=f"run_id={_run_location(ctx.run_path)[2]} (config/scalar/media)")


# ----------------------------------
# 探针实验回读
# ----------------------------------


def check_metadata_config(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """回读实验元数据：终态为 FINISHED 且 config 与写入内容一致，同时取得后续查询需要的项目与实验 ID。"""
    done = _done(check_metadata_config, "Metadata & Config", CheckSeverity.REQUIRED)
    if not ctx.run_path:
        return done(CheckStatus.SKIP, detail="probe experiment was not written")
    username, project, run_ref = _run_location(ctx.run_path)
    hint = "Experiment metadata read/write failed or the config was not uploaded."

    def fetch() -> Dict[str, Any]:
        data = _get(ctx, f"/project/{username}/{project}/runs/{run_ref}")
        return data if isinstance(data, dict) else {}

    def issues(data: Dict[str, Any]) -> List[str]:
        found = []
        if data.get("state") != "FINISHED":
            found.append(f"state is {data.get('state')}")
        # config 的每个条目保存为 {value, desc, sort}
        profile = data.get("profile")
        config = (profile.get("config") if isinstance(profile, dict) else None) or {}
        for key, value in ctx.config.items():
            entry = config.get(key)
            actual = entry.get("value") if isinstance(entry, dict) else None
            if actual != value:
                found.append(f"{key} is missing" if entry is None else f"{key} is {actual!r}")
        if not data.get("cuid"):
            found.append("cuid is missing")
        try:
            parse_resp_timestamp_s(data.get("createdAt", ""))
        except ValueError:
            found.append(f"createdAt is {data.get('createdAt')!r}")
        return found

    try:
        data = poll(fetch, lambda item: not issues(item), timeout, interval)
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, hint)
    found = issues(data)
    if found:
        return done(CheckStatus.FAIL, detail="; ".join(found), hint=hint)
    try:
        project_info = _get(ctx, f"/project/{username}/{project}")
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, hint)
    project_id = project_info.get("cuid") if isinstance(project_info, dict) else None
    if not project_id:
        return done(CheckStatus.FAIL, detail="project cuid is missing", hint=hint)
    ctx.run_id, ctx.project_id = data["cuid"], project_id
    # 查询下界比实验创建时间早 60 秒，容忍本机与服务端之间的时钟偏差
    ctx.created_at = parse_resp_timestamp_s(data["createdAt"]) - 60
    return done(CheckStatus.PASS, detail="state=FINISHED, config matched")


def check_scalar_summary(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """轮询标量序列直到与写入内容逐点一致，再核对 summary 的最新值，并记录从 finish 到可读的写入耗时。"""
    done = _done(check_scalar_summary, "Scalar & Summary", CheckSeverity.REQUIRED)
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    keys = list(EXPECTED_SCALARS)
    payload = build_scalar_payload(ctx.project_id, ctx.run_id, ctx.created_at, keys)

    def fetch() -> Dict[str, List[Tuple[Any, Any]]]:
        data = _post(ctx, "/house/metrics/scalar", payload)
        return {
            entry["key"]: [(point.get("index"), point.get("data")) for point in entry.get("metrics") or []]
            for entry in data or []
            if isinstance(entry, dict) and "key" in entry
        }

    def issues(series: Dict[str, List[Tuple[Any, Any]]]) -> List[str]:
        found = []
        for key in keys:
            points = series.get(key, [])
            if len(points) != len(SCALAR_LOGS):
                found.append(f"{key} has {len(points)}/{len(SCALAR_LOGS)} points")
            elif points != list(enumerate(EXPECTED_SCALARS[key])):
                found.append(f"{key} points are {points}")
        return found

    try:
        series = poll(fetch, lambda item: not issues(item), timeout, interval)
        ingest = time.perf_counter() - ctx.finish_time
        summary = _post(
            ctx,
            "/house/metrics/summaries",
            {
                "experiments": [{"projectId": ctx.project_id, "experimentId": ctx.run_id, "createdAt": ctx.created_at}],
                "keys": keys,
            },
        )
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, "The metric query service responded abnormally.")
    found = issues(series)
    if found:
        return done(
            CheckStatus.FAIL,
            detail="; ".join(found),
            hint="Metrics were not readable within the timeout. The asynchronous write pipeline may be backloged or storage writes may be failing.",
        )
    experiment = (summary.get(ctx.run_id) or {}) if isinstance(summary, dict) else {}
    latest = {key: (experiment.get(key) or {}).get("value") for key in keys}
    if latest != {key: values[-1] for key, values in EXPECTED_SCALARS.items()}:
        return done(
            CheckStatus.FAIL,
            detail=f"summary is {latest}",
            hint="Every scalar point was readable, but the summary differs from the last step. "
            "Check how the service computes summaries.",
        )
    # 写入耗时超过 5 秒时提示写入延迟过高
    hint = (
        "Metrics took more than 5s to become readable after finish. The write pipeline is slow." if ingest > 5 else ""
    )
    return done(CheckStatus.PASS, detail=f"{len(SCALAR_LOGS)} steps matched, ingest={ingest:.1f}s", hint=hint)


def check_terminal_log(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """轮询终端日志，直到出现探针写入的那一行。"""
    done = _done(check_terminal_log, "Terminal Log", CheckSeverity.REQUIRED)
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    params = {
        "projectId": ctx.project_id,
        "experimentId": ctx.run_id,
        "size": 1000,
        "epoch": 0,
        "level": "INFO",
        "createdAt": ctx.created_at,
    }
    line = LOG_LINE.format(token=ctx.token)

    def fetch() -> List[Any]:
        data = _get(ctx, "/house/metrics/log", params=params)
        return (data.get("logs") or []) if isinstance(data, dict) else []

    def found_in(logs: List[Any]) -> bool:
        return any(line in str(log.get("message") or "") for log in logs)

    try:
        logs = poll(fetch, found_in, timeout, interval)
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, "Terminal log write or query is broken.")
    if not found_in(logs):
        return done(
            CheckStatus.FAIL,
            detail=f"probe line not found in {len(logs)} log line(s)",
            hint="Terminal log write or query is broken.",
        )
    return done(CheckStatus.PASS, detail="token matched")


def check_media_download(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """查询 step 0 写入的媒体，换取预签名下载地址，下载后比对文件内容。"""
    done = _done(check_media_download, "Media & Storage Download", CheckSeverity.REQUIRED)
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    payload = build_media_payload(ctx.project_id, ctx.run_id, ctx.created_at, list(MEDIA_PROBES), step=0)

    def fetch() -> Dict[str, List[str]]:
        data = _post(ctx, "/house/metrics/media", payload)
        metrics = (data.get("metrics") or []) if isinstance(data, dict) else []
        return {
            entry["key"]: entry.get("data") or [] for entry in metrics if isinstance(entry, dict) and "key" in entry
        }

    hint = "The media metric storage or query service may be broken."
    try:
        media = poll(fetch, lambda item: all(item.get(key) for key in MEDIA_PROBES), timeout, interval)
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, hint)
    missing = [key for key in MEDIA_PROBES if not media.get(key)]
    if missing:
        return done(CheckStatus.FAIL, detail=f"no file for {', '.join(missing)}", hint=hint)
    try:
        urls = _presigned(
            ctx,
            "/resources/presigned/get",
            {"prefix": f"{ctx.project_id}/{ctx.run_id}", "paths": [media[key][0] for key in MEDIA_PROBES]},
        )
    except (ApiError, requests.RequestException, ValueError) as e:
        return _http_failure(done, e, "The object storage signing service responded abnormally.")
    try:
        contents = [_download(url) for url in urls]
    except requests.RequestException as e:
        return _http_failure(done, e, "The object storage address is unreachable or the bucket rejects downloads.")
    ctx.download_urls.extend(urls)
    mismatched = [key for key, content in zip(MEDIA_PROBES, contents) if ctx.token not in content]
    if mismatched:
        return done(
            CheckStatus.FAIL,
            detail=f"token not found in {', '.join(mismatched)}",
            hint="The downloaded files differ from what was written.",
        )
    return done(
        CheckStatus.PASS,
        detail=f"{' + '.join(key.removeprefix('verify_') for key in MEDIA_PROBES)} downloaded & verified",
    )


def check_csv_export(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """导出探针实验的标量 CSV，下载后逐行比对写入的标量点。"""
    done = _done(check_csv_export, "CSV Export & Download", CheckSeverity.REQUIRED)
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    keys = list(EXPECTED_SCALARS)
    payload = build_export_payload(
        ctx.project_id, ctx.run_id, ctx.created_at, keys, experiment_name=ctx.experiment_name
    )
    hint = "The metric export service or the object storage file download is broken."

    def fetch() -> Optional[str]:
        data = _post(ctx, "/house/metrics/scalar/export", payload)
        return data.get("cosKey") if isinstance(data, dict) else None

    try:
        cos_key = poll(fetch, lambda item: item is not None, timeout, interval)
    except (ApiError, requests.RequestException) as e:
        return _http_failure(done, e, hint)
    if cos_key is None:
        return done(CheckStatus.FAIL, detail="no CSV file was produced within the timeout", hint=hint)
    try:
        urls = _presigned(ctx, "/files/presigned/get", {"paths": [cos_key]})
        text = _download(urls[0])
    except (ApiError, requests.RequestException, ValueError) as e:
        return _http_failure(done, e, hint)
    ctx.download_urls.extend(urls)
    try:
        # 每行对应一个 step，每个指标占相邻的两列：取值与时间戳
        rows = list(csv.reader(io.StringIO(text)))[1:]
        points = [(int(row[0]), [float(cell) for cell in row[1::2]]) for row in rows]
    except (IndexError, ValueError):
        return done(CheckStatus.FAIL, detail="CSV content is malformed", hint=hint)
    expected = [(step, [EXPECTED_SCALARS[key][step] for key in keys]) for step in range(len(SCALAR_LOGS))]
    if points != expected:
        return done(
            CheckStatus.FAIL,
            detail=f"{len(points)} rows read, expected {len(expected)} matching rows",
            hint="The exported CSV differs from the written scalars.",
        )
    return done(CheckStatus.PASS, detail="exported & verified")


def check_histogram(ctx: VerifyContext, timeout: float, interval: float) -> CheckResult:
    """查询 step 0 写入的直方图分布快照，核对其 step 与各 bin 的计数。"""
    done = _done(check_histogram, "Histogram", CheckSeverity.REQUIRED)
    if ctx.histogram_values is None:
        return done(CheckStatus.SKIP, detail="numpy is not installed")
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    payload = build_histogram_payload(ctx.project_id, ctx.run_id, ctx.created_at, [HISTOGRAM_KEY])

    hint = "Histogram read/write is broken."

    def fetch() -> List[Any]:
        data = _post(ctx, "/house/metrics/histogram", payload)
        return [
            point
            for entry in (data if isinstance(data, list) else [])
            if isinstance(entry, dict) and entry.get("key") == HISTOGRAM_KEY
            for point in entry.get("metrics") or []
        ]

    try:
        points = poll(fetch, bool, timeout, interval)
    except ApiError as e:
        if _is_legacy_not_found(e):
            return done(CheckStatus.SKIP, detail="HTTP 404, not supported by this server")
        return _http_failure(done, e, hint)
    except requests.RequestException as e:
        return _http_failure(done, e, hint)
    if not points:
        return done(CheckStatus.FAIL, detail="no histogram snapshot was produced within the timeout", hint=hint)
    if points[0].get("step") != 0:
        return done(CheckStatus.FAIL, detail=f"step is {points[0].get('step')}", hint=hint)
    if points[0].get("values") != ctx.histogram_values:
        return done(CheckStatus.FAIL, detail="bin counts differ from what was written", hint=hint)
    return done(CheckStatus.PASS, detail="step=0 bins matched")


# ----------------------------------
# 对象存储与网关
# ----------------------------------


def check_storage_cors(ctx: VerifyContext) -> CheckResult:
    """对下载地址所在的每个对象存储源做浏览器跨域校验：同源请求不触发 CORS，跨源请求需要预检与响应头放行。"""
    done = _done(check_storage_cors, "Storage CORS", CheckSeverity.REQUIRED)
    if not ctx.download_urls:
        return done(CheckStatus.SKIP, detail="no download url was produced")
    web = urlsplit(ctx.web_host)
    web_origin = f"{web.scheme}://{web.netloc}"
    web_origin_key = _origin(ctx.web_host)
    # 同一个源只检测一次
    targets: Dict[Tuple[str, str, int], str] = {}
    for url in ctx.download_urls:
        targets.setdefault(_origin(url), url)
    problems = []
    with sdk.pkg.client.session.create(timeout=10, default_retry=0) as storage:
        for origin, url in targets.items():
            if origin == web_origin_key:
                continue
            label = urlsplit(url).netloc
            try:
                # Cookie 可能干扰对象存储验签，预检与下载都用不带 Cookie 的独立会话
                preflight = storage.options(
                    url,
                    headers={"Origin": web_origin, "Access-Control-Request-Method": "GET"},
                    log_error=False,
                )
                download = storage.get(url, headers={"Origin": web_origin}, log_error=False)
            except requests.RequestException as e:
                problems.append(f"{label}: {_describe(e)}")
                continue
            for method, response in (("OPTIONS", preflight), ("GET", download)):
                if response.headers.get("Access-Control-Allow-Origin") not in ("*", web_origin):
                    problems.append(f"{label}: {method} missing Access-Control-Allow-Origin for {web_origin}")
            if "GET" not in preflight.headers.get("Access-Control-Allow-Methods", "").upper():
                problems.append(f"{label}: OPTIONS Access-Control-Allow-Methods does not include GET")
    if problems:
        return done(
            CheckStatus.FAIL,
            detail="; ".join(problems),
            hint=f"Configure bucket CORS to allow Origin {web_origin} (methods: GET, PUT, HEAD)",
        )
    if all(origin == web_origin_key for origin in targets):
        return done(CheckStatus.PASS, detail="same-origin, CORS not required")
    return done(CheckStatus.PASS, detail=f"cross-origin downloads allowed for {web_origin}")


def check_https_mixed_content(ctx: VerifyContext) -> CheckResult:
    """检查各访问地址是否使用加密连接，以及 https 页面是否引用了 http 的下载地址；Mixed Content 属于必须修复的问题，未加密连接只给出提示。"""
    done = _done(check_https_mixed_content, "HTTPS & Mixed Content", CheckSeverity.REQUIRED)
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    web = urlsplit(ctx.web_host)
    insecure = sorted(
        {urlsplit(url).netloc for url in ctx.download_urls if web.scheme == "https" and url.startswith("http://")}
    )
    if insecure:
        return done(
            CheckStatus.FAIL,
            detail=f"{', '.join(insecure)} serves downloads over http on an https site",
            hint="Browsers block http downloads on an https page. Serve object storage over https or through a same-origin reverse proxy.",
        )
    if any(urlsplit(host).scheme == "http" for host in (ctx.api_host, ctx.web_host)):
        return done(
            CheckStatus.WARN,
            detail="plain http",
            hint="Connections are not encrypted. Use https outside local or internal environments.",
        )
    return done(CheckStatus.PASS, detail="all endpoints use HTTPS")


def check_large_post(ctx: VerifyContext) -> CheckResult:
    """向指标写入接口发送 10 MB 的空操作请求，验证网关没有用更小的请求体上限拦截上报。"""
    done = _done(check_large_post, "Large POST (10 MB)", CheckSeverity.REQUIRED)
    if ctx.is_cloud:
        return done(CheckStatus.SKIP, detail="skipped for SwanLab Cloud")
    if not ctx.run_id:
        return done(CheckStatus.SKIP, detail=METADATA_UNREADABLE)
    # metrics 为空数组，服务端不会写入任何数据；padding 只用来把请求体撑到 10 MB，服务端解析请求时会忽略它
    body = {
        "projectId": ctx.project_id,
        "experimentId": ctx.run_id,
        "type": "scalar",
        "metrics": [],
        "padding": "a" * (10 * 1024 * 1024),
    }
    hint = "The gateway timed out or the server request buffer is misconfigured."
    try:
        resp = _require_client(ctx).post("/house/metrics", data=body, retries=0, log_error=False)
    except ApiError as e:
        status = _status_of(e)
        if status == 413:
            return done(
                CheckStatus.FAIL,
                detail="HTTP 413",
                hint="The gateway limits the request body size. Raise the limit, for example nginx client_max_body_size "
                "or the nginx.ingress.kubernetes.io/proxy-body-size annotation.",
            )
        if status is not None and status < 500:
            # 请求被服务端拒绝时，排查方向由服务端返回的 code 与 message 说明
            return done(
                CheckStatus.FAIL,
                detail=f"HTTP {status} [{e.code}] {e.message}",
                hint="The server rejected the request. Check the code and message reported by the server.",
            )
        return _http_failure(done, e, hint)
    except requests.RequestException as e:
        return _http_failure(done, e, hint)
    return done(CheckStatus.PASS, detail=f"HTTP {resp.raw.status_code}")
