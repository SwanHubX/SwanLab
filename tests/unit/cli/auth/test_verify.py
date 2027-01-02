"""
@author: mx
@file: test_verify.py
@time: 2026/12/7 14:00
@description: swanlab verify 命令的鉴权、全链路检查与输出测试
"""

import builtins
import dataclasses
import json
import re
import sys
import tempfile
import threading
import time
from collections import defaultdict
from datetime import datetime
from typing import Any, Dict, List, Optional, Tuple

import pytest
import requests
import responses
from click.testing import CliRunner, Result

from swanlab import sdk
from swanlab.cli.auth import verify as verify_command
from swanlab.cli.auth.verify.checks import (
    check_csv_export,
    check_histogram,
    check_https_mixed_content,
    check_large_post,
    check_media_download,
    check_metadata_config,
    check_run_write,
    check_scalar_summary,
    check_storage_cors,
    check_terminal_log,
)
from swanlab.cli.auth.verify.runner import run_verify
from swanlab.cli.auth.verify.types import CheckResult, CheckSeverity, CheckStatus, VerifyContext, VerifyReport
from swanlab.sdk.internal.run import has_run

API_HOST = "https://api.verify.test"
WEB_HOST = "https://web.verify.test"
STORAGE_HOST = "https://storage.verify.test"
USERNAME = "alice"
# 探针实验所在的项目按当天日期命名
PROJECT = f"swanlab-verify-{datetime.now():%Y%m%d}"
PROJECT_CUID = "project-cuid"
RUN_CUID = "run-cuid"
API_KEY = "test-api-key"
CREATED_AT = "2026-12-07T08:00:00.000Z"
TOKEN = "verify-abcdefgh"
# 探针实验写入的标量：指标 key → 各 step 的取值
SCALARS = {
    "loss": [0.9, 0.5, 0.1],
    "verify/val1": [1.0, 1.5, 2.0],
    "verify/val2": [2.0, 2.5, 3.0],
}
CONFIG = {"verify_token": TOKEN, "verify_num": 42, "nested": {"flag": True}}
HISTOGRAM_VALUES = [2, 0, 1, 0, 2]
CHECK_IDS = [
    "auth",
    "metrics_health",
    "self_hosted_info",
    "run_write",
    "metadata_config",
    "scalar_summary",
    "terminal_log",
    "media_download",
    "csv_export",
    "histogram",
    "storage_cors",
    "https_mixed_content",
    "large_post",
]


class FakeService:
    """模拟一次完整验收涉及的服务端接口：写入接口记录 SDK 上传的内容，读接口把这些内容返回出去。"""

    def __init__(self, rsps: responses.RequestsMock) -> None:
        self.rsps = rsps
        self.status: Dict[str, int] = defaultdict(lambda: 200)
        # 新建实验成功时服务端返回 201
        self.status["experiment"] = 201
        # 登录接口依次返回的状态码，用完之后返回 status["login"]
        self.login_statuses: List[int] = []
        self.run_state = "RUNNING"
        self.run_cuid: Optional[str] = RUN_CUID
        self.keep_running = False
        self.license_expired = False
        # 为 True 时，健康接口与直方图接口的 404 正文换成网关把请求转给其他服务时的 JSON 错误体
        self.rerouted_not_found = False
        self.profile: Dict[str, Any] = {}
        self.metric_types: List[str] = []
        self.drop_logs = False
        self.scalars: Dict[str, List[Dict[str, Any]]] = {}
        self.logs: List[Dict[str, Any]] = []
        self.media: Dict[str, List[str]] = {}
        self.histograms: Dict[str, Tuple[int, Dict[str, Any]]] = {}
        self.objects: Dict[str, bytes] = {}
        self.scalar_polls = 0
        self.scalar_empty_polls = 0
        self.summary_values: Optional[Dict[str, Any]] = None
        self.csv_override: Optional[str] = None
        self.large_posts: List[Dict[str, Any]] = []
        # 空操作请求得到的响应体
        self.large_post_response: Dict[str, Any] = {"message": "ok"}
        self.cors_headers = {"Access-Control-Allow-Origin": "*", "Access-Control-Allow-Methods": "GET, PUT, HEAD"}
        self.preflight_origins: List[Optional[str]] = []
        routes = [
            (responses.POST, r"/api/login/api_key$", self.login),
            (responses.GET, r"/api/house/health$", self.health),
            (responses.GET, r"/api/self_hosted/info$", self.self_hosted),
            (responses.GET, r"/api/project/[^/]+/[^/]+$", self.project),
            (responses.POST, r"/api/project/[^/]+/[^/]+/experiment$", self.create_experiment),
            (responses.PUT, r"/api/project/[^/]+/[^/]+/runs/[^/]+/state$", self.change_state),
            (responses.PUT, r"/api/project/[^/]+/[^/]+/runs/[^/]+/profile$", self.change_profile),
            (responses.POST, r"/api/projects/.+/series$", self.plain_ok),
            (responses.POST, r"/api/house/metrics$", self.write_metrics),
            (responses.POST, r"/api/house/experiments/[^/]+/heartbeat$", self.plain_ok),
            (responses.POST, r"/api/resources/presigned/put$", self.presign),
            (responses.POST, r"/api/resources/presigned/get$", self.presign),
            (responses.POST, r"/api/files/presigned/get$", self.presign),
            (responses.GET, r"/api/project/[^/]+/[^/]+/runs/[^/]+$", self.run_detail),
            (responses.POST, r"/api/house/metrics/scalar$", self.query_scalar),
            (responses.POST, r"/api/house/metrics/summaries$", self.query_summaries),
            (responses.GET, r"/api/house/metrics/log", self.query_logs),
            (responses.POST, r"/api/house/metrics/media$", self.query_media),
            (responses.POST, r"/api/house/metrics/scalar/export$", self.export_csv),
            (responses.POST, r"/api/house/metrics/histogram$", self.query_histogram),
        ]
        for method, pattern, handler in routes:
            self.rsps.add_callback(
                method, re.compile(re.escape(API_HOST) + pattern), callback=handler, content_type="application/json"
            )
        for method, handler in (
            (responses.PUT, self.put_object),
            (responses.GET, self.get_object),
            (responses.OPTIONS, self.preflight),
        ):
            self.rsps.add_callback(
                method, re.compile(re.escape(STORAGE_HOST) + "/"), callback=handler, content_type="text/plain"
            )

    @staticmethod
    def json(status: int, data: Any) -> Tuple[int, Dict[str, str], str]:
        return status, {}, json.dumps(data)

    @staticmethod
    def object_key(url: str) -> str:
        return url.removeprefix(STORAGE_HOST).lstrip("/")

    # ----------------------------------
    # 写入接口
    # ----------------------------------

    def login(self, request):
        status = self.login_statuses.pop(0) if self.login_statuses else self.status["login"]
        return self.json(
            status,
            {
                "sid": "fake-sid",
                "expiredAt": "2099-12-31T23:59:59.000Z",
                "userInfo": {"username": USERNAME, "name": "Alice"},
            },
        )

    def health(self, request):
        if self.status["health"] == 404 and not self.rerouted_not_found:
            # 旧版本的指标服务对不存在的接口返回的正文
            return 404, {}, "404 page not found"
        return self.status["health"], {}, "I'm ok!"

    def self_hosted(self, request):
        return self.json(
            self.status["self_hosted"], {"enabled": True, "expired": self.license_expired, "plan": "enterprise"}
        )

    def project(self, request):
        name = request.url.rsplit("/", 1)[-1]
        return self.json(
            200,
            {
                "cuid": PROJECT_CUID,
                "name": name,
                "username": USERNAME,
                "path": f"/{USERNAME}/{name}",
                "version": 1,
                "group": {"username": USERNAME},
                "_count": {"experiments": 0},
            },
        )

    def create_experiment(self, request):
        return self.json(
            self.status["experiment"], {"cuid": RUN_CUID, "slug": RUN_CUID, "name": json.loads(request.body)["name"]}
        )

    def change_state(self, request):
        if not self.keep_running:
            self.run_state = json.loads(request.body)["state"]
        return self.json(200, {"message": "ok"})

    def change_profile(self, request):
        self.profile.update(json.loads(request.body))
        return self.json(200, {"message": "ok"})

    def plain_ok(self, request):
        return self.json(200, {"message": "ok"})

    def write_metrics(self, request):
        body = json.loads(request.body)
        if "padding" in body:
            self.large_posts.append(body)
            return self.json(self.status["large_post"], self.large_post_response)
        self.metric_types.append(body["type"])
        for metric in body["metrics"]:
            if body["type"] == "scalar":
                self.scalars.setdefault(metric["key"], []).append(metric)
            elif body["type"] == "log":
                if not self.drop_logs:
                    self.logs.append(metric)
            elif body["type"] == "media":
                self.media[metric["key"]] = metric["data"]
            elif body["type"] == "histogram":
                self.histograms[metric["key"]] = (metric["index"], metric["data"])
        return self.json(self.status["write"], {"message": "ok"})

    def presign(self, request):
        if self.status["presign"] != 200:
            return self.json(self.status["presign"], {"message": "signing failed"})
        paths = json.loads(request.body)["paths"]
        return self.json(200, {"urls": [f"{STORAGE_HOST}/{path}" for path in paths]})

    def put_object(self, request):
        self.objects[self.object_key(request.url)] = request.body
        return 200, {}, ""

    # ----------------------------------
    # 读接口
    # ----------------------------------

    def run_detail(self, request):
        return self.json(
            200,
            {
                "cuid": self.run_cuid,
                "name": "verify-080000",
                "state": self.run_state,
                "createdAt": CREATED_AT,
                "profile": {"config": self.profile.get("config", {})},
            },
        )

    def query_scalar(self, request):
        self.scalar_polls += 1
        if self.status["scalar"] != 200:
            return self.json(self.status["scalar"], {"message": "query failed"})
        if self.scalar_empty_polls > 0:
            self.scalar_empty_polls -= 1
            return 204, {}, ""
        series = [
            {
                "experimentId": RUN_CUID,
                "key": key,
                "metrics": [{"index": metric["index"], "data": metric["data"], "timestamp": 0} for metric in metrics],
            }
            for key, metrics in self.scalars.items()
        ]
        return self.json(200, series) if series else (204, {}, "")

    def query_summaries(self, request):
        latest = self.summary_values or {key: metrics[-1]["data"] for key, metrics in self.scalars.items()}
        return self.json(200, {RUN_CUID: {key: {"step": 2, "value": value} for key, value in latest.items()}})

    def query_logs(self, request):
        if self.status["log"] != 200:
            return self.json(self.status["log"], {"message": "query failed"})
        if not self.logs:
            return 204, {}, ""
        return self.json(
            200,
            {
                "count": len(self.logs),
                "logs": [
                    {
                        "epoch": log["epoch"],
                        "level": log["level"],
                        "message": log["message"],
                        "tag": "",
                        "timestamp": "",
                    }
                    for log in self.logs
                ],
            },
        )

    def query_media(self, request):
        if self.status["media"] != 200:
            return self.json(self.status["media"], {"message": "query failed"})
        keys = [column["key"] for column in json.loads(request.body)["columns"]]
        metrics = [
            {
                "experimentId": RUN_CUID,
                "key": key,
                "prefix": f"{PROJECT_CUID}/{RUN_CUID}",
                "data": self.media[key],
                "more": [{} for _ in self.media[key]],
            }
            for key in keys
            if key in self.media
        ]
        return self.json(200, {"step": 0, "steps": [0, 1, 2], "metrics": metrics})

    def export_csv(self, request):
        if self.status["export"] != 200:
            return self.json(self.status["export"], {"message": "export failed"})
        self.objects["export.csv"] = (self.csv_override or self.build_csv()).encode()
        return self.json(200, {"cosKey": "export.csv"})

    def build_csv(self) -> str:
        """按导出接口的格式生成 CSV：每行一个 step，每个指标占取值与时间戳两列。"""
        points = {key: {metric["index"]: metric["data"] for metric in metrics} for key, metrics in self.scalars.items()}
        steps = sorted({step for series in points.values() for step in series})
        lines = ["step," + ",".join(f"verify-{key}_step,verify-{key}_timestamp" for key in points)]
        lines += [
            f"{step}," + ",".join(f"{points[key][step]},{1700000000000 + step}" for key in points) for step in steps
        ]
        return "\n".join(lines) + "\n"

    def query_histogram(self, request):
        if self.status["histogram"] == 404 and not self.rerouted_not_found:
            return 404, {}, "404 page not found"
        if self.status["histogram"] != 200:
            return self.json(self.status["histogram"], {"message": "not found"})
        snapshots = [
            {
                "experimentId": RUN_CUID,
                "key": key,
                "metrics": [{"step": step, "timestamp": 0, "values": data["values"], "bins": data["bins"]}],
            }
            for key, (step, data) in self.histograms.items()
        ]
        return self.json(200, snapshots) if snapshots else (204, {}, "")

    def get_object(self, request):
        if self.status["object"] != 200:
            return self.json(self.status["object"], {"message": "AccessDenied"})
        body = self.objects.get(self.object_key(request.url))
        # 与真实的对象存储一致：请求携带 Origin 时在响应里返回跨域响应头
        headers = self.cors_headers if "Origin" in request.headers else {}
        return (200, headers, body) if body is not None else (404, headers, "NoSuchKey")

    def preflight(self, request):
        self.preflight_origins.append(request.headers.get("Origin"))
        return self.status["preflight"], self.cors_headers, ""


# ============================================================
# Fixtures 与辅助函数
# ============================================================


@pytest.fixture
def service():
    with responses.RequestsMock(assert_all_requests_are_fired=False) as rsps:
        yield FakeService(rsps)


@pytest.fixture
def netrc(tmp_path):
    """在当前目录写入登录凭证，命令通过 --local 读取。"""
    path = tmp_path / ".swanlab" / ".netrc"
    path.parent.mkdir()
    path.write_text(f"machine {API_HOST} login {WEB_HOST} password {API_KEY}\n", encoding="utf-8")
    path.chmod(0o600)


def invoke(*args: str) -> Result:
    return CliRunner().invoke(verify_command, list(args))


def by_id(report: VerifyReport) -> Dict[str, CheckResult]:
    return {check.id: check for check in report.checks}


def seed_written(service: FakeService) -> None:
    """填入探针实验写入之后服务端应有的数据。"""
    service.run_state = "FINISHED"
    service.profile = {
        "config": {
            key: {"value": value, "desc": "", "sort": index} for index, (key, value) in enumerate(CONFIG.items())
        }
    }
    service.scalars = {
        key: [{"index": step, "data": value} for step, value in enumerate(values)] for key, values in SCALARS.items()
    }
    service.logs = [{"level": "INFO", "epoch": 1, "message": f"[swanlab-verify] token={TOKEN}"}]
    service.media = {"verify_text": ["media/a.txt"], "verify_html": ["media/b.html"]}
    service.objects = {
        "media/a.txt": f"swanlab-verify-text:{TOKEN}".encode(),
        "media/b.html": f"<p>swanlab-verify-html:{TOKEN}</p>".encode(),
    }
    service.histograms = {
        "verify_histogram": (0, {"values": HISTOGRAM_VALUES, "bins": [0.1, 0.24, 0.38, 0.52, 0.66, 0.9]})
    }


def make_ctx(**overrides) -> VerifyContext:
    """已完成鉴权、探针实验已写入、元数据尚未回读的上下文。"""
    fields = dict(
        client=sdk.pkg.client.Client(api_key=API_KEY, base_url=API_HOST),
        api_host=API_HOST,
        web_host=WEB_HOST,
        username=USERNAME,
        token=TOKEN,
        config=CONFIG,
        histogram_values=HISTOGRAM_VALUES,
        project=PROJECT,
        experiment_name="verify-080000",
        run_path=f"/{USERNAME}/{PROJECT}/{RUN_CUID}",
    )
    return VerifyContext(**{**fields, **overrides})


@pytest.fixture
def ctx(service) -> VerifyContext:
    """元数据已回读成功的上下文，供单独执行依赖项目与实验 ID 的检查。"""
    seed_written(service)
    ready = make_ctx()
    assert check_metadata_config(ready, 1, 0.05).status == CheckStatus.PASS
    return ready


# ============================================================
# 鉴权
# ============================================================


class TestVerifyAuth:
    def test_not_logged_in(self, tmp_path, monkeypatch):
        # 鉴权失败后其余检查不会执行，带 --full 时同样只输出鉴权这一项的结果
        # 不带 --local 时读取用户目录里的凭证，用户目录由 SWANLAB_ROOT 指定，测试不读取真实的用户目录
        monkeypatch.setenv("SWANLAB_ROOT", str(tmp_path))
        for args, login_command in (
            (("--local",), "swanlab login --local"),
            (("--local", "--full"), "swanlab login --local"),
            ((), "swanlab login"),
        ):
            result = invoke(*args)

            assert result.exit_code == 1
            # --local 的凭证在当前目录，提示里的登录命令也要带 --local
            assert f"You are not logged in. Use `{login_command}` to login." in result.output

    def test_login_status_is_reported_without_writing(self, service, netrc):
        result = invoke("--local")

        assert result.exit_code == 0
        assert f"You are logged into {WEB_HOST} as {USERNAME}" in result.output
        assert service.metric_types == []

    def test_rejected_api_key(self, service, netrc):
        service.status["login"] = 401
        result = invoke("--local")

        assert result.exit_code == 1
        assert "HTTP 401" in result.output
        assert "swanlab login --local --relogin" in result.output

    def test_unreachable_host(self, netrc):
        with responses.RequestsMock() as rsps:
            rsps.add(responses.POST, f"{API_HOST}/api/login/api_key", body=requests.ConnectionError("boom"))
            result = invoke("--local")

        assert result.exit_code == 1
        assert "ConnectionError" in result.output
        assert "DNS resolution" in result.output

    def test_gateway_error(self, service, netrc):
        service.status["login"] = 502
        result = invoke("--local", "--json")

        assert result.exit_code == 1
        auth = json.loads(result.stdout)["checks"][0]
        assert (auth["status"], auth["severity"], auth["detail"]) == ("fail", "fatal", "HTTP 502")
        assert auth["hint"] == "The gateway or authentication service responded abnormally."

    def test_timeout_option_rejects_values_below_five(self, service, netrc):
        result = invoke("--local", "--full", "--timeout", "4")

        assert result.exit_code == 2


# ============================================================
# 全链路检查
# ============================================================


class TestVerifyFull:
    def test_every_check_passes_and_writes_all_data_types(self, service, netrc):
        result = invoke("--local", "--full")

        assert result.exit_code == 0, result.output
        assert "SwanLab Service Verification" in result.output
        assert "Result: PASSED (13 passed, 0 failed, 0 warnings)" in result.output
        assert sorted(set(service.metric_types)) == ["histogram", "log", "media", "scalar"]
        assert service.run_state == "FINISHED"
        assert service.profile["config"]["verify_token"]["value"].startswith("verify-")
        assert service.profile["config"]["verify_num"]["value"] == 42
        assert service.profile["config"]["nested"]["value"] == {"flag": True}
        # 终端日志里包含探针打印的那一行
        token = service.profile["config"]["verify_token"]["value"]
        assert f"[swanlab-verify] token={token}" in [log["message"] for log in service.logs]

    def test_latency_is_right_aligned(self, service, netrc):
        result = invoke("--local", "--full")

        assert result.exit_code == 0, result.output
        # 各项检查的耗时结束于同一列
        assert len({line.index(" ms") for line in result.output.splitlines() if " ms" in line}) == 1

    def test_json_output_is_parseable(self, service, netrc):
        result = invoke("--local", "--full", "--json")

        assert result.exit_code == 0, result.output
        report = json.loads(result.stdout)
        assert report["ok"] is True
        assert report["mode"] == "full"
        assert (report["api_host"], report["web_host"], report["username"]) == (API_HOST, WEB_HOST, USERNAME)
        assert report["experiment_url"] == f"{WEB_HOST}/@alice/{PROJECT}/runs/{RUN_CUID}"
        assert [check["id"] for check in report["checks"]] == CHECK_IDS
        assert {check["status"] for check in report["checks"]} == {"pass"}
        assert all(isinstance(check["latency_ms"], int) for check in report["checks"])

    def test_readback_waits_for_data_to_be_readable(self, service, netrc):
        service.scalar_empty_polls = 2
        result = invoke("--local", "--full")

        assert result.exit_code == 0, result.output
        assert service.scalar_polls >= 3

    def test_query_service_error_fails_without_waiting(self, service, netrc):
        service.status["scalar"] = 500
        start = time.perf_counter()
        result = invoke("--local", "--full", "--json")

        # 默认 20 秒的回读等待没有被用完
        assert time.perf_counter() - start < 10
        assert result.exit_code == 1
        checks = {check["id"]: check for check in json.loads(result.stdout)["checks"]}
        assert checks["scalar_summary"]["status"] == "fail"
        assert checks["scalar_summary"]["detail"] == "HTTP 500"
        assert checks["scalar_summary"]["hint"] == "The metric query service responded abnormally."
        # 其余检查继续执行并汇总
        assert checks["csv_export"]["status"] == "pass"

    def test_data_never_readable_reports_timeout(self, service, netrc):
        service.drop_logs = True
        report = run_verify(local=True, full=True, timeout=0.3, poll_interval=0.05)

        terminal = by_id(report)["terminal_log"]
        assert (terminal.status, terminal.detail) == (CheckStatus.FAIL, "probe line not found in 0 log line(s)")
        assert terminal.hint == "Terminal log write or query is broken."
        assert report.ok is False
        assert by_id(report)["media_download"].status == CheckStatus.PASS

    def test_large_post_rejected_by_gateway(self, service, netrc):
        service.status["large_post"] = 413
        result = invoke("--local", "--full")

        assert result.exit_code == 1
        assert "Result: FAILED (12 passed, 1 failed, 0 warnings)" in result.output
        assert "Hint: The gateway limits the request body size" in result.output
        # 空操作请求不携带任何指标，填充字段把请求体撑到 10 MB
        [body] = service.large_posts
        assert (body["projectId"], body["experimentId"], body["type"], body["metrics"]) == (
            PROJECT_CUID,
            RUN_CUID,
            "scalar",
            [],
        )
        assert len(body["padding"]) == 10 * 1024 * 1024

    def test_upload_that_keeps_failing_does_not_hang(self, service, netrc, tmp_path, monkeypatch):
        # 探针实验的运行目录放进用例的临时目录，用例里检查这里没有残留
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        service.status["write"] = 500
        ctx = make_ctx()
        start = time.perf_counter()

        result = check_run_write(ctx, write_timeout=3)

        # SDK 会一直重试失败的上传，等待在给定的上限之后结束
        assert time.perf_counter() - start < 10
        assert (result.status, result.detail) == (CheckStatus.FAIL, "upload did not finish within 3 seconds")
        assert ctx.run_path == ""
        assert not has_run()
        # SDK 来不及上报终态，探针实验由 verify 标记为 CRASHED
        assert service.run_state == "CRASHED"
        assert list(tmp_path.glob("swanlab-verify-*")) == []
        # 上传恢复之后，留在后台的结束线程随之退出，用例结束时 SDK 没有遗留线程
        service.status["write"] = 200
        [finisher] = [thread for thread in threading.enumerate() if thread.name == "SwanLab·VerifyFinish"]
        finisher.join(timeout=60)
        assert service.run_state == "FINISHED"

    def test_failed_write_with_stuck_upload_marks_crashed(self, service, netrc, tmp_path, monkeypatch):
        # 写入阶段抛出异常，随后结束实验的上传一直失败
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        service.status["write"] = 500
        real_print = builtins.print

        def failing_print(*args, **kwargs):
            if args and "[swanlab-verify]" in str(args[0]):
                raise RuntimeError("simulated write failure")
            real_print(*args, **kwargs)

        monkeypatch.setattr(builtins, "print", failing_print)
        ctx = make_ctx()

        result = check_run_write(ctx, write_timeout=3)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "RuntimeError: simulated write failure")
        assert ctx.run_path == ""
        assert service.run_state == "CRASHED"
        assert list(tmp_path.glob("swanlab-verify-*")) == []
        service.status["write"] = 200
        [finisher] = [thread for thread in threading.enumerate() if thread.name == "SwanLab·VerifyFinish"]
        finisher.join(timeout=60)

    def test_interrupt_while_waiting_for_upload_removes_run_dir(self, service, netrc, tmp_path, monkeypatch):
        # 用户在等待上传完成时按下 Ctrl+C：KeyboardInterrupt 从 _finish_within 的等待处抛出
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        service.status["write"] = 500
        real_wait = threading.Event.wait
        waited_since = 0.0

        def interrupted_wait(event, timeout=None):
            nonlocal waited_since
            in_finish_wait = sys._getframe(1).f_code.co_name == "_finish_within"
            real_wait(event, timeout)
            if not in_finish_wait:
                return
            # finish() 在重试上传上等待了三秒之后模拟按键
            waited_since = waited_since or time.perf_counter()
            if time.perf_counter() - waited_since > 3:
                raise KeyboardInterrupt

        monkeypatch.setattr(threading.Event, "wait", interrupted_wait)
        ctx = make_ctx()

        with pytest.raises(KeyboardInterrupt):
            check_run_write(ctx, write_timeout=10)

        assert list(tmp_path.glob("swanlab-verify-*")) == []
        service.status["write"] = 200
        [finisher] = [thread for thread in threading.enumerate() if thread.name == "SwanLab·VerifyFinish"]
        finisher.join(timeout=60)

    def test_failed_run_write_skips_dependent_checks(self, service, netrc):
        service.status["experiment"] = 500
        result = invoke("--local", "--full", "--json")

        assert result.exit_code == 1
        report = json.loads(result.stdout)
        assert report["ok"] is False
        checks = {check["id"]: check for check in report["checks"]}
        assert (checks["run_write"]["status"], checks["run_write"]["severity"]) == ("fail", "required")
        for check_id in CHECK_IDS[4:]:
            assert checks[check_id]["status"] == "skip", check_id

    def test_sign_in_failure_during_write_skips_dependent_checks(self, service, netrc, tmp_path, monkeypatch):
        # 鉴权通过之后，探针实验初始化时的登录被拒绝
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        service.login_statuses = [200, 401]
        result = invoke("--local", "--full", "--json")

        assert result.exit_code == 1
        checks = {check["id"]: check for check in json.loads(result.stdout)["checks"]}
        assert checks["run_write"]["status"] == "fail"
        assert "AuthenticationError" in checks["run_write"]["detail"]
        assert checks["run_write"]["hint"] == (
            "The probe experiment was rejected while signing in. "
            "Run `swanlab login --local --relogin` to sign in again."
        )
        for check_id in CHECK_IDS[4:]:
            assert checks[check_id]["status"] == "skip", check_id
        # finish() 没有执行，探针实验的运行目录同样被删除，SDK 没有遗留的全局实例
        assert not has_run()
        assert list(tmp_path.glob("swanlab-verify-*")) == []

    def test_metrics_service_down_only_warns(self, service, netrc):
        service.status["health"] = 503
        report = run_verify(local=True, full=True, timeout=5, poll_interval=0.05)

        health = by_id(report)["metrics_health"]
        assert (health.status, health.detail, health.severity) == ("warn", "HTTP 503", "advisory")
        assert report.ok is True

    def test_expired_license_only_warns(self, service, netrc):
        service.license_expired = True
        report = run_verify(local=True, full=True, timeout=5, poll_interval=0.05)

        license_check = by_id(report)["self_hosted_info"]
        assert (license_check.status, license_check.detail) == (CheckStatus.WARN, "expired")
        assert "Renew it" in license_check.hint
        assert report.ok is True

    def test_legacy_server_endpoints_are_skipped(self, service, netrc):
        service.status["health"] = 404
        service.status["self_hosted"] = 404
        report = run_verify(local=True, full=True, timeout=5, poll_interval=0.05)

        assert by_id(report)["metrics_health"].status == CheckStatus.SKIP
        assert by_id(report)["self_hosted_info"].status == CheckStatus.SKIP
        assert report.ok is True

    def test_metrics_service_missing_behind_gateway(self, service, netrc):
        # 网关找不到指标服务时请求被转给其他服务，这样得到的 404 不代表后端是旧版本
        service.status["health"] = 404
        service.rerouted_not_found = True
        report = run_verify(local=True, full=True, timeout=5, poll_interval=0.05)

        health = by_id(report)["metrics_health"]
        assert (health.status, health.detail) == (CheckStatus.WARN, "HTTP 404")
        assert report.ok is True

    def test_metrics_service_redirect_without_location_only_warns(self, service, netrc):
        # 小于 400 的响应不会抛出异常；重定向响应没有 Location 时请求不会被跟随，最终状态是 3xx，同样只给出告警
        service.status["health"] = 302
        report = run_verify(local=True, full=True, timeout=5, poll_interval=0.05)

        health = by_id(report)["metrics_health"]
        assert (health.status, health.detail) == (CheckStatus.WARN, "HTTP 302")
        assert report.ok is True


# ============================================================
# 回读检查
# ============================================================


class TestReadbackChecks:
    def test_metadata_requires_finished_state_and_matching_config(self, service):
        seed_written(service)
        service.run_state = "CRASHED"
        service.profile["config"]["verify_num"]["value"] = 43
        del service.profile["config"]["nested"]

        result = check_metadata_config(make_ctx(), 0.3, 0.05)

        assert result.status == CheckStatus.FAIL
        assert "state is CRASHED" in result.detail
        assert "verify_num is 43" in result.detail
        assert "nested is missing" in result.detail
        assert result.hint == "Experiment metadata read/write failed or the config was not uploaded."

    def test_run_without_cuid_fails_metadata(self, service):
        seed_written(service)
        service.run_cuid = None

        result = check_metadata_config(make_ctx(), 0.3, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "cuid is missing")

    def test_scalar_points_are_compared_one_by_one(self, ctx, service):
        service.scalars["loss"][2]["data"] = 0.2

        result = check_scalar_summary(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "loss points are [(0, 0.9), (1, 0.5), (2, 0.2)]")
        assert result.hint.startswith("Metrics were not readable within the timeout.")

    def test_missing_scalar_point_is_reported(self, ctx, service):
        service.scalars["verify/val1"].pop()

        result = check_scalar_summary(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "verify/val1 has 2/3 points")

    def test_summary_must_match_the_last_point(self, ctx, service):
        service.summary_values = {key: values[-1] for key, values in SCALARS.items()}
        service.summary_values["loss"] = 0.5

        result = check_scalar_summary(ctx, 1, 0.05)

        assert result.status == CheckStatus.FAIL
        assert "summary is {'loss': 0.5," in result.detail
        assert result.hint == (
            "Every scalar point was readable, but the summary differs from the last step. "
            "Check how the service computes summaries."
        )

    def test_terminal_log_without_probe_line(self, ctx, service):
        service.logs = [{"level": "INFO", "epoch": 1, "message": "another line"}]

        result = check_terminal_log(ctx, 0.3, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "probe line not found in 1 log line(s)")

    def test_terminal_log_query_error(self, ctx, service):
        service.status["log"] = 500

        result = check_terminal_log(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 500")
        assert result.hint == "Terminal log write or query is broken."

    def test_object_storage_rejects_download(self, ctx, service):
        service.status["object"] = 403

        result = check_media_download(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 403")
        assert result.hint == "The object storage address is unreachable or the bucket rejects downloads."

    def test_signing_service_failure(self, ctx, service):
        service.status["presign"] = 500

        result = check_media_download(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 500")
        assert result.hint == "The object storage signing service responded abnormally."

    def test_media_content_must_contain_token(self, ctx, service):
        service.objects["media/a.txt"] = b"another experiment"

        result = check_media_download(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "token not found in verify_text")

    def test_csv_must_match_written_scalars(self, ctx, service):
        service.csv_override = "step,verify-loss_step,verify-loss_timestamp\n0,9,1\n"

        result = check_csv_export(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "1 rows read, expected 3 matching rows")

    def test_export_service_error(self, ctx, service):
        service.status["export"] = 500

        result = check_csv_export(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 500")
        assert result.hint == "The metric export service or the object storage file download is broken."

    def test_histogram_not_supported_is_skipped(self, ctx, service):
        service.status["histogram"] = 404

        result = check_histogram(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.SKIP, "HTTP 404, not supported by this server")

    def test_histogram_endpoint_missing_behind_gateway(self, ctx, service):
        service.status["histogram"] = 404
        service.rerouted_not_found = True

        result = check_histogram(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 404")
        assert result.hint == "Histogram read/write is broken."

    def test_histogram_never_readable_reports_timeout(self, ctx, service):
        service.histograms.clear()

        result = check_histogram(ctx, 0.3, 0.05)

        assert (result.status, result.detail) == (
            CheckStatus.FAIL,
            "no histogram snapshot was produced within the timeout",
        )
        assert result.hint == "Histogram read/write is broken."

    def test_histogram_needs_numpy(self, ctx):
        result = check_histogram(dataclasses.replace(ctx, histogram_values=None), 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.SKIP, "numpy is not installed")

    def test_histogram_bin_counts_are_compared(self, ctx, service):
        service.histograms["verify_histogram"] = (0, {"values": [1, 1, 1, 1, 1], "bins": [0.1, 0.9]})

        result = check_histogram(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "bin counts differ from what was written")

    def test_histogram_must_be_written_at_step_zero(self, ctx, service):
        service.histograms["verify_histogram"] = (1, {"values": HISTOGRAM_VALUES, "bins": [0.1, 0.9]})

        result = check_histogram(ctx, 1, 0.05)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "step is 1")


# ============================================================
# 对象存储与网关
# ============================================================


class TestStorageChecks:
    def test_same_origin_downloads_need_no_cors(self, service):
        ctx = make_ctx(download_urls=[f"{WEB_HOST}/files/a", f"{WEB_HOST}/files/b"])

        result = check_storage_cors(ctx)

        assert (result.status, result.detail) == (CheckStatus.PASS, "same-origin, CORS not required")
        assert service.preflight_origins == []

    def test_cross_origin_downloads_are_preflighted_once_per_origin(self, service):
        service.objects.update({"a": b"alpha", "b": b"beta"})
        ctx = make_ctx(download_urls=[f"{STORAGE_HOST}/a", f"{STORAGE_HOST}/b"])

        result = check_storage_cors(ctx)

        assert (result.status, result.detail) == (CheckStatus.PASS, f"cross-origin downloads allowed for {WEB_HOST}")
        assert service.preflight_origins == [WEB_HOST]

    def test_missing_cors_headers(self, service):
        service.cors_headers = {}
        service.objects["a"] = b"alpha"
        ctx = make_ctx(download_urls=[f"{STORAGE_HOST}/a"])

        result = check_storage_cors(ctx)

        assert result.status == CheckStatus.FAIL
        assert "OPTIONS missing Access-Control-Allow-Origin for https://web.verify.test" in result.detail
        assert "GET missing Access-Control-Allow-Origin for https://web.verify.test" in result.detail
        assert "OPTIONS Access-Control-Allow-Methods does not include GET" in result.detail
        assert result.hint == "Configure bucket CORS to allow Origin https://web.verify.test (methods: GET, PUT, HEAD)"

    def test_preflight_failure(self, service):
        service.status["preflight"] = 403
        ctx = make_ctx(download_urls=[f"{STORAGE_HOST}/a"])

        result = check_storage_cors(ctx)

        assert result.status == CheckStatus.FAIL
        assert "HTTP 403" in result.detail

    def test_http_download_on_https_site_is_mixed_content(self, ctx):
        result = check_https_mixed_content(dataclasses.replace(ctx, download_urls=["http://storage.verify.test/a"]))

        assert result.status == CheckStatus.FAIL
        assert result.detail == "storage.verify.test serves downloads over http on an https site"
        assert "Serve object storage over https" in result.hint

    def test_plain_http_only_warns(self, ctx):
        insecure = dataclasses.replace(
            ctx,
            api_host="http://api.verify.test",
            web_host="http://web.verify.test",
            download_urls=["http://web.verify.test/a"],
        )

        result = check_https_mixed_content(insecure)

        assert (result.status, result.detail, result.severity) == (
            CheckStatus.WARN,
            "plain http",
            CheckSeverity.REQUIRED,
        )

    def test_https_everywhere(self, ctx):
        result = check_https_mixed_content(dataclasses.replace(ctx, download_urls=[f"{STORAGE_HOST}/a"]))

        assert (result.status, result.detail) == (CheckStatus.PASS, "all endpoints use HTTPS")

    def test_large_post_is_skipped_for_cloud(self, ctx, service):
        result = check_large_post(dataclasses.replace(ctx, is_cloud=True))

        assert (result.status, result.detail) == (CheckStatus.SKIP, "skipped for SwanLab Cloud")
        assert service.large_posts == []

    def test_large_post_sends_an_empty_write(self, ctx, service):
        result = check_large_post(ctx)

        assert (result.status, result.detail) == (CheckStatus.PASS, "HTTP 200")
        [body] = service.large_posts
        assert (body["projectId"], body["experimentId"], body["type"], body["metrics"]) == (
            PROJECT_CUID,
            RUN_CUID,
            "scalar",
            [],
        )
        assert len(body["padding"]) == 10 * 1024 * 1024

    def test_large_post_gateway_timeout(self, ctx, service):
        service.status["large_post"] = 504

        result = check_large_post(ctx)

        assert (result.status, result.detail) == (CheckStatus.FAIL, "HTTP 504")
        assert result.hint == "The gateway timed out or the server request buffer is misconfigured."
        assert result.severity == CheckSeverity.REQUIRED

    def test_large_post_rejected_by_server(self, ctx, service):
        service.status["large_post"] = 422
        service.large_post_response = {"code": "InvalidArgument", "message": "metrics must not be empty"}

        result = check_large_post(ctx)

        assert (result.status, result.detail) == (
            CheckStatus.FAIL,
            "HTTP 422 [InvalidArgument] metrics must not be empty",
        )
        assert result.hint == "The server rejected the request. Check the code and message reported by the server."
