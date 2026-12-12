"""HTTP 传输层：把队列记录翻译成 #58 定稿的请求形状，并把 409 翻译成可处置的异常。

用假 Session，不产生网络请求。
"""

from __future__ import annotations

import pytest

from swanlab.sdk.internal.core_python.eval import EvalErrorCode, EvalServerRejection
from swanlab.sdk.internal.core_python.eval.http import HttpEvalTransport


class FakeResponse:
    def __init__(self, status_code=200, body=None):
        self.status_code = status_code
        self._body = body if body is not None else {}
        self.url = "http://fake.test/request"

    def json(self):
        return self._body


class FakeSession:
    def __init__(self, responses=None):
        self.calls: list[tuple[str, dict]] = []
        self.headers_seen: list[dict | None] = []
        self._responses = list(responses or [])

    def post(self, url, json=None, headers=None, timeout=None):  # noqa: A002 - requests 的签名
        self.calls.append((url, json or {}))
        self.headers_seen.append(headers)
        return self._responses.pop(0) if self._responses else FakeResponse(200)

    def request(self, method, url, **kwargs):  # noqa: ANN001 - requests 的签名
        self.calls.append((url, kwargs.get("json") or {}))
        return self._responses.pop(0) if self._responses else FakeResponse(200)


def transport(session):
    return HttpEvalTransport(session, "http://localhost:8000/api", username="alice", project="mnist", timeout=5)


def create_payload(**over):
    payload = {
        "kind": "create",
        "eval_id": "a" * 32,
        "revision": 0,
        "run_id": "run_cuid",
        "step": 1000,
        "dataset": "mnist",
        "dataset_key": "ds_cuid",
        "dataset_name": "mnist",
        "dataset_version": "v1",
        "manifest_digest": "f" * 64,
        "scoring_rule": "exact_match@v1",
        "metric": "accuracy",
        "metrics": ["accuracy"],
        "primary_metric": "accuracy",
        "checkpoint": None,
        "total_samples": 100,
    }
    payload.update(over)
    return payload


def test_create_posts_to_project_scoped_route():
    session = FakeSession()
    transport(session).create(create_payload())
    url, body = session.calls[0]
    assert url == "http://localhost:8000/api/projects/alice/mnist/evals"
    assert body["evalId"] == "a" * 32
    assert body["datasetKey"] == "ds_cuid"
    assert body["manifestDigest"] == "f" * 64
    assert body["targetSamples"] == 100
    assert "checkpointId" not in body  # 可空字段不出现


def test_summary_sends_class_counts_verbatim():
    session = FakeSession()
    transport(session).log_summary(
        {
            "eval_id": "b" * 32,
            "revision": 3,
            "score": 0.82,
            "correct": 78,
            "incorrect": 18,
            "failed": 3,
            "unjudged": 1,
            "total": 96,
        }
    )
    url, body = session.calls[0]
    assert url == "http://localhost:8000/api/projects/alice/mnist/evals/" + "b" * 32 + "/summary"
    assert body == {
        "revision": 3,
        "correct": 78,
        "incorrect": 18,
        "failed": 3,
        "unjudged": 1,
        "total": 96,
    }


def test_sample_is_sent_as_a_batch_of_one():
    session = FakeSession()
    transport(session).log_sample(
        {
            "eval_id": "c" * 32,
            "revision": 4,
            "sample_id": "q_001",
            "metric": "accuracy",
            "value": 0.9,
            "judged": "correct",
            "output": "cat",
            "reason": None,
        }
    )
    url, body = session.calls[0]
    assert url.endswith("/samples")
    assert body["revision"] == 4
    assert body["samples"] == [
        {
            "sampleId": "q_001",
            "metric": "accuracy",
            "value": 0.9,
            "judged": "correct",
            "output": "cat",
        }
    ]


def test_finish_sends_status():
    session = FakeSession()
    transport(session).finish({"eval_id": "d" * 32, "revision": 5, "status": "FINISHED"})
    url, body = session.calls[0]
    assert url.endswith("/finish")
    assert body == {"revision": 5, "status": "FINISHED"}


def test_stale_revision_becomes_a_rejection_carrying_the_watermark():
    session = FakeSession(
        [FakeResponse(409, {"status": 409, "code": "STALE_REVISION", "message": "stale", "currentRevision": 7})]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_summary(
            {
                "eval_id": "e" * 32,
                "revision": 2,
                "score": 0.5,
                "correct": 1,
                "incorrect": 0,
                "failed": 0,
                "unjudged": 0,
                "total": 1,
            }
        )
    assert excinfo.value.code is EvalErrorCode.STALE_REVISION
    assert excinfo.value.server_revision == 7


def test_revision_closed_is_distinguishable_and_carries_no_watermark():
    session = FakeSession([FakeResponse(409, {"status": 409, "code": "REVISION_CLOSED", "message": "closed"})])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish({"eval_id": "f" * 32, "revision": 9, "status": "FINISHED"})
    assert excinfo.value.code is EvalErrorCode.REVISION_CLOSED
    assert excinfo.value.server_revision is None


def test_digest_mismatch_is_terminal():
    session = FakeSession(
        [
            FakeResponse(
                409, {"status": 409, "code": "DIGEST_MISMATCH", "message": "changed", "existingDigest": "0" * 64}
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).create(create_payload(manifest_digest="1" * 64))
    assert excinfo.value.code is EvalErrorCode.DIGEST_MISMATCH
    assert excinfo.value.retryable is False


def test_unexpected_error_surfaces_as_runtime_error():
    session = FakeSession([FakeResponse(500, {"status": 500, "message": "boom"})])
    with pytest.raises(RuntimeError, match="HTTP 500"):
        transport(session).finish({"eval_id": "0" * 32, "revision": 1, "status": "FINISHED"})


def test_batch_409_with_a_codes_list_is_understood():
    """`/samples` 是批量端点：一条 409 可能带多个码，取最不可恢复的那个。"""
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "message": "mixed",
                    "codes": ["STALE_REVISION", "REVISION_CLOSED"],
                    "currentRevision": 9,
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(
            {
                "eval_id": "1" * 32,
                "revision": 2,
                "sample_id": "q_1",
                "metric": "accuracy",
                "value": 0.5,
                "judged": "correct",
            }
        )
    # REVISION_CLOSED 比 STALE_REVISION 更需要换号，优先暴露它
    assert excinfo.value.code is EvalErrorCode.REVISION_CLOSED


def test_unknown_codes_in_a_409_are_not_treated_as_known_rejections():
    session = FakeSession([FakeResponse(409, {"status": 409, "message": "?", "code": "SOMETHING_ELSE"})])
    with pytest.raises(RuntimeError, match="HTTP 409"):
        transport(session).finish({"eval_id": "2" * 32, "revision": 1, "status": "FINISHED"})


def test_absent_dataset_fields_are_omitted_not_sent_as_null():
    """服务端用 Joi：`J.string()` 收到显式 null 会 400（"datasetKey must be a string"）。"""
    session = FakeSession()
    payload = create_payload(dataset_key=None, dataset_name=None)
    transport(session).create(payload)
    body = session.calls[0][1]
    assert "datasetKey" not in body
    assert "datasetName" not in body


def test_sample_payload_carries_metric_and_drops_fields_the_schema_rejects():
    """samples 的 schema 只接受 sampleId/metric/value/judged；metric 必填。"""
    session = FakeSession()
    transport(session).log_sample(
        {
            "eval_id": "9" * 32,
            "revision": 1,
            "sample_id": "q_1",
            "metric": "accuracy",
            "value": 0.5,
            "judged": "correct",
            "output": "cat",
            "reason": "exact",
        }
    )
    sample = session.calls[0][1]["samples"][0]
    # output/reason 现在随样本走（schema 已定会加这两个键）；空值仍然不发键
    assert set(sample) == {"sampleId", "metric", "value", "judged", "output", "reason"}


def test_transport_passes_free_text_through_unchanged():
    """传输层不再裁切自由文本：超长文本在调用点就被拒绝，这里原样透传。

    若仍有超长记录到达（旧版本队列、外部写入），原样发出并让服务端 400 暴露，好过静默发出
    一个"变短但看起来正常"的版本。
    """
    session = FakeSession()
    text = "x" * 5000
    transport(session).log_sample(
        {
            "eval_id": "8" * 32,
            "revision": 1,
            "sample_id": "q_1",
            "metric": "accuracy",
            "value": 0.5,
            "judged": "incorrect",
            "output": text,
        }
    )
    assert session.calls[0][1]["samples"][0]["output"] == text


def test_empty_free_text_is_omitted_entirely():
    session = FakeSession()
    transport(session).log_sample(
        {
            "eval_id": "7" * 32,
            "revision": 1,
            "sample_id": "q_1",
            "metric": "accuracy",
            "value": 0.5,
            "judged": "correct",
        }
    )
    assert "output" not in session.calls[0][1]["samples"][0]
    assert "reason" not in session.calls[0][1]["samples"][0]


def test_extra_headers_are_sent_when_configured():
    """本地无网关的 Server 用 `Payload: {"uid": N}` 表达身份；生产环境不该由客户端造这个头。"""
    session = FakeSession()
    t = HttpEvalTransport(
        session,  # type: ignore[arg-type] - 假 Session 只实现 post
        "http://127.0.0.1:8000/api",
        username="org",
        project="proj",
        headers={"Payload": '{"uid":1}'},
    )
    t.finish({"eval_id": "3" * 32, "revision": 1, "status": "FINISHED"})
    assert session.headers_seen[0] == {"Payload": '{"uid":1}'}


def test_checkpoint_object_is_sent_inline_for_idempotent_upsert():
    """v1 的内联形态：按 (runId, step) 幂等 upsert，回包仍是 checkpointId。"""
    session = FakeSession()
    transport(session).create(create_payload(checkpoint={"step": 42, "name": "ep42", "filePath": None}))
    body = session.calls[0][1]
    assert body["checkpoint"] == {"step": 42, "name": "ep42"}  # 空值不发键
    assert "checkpointId" not in body


def test_checkpoint_cuid_still_uses_checkpoint_id():
    session = FakeSession()
    transport(session).create(create_payload(checkpoint="c" * 24))
    body = session.calls[0][1]
    assert body["checkpointId"] == "c" * 24
    assert "checkpoint" not in body


def test_empty_output_is_sent_not_swallowed():
    """`""`（输出为空）与"没给"（未上报）是两种事实，不能都在线上表现成缺键。"""
    session = FakeSession()
    transport(session).log_sample(
        {
            "eval_id": "6" * 32,
            "revision": 1,
            "sample_id": "q_005",
            "metric": "accuracy",
            "value": 0.4,
            "judged": "incorrect",
            "output": "",
            "reason": "",
        }
    )
    sample = session.calls[0][1]["samples"][0]
    assert sample["output"] == ""
    assert sample["reason"] == ""


def test_multi_metric_sends_the_full_set_and_the_explicit_primary():
    """契约：`metrics` 是全集，`primaryMetric` 是显式主指标（不是靠数组顺序）。"""
    session = FakeSession()
    transport(session).create(create_payload(metrics=["f1", "accuracy"], primary_metric="accuracy"))
    body = session.calls[0][1]
    assert body["metrics"] == ["f1", "accuracy"]  # 顺序原样，语义不靠它
    assert body["primaryMetric"] == "accuracy"  # 主指标是显式字段
    assert "metricId" not in body  # 单值入参已废弃


def test_single_metric_sends_the_set_and_omits_the_primary():
    """单指标：`metrics` 只有一个元素，`primaryMetric` 可省（无歧义）。"""
    session = FakeSession()
    transport(session).create(create_payload(metrics=["accuracy"]))
    body = session.calls[0][1]
    assert body["metrics"] == ["accuracy"]
    assert "primaryMetric" not in body
    assert "metricId" not in body


def test_house_metric_not_reported_is_typed_and_carries_the_missing_metrics():
    """House 的业务拒绝把码放在 `error` 里，且它是**确定答复**：缺项与"原样重放无效"都要能给到调用方。

    这条不能用 `RuntimeError` 糊过去——调用方要照 `missing_metrics` 补数据再封，而在补之前，
    重放同一条 finish 永远得到同一个 400。
    """
    session = FakeSession([FakeResponse(400, {"error": "METRIC_NOT_REPORTED", "metrics": ["f1"], "revision": 2})])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish({"eval_id": "5" * 32, "revision": 2, "status": "FINISHED"})
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.METRIC_NOT_REPORTED
    assert rejection.retryable is False
    assert rejection.missing_metrics == ["f1"]
    text = str(rejection)
    assert "METRIC_NOT_REPORTED" in text
    assert "f1" in text


def test_free_text_error_field_is_not_mistaken_for_a_code():
    """`error` 只在它**就是已知码**时才算码：别处它可能是自由文本。"""
    session = FakeSession([FakeResponse(400, {"error": "something went wrong", "message": "bad body"})])
    with pytest.raises(RuntimeError, match="HTTP 400"):
        transport(session).finish({"eval_id": "6" * 32, "revision": 2, "status": "FINISHED"})


def test_immutable_declaration_is_typed_and_carries_the_stored_set():
    """409 ``EVAL_METRICS_IMMUTABLE``：声明集合是写一次的，重放没有出路。

    它是终态拒绝而不是可重试冲突——同一 (evalId, 集合) 再发多少次都是同一个 409，只有调用方
    改声明才前进。所以必须抛出带码的拒绝并带上服务端记录在案的集合；文案也不能把「库里存着
    什么」说成「你漏报了什么」。
    """
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "message": "同一 evalId 已用另一组指标声明创建过",
                    "code": "EVAL_METRICS_IMMUTABLE",
                    "metrics": ["accuracy", "f1"],
                    "primaryMetric": "accuracy",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).create(create_payload(metrics=["f1"], primary_metric="f1"))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.EVAL_METRICS_IMMUTABLE
    assert rejection.retryable is False
    assert rejection.metrics == ["accuracy", "f1"]
    assert rejection.primary_metric == "accuracy"
    text = str(rejection)
    assert "accuracy" in text and "f1" in text
    assert "missing metrics" not in text


def test_terminal_state_conflict_is_typed_and_non_retryable():
    """409 ``TERMINAL_STATE_CONFLICT``：同一修订已落定为另一个终态。

    重放同一条 finish 只会再拿到同一个 409，所以它是终态拒绝而不是可重试冲突；文案要把
    「库里是什么状态、你要改成什么」写出来，调用方才知道该接受还是换更高的修订。
    """
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "message": "该修订已落定为另一个终态",
                    "code": "TERMINAL_STATE_CONFLICT",
                    "revision": 2,
                    "currentStatus": "FAILED",
                    "requestedStatus": "FINISHED",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish({"eval_id": "5" * 32, "revision": 2, "status": "FINISHED"})
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.TERMINAL_STATE_CONFLICT
    assert rejection.retryable is False
    text = str(rejection)
    assert "FAILED" in text and "FINISHED" in text and "revision 2" in text


def test_seal_in_progress_is_retryable_not_terminal():
    """409 ``SEAL_IN_PROGRESS``：另一个请求正持着相反终态的封口。

    与 ``TERMINAL_STATE_CONFLICT`` 的区别是**有没有出路**：这里等那次封口有了确定回答、重放即可，
    所以 `retryable` 必须为 True——否则调用方会把一条最终会成功的记录当废案丢掉。
    """
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "message": "该修订的相反终态正在封口中",
                    "code": "SEAL_IN_PROGRESS",
                    "revision": 1,
                    "sealingStatus": "FAILED",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish({"eval_id": "5" * 32, "revision": 1, "status": "FINISHED"})
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.SEAL_IN_PROGRESS
    assert rejection.retryable is True
    text = str(rejection)
    assert "FAILED" in text and "revision 1" in text and "replay" in text


def test_the_same_body_at_400_and_elsewhere_means_different_things():
    """同一个正文，**HTTP 状态**决定它是"确定拒绝"还是"结果未知"。

    Server 在"House 回了错修订的 METRIC_NOT_REPORTED"时把它当成未知结果，回 502 但保留原 error
    正文。若客户端只看正文，就会把"可能已经封上了"当成"确定没封上"——删掉该重放的记录，还会把
    本地封口状态回退。所以 5xx + 业务码一律只报 `OUTCOME_UNKNOWN`（可重试），不做拒绝判定。
    """
    body = {"error": "METRIC_NOT_REPORTED", "metrics": ["f1"], "revision": 1}

    at_400 = FakeSession([FakeResponse(400, dict(body))])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(at_400).finish({"eval_id": "7" * 32, "revision": 1, "status": "FINISHED"})
    assert excinfo.value.code is EvalErrorCode.METRIC_NOT_REPORTED
    assert excinfo.value.retryable is False

    for status in (502, 408, 409):
        other = FakeSession([FakeResponse(status, dict(body))])
        with pytest.raises(EvalServerRejection) as excinfo:
            transport(other).finish({"eval_id": "7" * 32, "revision": 1, "status": "FINISHED"})
        assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN, status
        assert excinfo.value.retryable is True, status
        assert "METRIC_NOT_REPORTED" in str(excinfo.value)  # 上游原话仍然带出来


def test_create_refuses_a_missing_manifest_digest_instead_of_sending_null():
    """服务端要非空 `manifestDigest`；缺失时在本地报错，而不是发 null 换一个 400。"""
    session = FakeSession()
    with pytest.raises(ValueError, match="manifest_digest"):
        transport(session).create(create_payload(manifest_digest=None))
    assert session.calls == []  # 一个请求都不该发出去


class _ApiResponse:
    def __init__(self, raw):
        self.raw = raw
        self.data = None


class _ClientLike:
    """`Client` 的形状：`request()` 是唯一入口（登录态续期就在它里面），非 2xx 抛 `ApiError`。"""

    def __init__(self, session, base_url="http://localhost:8000/api"):
        self.session = session
        self.base_url = base_url
        self.calls = []

    def request(self, method, path, **kwargs):
        self.calls.append((method, path))
        response = self.session.request(method, f"{self.base_url}/{path.lstrip('/')}", **kwargs)
        return _ApiResponse(response)


def test_client_mode_posts_through_the_client_request_entry_point():
    """走客户端时每次 POST 都经过 `Client.request()`——登录态续期与重试策略只在那里发生。"""
    client = _ClientLike(FakeSession())
    transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
    transport.finish({"eval_id": "5" * 32, "revision": 1, "status": "FINISHED"})
    assert client.calls == [("POST", "projects/alice/mnist/evals/" + "5" * 32 + "/finish")]


def test_api_error_raised_by_the_sdk_session_is_translated():
    """SDK 会话把非 2xx 抛成 `ApiError`；传输层必须取回响应按契约翻译，而不是把异常漏给调用方。"""
    from swanlab.exceptions import ApiError

    class _Raising(FakeSession):
        def request(self, method, url, **kwargs):  # noqa: ANN001
            response = FakeResponse(
                409,
                {
                    "status": 409,
                    "message": "相反终态正在封口",
                    "code": "SEAL_IN_PROGRESS",
                    "revision": 1,
                    "sealingStatus": "FAILED",
                },
            )
            raise ApiError(response, method=method, code="SEAL_IN_PROGRESS", message="相反终态正在封口")

    client = _ClientLike(_Raising())
    transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
    with pytest.raises(EvalServerRejection) as excinfo:
        transport.finish({"eval_id": "5" * 32, "revision": 1, "status": "FINISHED"})
    assert excinfo.value.code is EvalErrorCode.SEAL_IN_PROGRESS
    assert excinfo.value.retryable is True


def test_real_session_with_retry_contract_is_understood():
    """用**真的** `SessionWithRetry` 打一个真 HTTP 服务：它确实会把 400 抛成 `ApiError`，
    而传输层仍然给出带码的拒绝——这条用例证明契约是按会话类型验的，不是按替身。"""
    import json as _json
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer

    from swanlab.sdk.internal.pkg.client.session import SessionWithRetry

    class _Handler(BaseHTTPRequestHandler):
        def do_POST(self):  # noqa: N802 - http.server 的接口
            self.rfile.read(int(self.headers.get("Content-Length", 0)))
            payload = _json.dumps({"error": "METRIC_NOT_REPORTED", "metrics": ["f1"], "revision": 1}).encode()
            self.send_response(400)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        def log_message(self, format, *args):  # noqa: A002 - 与基类签名一致，仅用于静音
            return

    server = HTTPServer(("127.0.0.1", 0), _Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        session = SessionWithRetry()
        client = _ClientLike(session, base_url=f"http://127.0.0.1:{server.server_port}")
        transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
        with pytest.raises(EvalServerRejection) as excinfo:
            transport.finish({"eval_id": "5" * 32, "revision": 1, "status": "FINISHED"})
        assert excinfo.value.code is EvalErrorCode.METRIC_NOT_REPORTED
        assert excinfo.value.missing_metrics == ["f1"]
    finally:
        server.shutdown()
        server.server_close()
