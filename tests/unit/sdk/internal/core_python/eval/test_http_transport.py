"""HTTP 传输层：create 走 Server，samples / finish 直连 House 公开写路由。

用假 Session，不产生网络请求（另有一个用真实 SessionWithRetry 打本地 HTTP 的契约用例）。
"""

from __future__ import annotations

import pytest

from swanlab.sdk.internal.core_python.eval import EvalErrorCode, EvalServerRejection
from swanlab.sdk.internal.core_python.eval.errors import EvalMediaUploadError
from swanlab.sdk.internal.core_python.eval.http import HttpEvalTransport
from swanlab.sdk.internal.core_python.eval.media import MAX_AUDIO_BYTES, MAX_VIDEO_BYTES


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


EVAL_ID = "a" * 32
PROJECT_ID = "proj_cuid_1"
DATASET_VERSION_ID = "f" * 64


def transport(session, storage_session=None):
    kwargs = {"storage_session": storage_session} if storage_session is not None else {}
    return HttpEvalTransport(
        session,
        "http://localhost:8000/api",
        username="alice",
        project="mnist",
        timeout=5,
        **kwargs,
    )


def create_payload(**over):
    payload = {
        "kind": "create",
        "eval_id": EVAL_ID,
        "revision": 0,
        "run_id": "run_cuid",
        "step": 1000,
        "dataset": "mnist",
        "dataset_key": "ds_cuid",
        "dataset_name": "mnist",
        "dataset_version": "v1",
        "manifest_digest": DATASET_VERSION_ID,
        "scoring_rule": "exact_match@v1",
        "metric": "accuracy",
        "metrics": ["accuracy"],
        "primary_metric": "accuracy",
        "checkpoint": None,
        "total_samples": 100,
    }
    payload.update(over)
    return payload


def sample_payload(**over):
    payload = {
        "kind": "sample",
        "eval_id": EVAL_ID,
        "revision": 1,
        "sample_id": "q_001",
        "metric": "accuracy",
        "value": 0.9,
        "judged": "correct",
        "output": "cat",
        "reason": None,
        "project_id": PROJECT_ID,
        "dataset_version_id": DATASET_VERSION_ID,
    }
    payload.update(over)
    return payload


def finish_payload(**over):
    payload = {
        "kind": "finish",
        "eval_id": EVAL_ID,
        "revision": 5,
        "status": "FINISHED",
        "project_id": PROJECT_ID,
        "dataset_version_id": DATASET_VERSION_ID,
    }
    payload.update(over)
    return payload


# --------------------------------------------------------------------------- create（Server）


def test_create_posts_to_project_scoped_server_route():
    session = FakeSession()
    transport(session).create(create_payload())
    url, body = session.calls[0]
    assert url == "http://localhost:8000/api/projects/alice/mnist/evals"
    assert body["evalId"] == EVAL_ID
    assert body["datasetKey"] == "ds_cuid"
    assert body["manifestDigest"] == DATASET_VERSION_ID
    assert body["targetSamples"] == 100
    assert "checkpointId" not in body  # 可空字段不出现


def test_multi_metric_sends_the_full_set_and_the_explicit_primary():
    """契约：`metrics` 是全集，`primaryMetric` 是显式主指标（不是靠数组顺序）。"""
    session = FakeSession()
    transport(session).create(create_payload(metrics=["f1", "accuracy"], primary_metric="accuracy"))
    body = session.calls[0][1]
    assert body["metrics"] == ["f1", "accuracy"]  # 顺序原样，语义不靠它
    assert body["primaryMetric"] == "accuracy"  # 主指标是显式字段
    assert "metricId" not in body  # 单值入参已废弃


def test_single_metric_sends_the_set_and_omits_the_primary():
    session = FakeSession()
    transport(session).create(create_payload(metrics=["accuracy"]))
    body = session.calls[0][1]
    assert body["metrics"] == ["accuracy"]
    assert "primaryMetric" not in body
    assert "metricId" not in body


def test_absent_dataset_fields_are_omitted_not_sent_as_null():
    """服务端用 Joi：`J.string()` 收到显式 null 会 400。"""
    session = FakeSession()
    transport(session).create(create_payload(dataset_key=None, dataset_name=None))
    body = session.calls[0][1]
    assert "datasetKey" not in body
    assert "datasetName" not in body


def test_checkpoint_object_is_sent_inline_for_idempotent_upsert():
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


def test_create_refuses_a_missing_manifest_digest_instead_of_sending_null():
    session = FakeSession()
    with pytest.raises(ValueError, match="manifest_digest"):
        transport(session).create(create_payload(manifest_digest=None))
    assert session.calls == []  # 一个请求都不该发出去


def test_digest_mismatch_is_terminal():
    session = FakeSession(
        [
            FakeResponse(
                409,
                {"status": 409, "code": "DIGEST_MISMATCH", "message": "changed", "existingDigest": "0" * 64},
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).create(create_payload(manifest_digest="1" * 64))
    assert excinfo.value.code is EvalErrorCode.DIGEST_MISMATCH
    assert excinfo.value.retryable is False


def test_immutable_declaration_is_typed_and_carries_the_stored_set():
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "code": "EVAL_METRICS_IMMUTABLE",
                    "error": "EVAL_METRICS_IMMUTABLE",
                    "message": "同一 evalId 已用另一组指标声明创建过",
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


# --------------------------------------------------------------------------- samples（House）


def test_sample_posts_directly_to_house_write_route():
    session = FakeSession()
    transport(session).log_sample(sample_payload())
    url, body = session.calls[0]
    assert url == f"http://localhost:8000/api/house/eval/{EVAL_ID}/samples"
    assert body == {
        "projectId": PROJECT_ID,
        "datasetVersionId": DATASET_VERSION_ID,
        "revision": 1,
        "samples": [
            {
                "sampleId": "q_001",
                "metric": "accuracy",
                "value": 0.9,
                "judged": "correct",
                "output": "cat",
            }
        ],
    }


def test_sample_payload_carries_all_optional_fields_when_present():
    session = FakeSession()
    transport(session).log_sample(sample_payload(reason="exact"))
    sample = session.calls[0][1]["samples"][0]
    assert set(sample) == {"sampleId", "metric", "value", "judged", "output", "reason"}
    assert sample["reason"] == "exact"


def test_empty_output_is_sent_not_swallowed():
    """`""`（输出为空）与"没给"（未上报）是两种事实，不能都在线上表现成缺键。"""
    session = FakeSession()
    transport(session).log_sample(sample_payload(sample_id="q_005", output="", reason=""))
    sample = session.calls[0][1]["samples"][0]
    assert sample["output"] == ""
    assert sample["reason"] == ""


def test_empty_free_text_is_omitted_entirely():
    session = FakeSession()
    transport(session).log_sample(sample_payload(output=None, reason=None))
    sample = session.calls[0][1]["samples"][0]
    assert "output" not in sample
    assert "reason" not in sample


def test_transport_passes_free_text_through_unchanged():
    """超长文本在调用点已被拒绝；若仍到传输层（旧队列/外部写入），原样发出让 House 的 400 暴露。"""
    session = FakeSession()
    text = "x" * 5000
    transport(session).log_sample(sample_payload(output=text, judged="incorrect"))
    assert session.calls[0][1]["samples"][0]["output"] == text


def test_direct_write_refuses_when_project_id_is_missing():
    session = FakeSession()
    with pytest.raises(ValueError, match="projectId"):
        transport(session).log_sample(sample_payload(project_id=None))
    assert session.calls == []


def test_direct_write_refuses_when_dataset_version_id_is_missing():
    session = FakeSession()
    with pytest.raises(ValueError, match="datasetVersionId"):
        transport(session).log_sample(sample_payload(dataset_version_id=None))
    assert session.calls == []


def test_extra_headers_are_sent_when_configured_for_house_writes():
    """本地无网关的 House/Server 用 `Payload: {"uid": N}` 表达身份；生产由网关注入。"""
    session = FakeSession()
    t = HttpEvalTransport(
        session,  # type: ignore[arg-type] - 假 Session 只实现 post
        "http://127.0.0.1:8000/api",
        username="org",
        project="proj",
        headers={"Payload": '{"uid":1}'},
    )
    t.finish(finish_payload(revision=1))
    assert session.headers_seen[0] == {"Payload": '{"uid":1}'}
    assert session.calls[0][0] == f"http://127.0.0.1:8000/api/house/eval/{EVAL_ID}/finish"


def test_stale_revision_becomes_a_rejection_carrying_the_watermark():
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "codes": ["STALE_REVISION"],
                    "code": "STALE_REVISION",
                    "error": "STALE_REVISION",
                    "message": "stale",
                    "currentRevision": 7,
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload(revision=2))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.STALE_REVISION
    assert rejection.server_revision == 7
    # 原样重放同一条会再次 409：必须先 resync_revision() 采纳水位
    assert rejection.retryable is False
    assert rejection.next_action == "resync_revision"
    assert "currentRevision=7" in str(rejection) and "resync_revision()" in str(rejection)
    assert str(rejection).count("resync_revision()") == 1


def test_revision_closed_is_distinguishable_and_carries_no_watermark():
    session = FakeSession(
        [FakeResponse(409, {"status": 409, "code": "REVISION_CLOSED", "error": "REVISION_CLOSED", "message": "closed"})]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload(revision=9))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.REVISION_CLOSED
    assert rejection.server_revision is None
    # 修订已封口：不要重放同一条，保留的数据不会丢，调用 reopen_revision() 开 N+1
    assert rejection.retryable is False
    assert rejection.next_action == "reopen_revision"
    assert "reopen_revision()" in str(rejection)
    assert "data is kept" in str(rejection)


def test_batch_409_with_a_codes_list_is_understood():
    """批量 samples 的 409 用 `codes[]` 保留多个码：取最不可恢复的那个。"""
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
        transport(session).log_sample(sample_payload(revision=2))
    # REVISION_CLOSED 比 STALE_REVISION 更需要换号，优先暴露它
    assert excinfo.value.code is EvalErrorCode.REVISION_CLOSED


def test_terminal_state_conflict_is_typed_and_non_retryable():
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "code": "TERMINAL_STATE_CONFLICT",
                    "error": "TERMINAL_STATE_CONFLICT",
                    "message": "该修订已落定为另一个终态",
                    "revision": 2,
                    "currentStatus": "FAILED",
                    "requestedStatus": "FINISHED",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload(revision=2, status="FINISHED"))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.TERMINAL_STATE_CONFLICT
    assert rejection.retryable is False
    assert rejection.current_status == "FAILED"
    assert rejection.requested_status == "FINISHED"
    text = str(rejection)
    assert "FAILED" in text and "FINISHED" in text and "revision 2" in text


def test_declaration_mismatch_is_typed_and_carries_the_authoritative_declaration():
    session = FakeSession(
        [
            FakeResponse(
                409,
                {
                    "status": 409,
                    "code": "DECLARATION_MISMATCH",
                    "error": "DECLARATION_MISMATCH",
                    "message": "declaration mismatch",
                    "projectId": "authoritative_project",
                    "datasetVersionId": "authoritative_digest",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload(project_id="wrong_project"))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.DECLARATION_MISMATCH
    assert rejection.retryable is False
    assert rejection.declared_project_id == "authoritative_project"
    assert rejection.declared_dataset_version_id == "authoritative_digest"
    assert "authoritative_project" in str(rejection)


# --------------------------------------------------------------------------- finish（House）


def test_finish_posts_directly_to_house_write_route_with_scope_and_status():
    session = FakeSession()
    transport(session).finish(finish_payload())
    url, body = session.calls[0]
    assert url == f"http://localhost:8000/api/house/eval/{EVAL_ID}/finish"
    assert body == {
        "projectId": PROJECT_ID,
        "datasetVersionId": DATASET_VERSION_ID,
        "revision": 5,
        "status": "FINISHED",
    }


def test_finish_failed_is_sent_verbatim():
    session = FakeSession()
    transport(session).finish(finish_payload(status="FAILED", revision=0))
    body = session.calls[0][1]
    assert body["status"] == "FAILED"
    assert body["revision"] == 0


def test_house_metric_not_reported_is_typed_and_carries_the_missing_metrics():
    session = FakeSession(
        [
            FakeResponse(
                400,
                {
                    "code": "METRIC_NOT_REPORTED",
                    "error": "METRIC_NOT_REPORTED",
                    "message": "missing metrics",
                    "metrics": ["f1"],
                    "revision": 2,
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload(revision=2))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.METRIC_NOT_REPORTED
    assert rejection.retryable is False
    assert rejection.missing_metrics == ["f1"]
    text = str(rejection)
    assert "METRIC_NOT_REPORTED" in text
    assert "f1" in text


def test_metric_not_declared_is_typed_and_carries_the_undeclared_metrics():
    session = FakeSession(
        [
            FakeResponse(
                400,
                {
                    "code": "METRIC_NOT_DECLARED",
                    "error": "METRIC_NOT_DECLARED",
                    "message": "metric not declared",
                    "metrics": ["f1"],
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload(metric="f1"))
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.METRIC_NOT_DECLARED
    assert rejection.retryable is False
    assert rejection.undeclared_metrics == ["f1"]
    assert "f1" in str(rejection)


def test_revision_has_no_samples_is_typed():
    session = FakeSession(
        [
            FakeResponse(
                400,
                {
                    "code": "REVISION_HAS_NO_SAMPLES",
                    "error": "REVISION_HAS_NO_SAMPLES",
                    "message": "no samples",
                    "latestSampleRev": 0,
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload(revision=1))
    assert excinfo.value.code is EvalErrorCode.REVISION_HAS_NO_SAMPLES
    assert excinfo.value.latest_sample_revision == 0
    assert excinfo.value.retryable is False


def test_invalid_sample_and_output_too_long_are_typed():
    session = FakeSession(
        [
            FakeResponse(
                400,
                {"code": "INVALID_SAMPLE", "error": "INVALID_SAMPLE", "message": "bad sample"},
            ),
            FakeResponse(
                400,
                {"code": "OUTPUT_TOO_LONG", "error": "OUTPUT_TOO_LONG", "message": "too long", "maxLen": 4096},
            ),
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload())
    assert excinfo.value.code is EvalErrorCode.INVALID_SAMPLE
    assert excinfo.value.retryable is False
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload(sample_id="q_2"))
    assert excinfo.value.code is EvalErrorCode.OUTPUT_TOO_LONG
    assert "maxLen=4096" in str(excinfo.value)


def test_eval_not_declared_is_typed_404():
    session = FakeSession(
        [
            FakeResponse(
                404,
                {"code": "EVAL_NOT_DECLARED", "error": "EVAL_NOT_DECLARED", "message": "eval not declared"},
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload())
    assert excinfo.value.code is EvalErrorCode.EVAL_NOT_DECLARED
    assert excinfo.value.retryable is False


def test_eval_busy_503_is_typed_and_retryable():
    session = FakeSession(
        [
            FakeResponse(
                503,
                {
                    "code": "EVAL_BUSY",
                    "error": "EVAL_BUSY",
                    "message": "could not acquire eval write lock",
                },
            )
        ]
    )
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample_payload())
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.EVAL_BUSY
    assert rejection.retryable is True
    assert rejection.next_action == "retry"
    assert "retry flush() later" in str(rejection)


def test_media_rejections_are_typed_and_carry_the_sample_id():
    session = FakeSession(
        [
            FakeResponse(
                400,
                {
                    "error": "INVALID_MEDIA",
                    "message": "name exceeds 256 bytes",
                    "sample": "q_001",
                    "field": "input",
                    "index": 0,
                },
            ),
            FakeResponse(
                400,
                {
                    "code": "MEDIA_OBJECT_INVALID",
                    "error": "MEDIA_OBJECT_INVALID",
                    "message": "object not found",
                    "sample": "q_001",
                    "field": "input",
                    "index": 0,
                    "key": "eval-media/proj_cuid_1/eval/q.png",
                },
            ),
            FakeResponse(
                503,
                {
                    "code": "MEDIA_STORAGE_UNAVAILABLE",
                    "error": "MEDIA_STORAGE_UNAVAILABLE",
                    "message": "object storage unavailable",
                },
            ),
        ]
    )

    sample = sample_payload(media={"input": []})
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample)
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.INVALID_MEDIA
    assert rejection.retryable is False
    assert rejection.sample_id == "q_001"
    assert "INVALID_MEDIA" in str(rejection) and "q_001" in str(rejection)

    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample)
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.MEDIA_OBJECT_INVALID
    assert rejection.retryable is False
    assert rejection.sample_id == "q_001"
    assert "MEDIA_OBJECT_INVALID" in str(rejection) and "q_001" in str(rejection)

    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).log_sample(sample)
    rejection = excinfo.value
    assert rejection.code is EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE
    assert rejection.retryable is True
    assert rejection.next_action == "retry"
    assert rejection.sample_id == "q_001"
    assert "MEDIA_STORAGE_UNAVAILABLE" in str(rejection)
    assert "retry flush() later" in str(rejection)


# --------------------------------------------------------------------------- error translation


def test_unexpected_error_surfaces_as_runtime_error():
    session = FakeSession([FakeResponse(500, {"status": 500, "message": "boom"})])
    with pytest.raises(RuntimeError, match="HTTP 500"):
        transport(session).finish(finish_payload(revision=1))


def test_unknown_codes_in_a_409_are_not_treated_as_known_rejections():
    session = FakeSession([FakeResponse(409, {"status": 409, "message": "?", "code": "SOMETHING_ELSE"})])
    with pytest.raises(RuntimeError, match="HTTP 409"):
        transport(session).finish(finish_payload(revision=1))


def test_free_text_error_field_is_not_mistaken_for_a_code():
    """`error` 只在它**就是已知码**时才算码：别处它可能是自由文本。"""
    session = FakeSession([FakeResponse(400, {"error": "something went wrong", "message": "bad body"})])
    with pytest.raises(RuntimeError, match="HTTP 400"):
        transport(session).finish(finish_payload(revision=2))


def test_the_same_body_at_400_and_elsewhere_means_different_things():
    """同一个正文，**HTTP 状态**决定它是"确定拒绝"还是"结果未知"。"""
    body = {"code": "METRIC_NOT_REPORTED", "error": "METRIC_NOT_REPORTED", "metrics": ["f1"], "revision": 1}

    at_400 = FakeSession([FakeResponse(400, dict(body))])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(at_400).finish(finish_payload(revision=1))
    assert excinfo.value.code is EvalErrorCode.METRIC_NOT_REPORTED
    assert excinfo.value.retryable is False

    for status in (502, 408, 409):
        other = FakeSession([FakeResponse(status, dict(body))])
        with pytest.raises(EvalServerRejection) as excinfo:
            transport(other).finish(finish_payload(revision=1))
        assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN, status
        assert excinfo.value.retryable is True, status
        assert excinfo.value.next_action == "retry", status
        text = str(excinfo.value)
        assert "METRIC_NOT_REPORTED" in text  # 上游原话仍然带出来
        assert "retry flush() later" in text
        assert text.count("the server did not confirm the outcome") == 1


def test_summary_and_sealing_codes_are_gone():
    """新写契约不再有 summary 调用，也没有封口中间态码。"""
    assert not hasattr(HttpEvalTransport, "log_summary")
    assert not hasattr(EvalErrorCode, "SEAL_IN_PROGRESS")


# code -> (retryable, next_action, hint cue expected in message when not already present)
_RECOVERY_TABLE = {
    EvalErrorCode.STALE_REVISION: (False, "resync_revision", "resync_revision()"),
    EvalErrorCode.REVISION_CLOSED: (False, "reopen_revision", "reopen_revision()"),
    EvalErrorCode.DIGEST_MISMATCH: (False, "fix_manifest_digest", "replaying the same record will not succeed"),
    EvalErrorCode.EVAL_METRICS_IMMUTABLE: (False, "fix_declaration", "declared metrics are fixed per evalId"),
    EvalErrorCode.TERMINAL_STATE_CONFLICT: (False, "adopt_server_status", "adopt the server's currentStatus"),
    EvalErrorCode.METRIC_NOT_REPORTED: (False, "report_missing_metrics", "report the missing metrics"),
    EvalErrorCode.METRIC_NOT_DECLARED: (False, "fix_metric", "use a metric declared"),
    EvalErrorCode.REVISION_HAS_NO_SAMPLES: (False, "report_samples", "report samples first"),
    EvalErrorCode.EVAL_NOT_DECLARED: (False, "create_eval", "ensure the evaluation was created"),
    EvalErrorCode.DECLARATION_MISMATCH: (False, "fix_declaration", "align project_id/dataset_version"),
    EvalErrorCode.INVALID_SAMPLE: (False, "fix_sample", "fix this sample"),
    EvalErrorCode.OUTPUT_TOO_LONG: (False, "shorten_output", "shorten output/reason"),
    EvalErrorCode.INVALID_MEDIA: (False, "fix_media", "fix this media reference"),
    EvalErrorCode.MEDIA_OBJECT_INVALID: (False, "fix_media", "fix or re-upload"),
    EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE: (True, "retry", "retry flush() later"),
    EvalErrorCode.EVAL_BUSY: (True, "retry", "retry flush() later"),
    EvalErrorCode.OUTCOME_UNKNOWN: (True, "retry", "retry flush() later"),
}


def test_every_error_code_pins_retryable_and_next_action():
    """完整对照表：只有“同一条记录原样重放可能成功”的码为 retryable，下一步动作由码唯一决定。"""
    assert set(_RECOVERY_TABLE) == set(EvalErrorCode)
    retryable_codes = {code for code, (retryable, _, _) in _RECOVERY_TABLE.items() if retryable}
    assert retryable_codes == {
        EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE,
        EvalErrorCode.EVAL_BUSY,
        EvalErrorCode.OUTCOME_UNKNOWN,
    }
    for code, (retryable, next_action, cue) in _RECOVERY_TABLE.items():
        rejection = EvalServerRejection(code, message="server said no")
        assert rejection.retryable is retryable, code
        assert rejection.next_action == next_action, code
        text = str(rejection)
        assert code.value in text
        assert cue in text, (code, text)
        # 只补一次：已经带指引的消息不再追加同一段提示
        with_cue = EvalServerRejection(code, message=f"server said no: {cue}")
        assert str(with_cue).count(cue) == 1, code


def test_recovery_hint_is_appended_once_and_keeps_structured_diagnostics():
    """文案回归：缺指引时补上，已有指引时不重复；原有诊断字段不丢。"""
    closed = EvalServerRejection(EvalErrorCode.REVISION_CLOSED, message="revision is sealed")
    assert str(closed).startswith("REVISION_CLOSED: revision is sealed")
    assert closed.retryable is False
    assert closed.next_action == "reopen_revision"
    assert "your data is kept" in str(closed) and "do not replay this record" in str(closed)
    assert str(closed).count("reopen_revision()") == 1

    stale_already = EvalServerRejection(
        EvalErrorCode.STALE_REVISION,
        server_revision=7,
        message="STALE_REVISION: stale (currentRevision=7; adopt it with resync_revision() before replaying)",
    )
    assert "currentRevision=7" in str(stale_already)
    assert "adopt it with resync_revision()" in str(stale_already)
    assert str(stale_already).count("resync_revision()") == 1  # 原文已有指引，不再追加
    assert stale_already.next_action == "resync_revision"

    busy = EvalServerRejection(EvalErrorCode.EVAL_BUSY, message="could not acquire eval write lock")
    assert busy.retryable is True and busy.next_action == "retry"
    assert "the record is kept" in str(busy) and "retry flush() later" in str(busy)

    unknown = EvalServerRejection(
        EvalErrorCode.OUTCOME_UNKNOWN,
        message="HTTP 502: not the contracted status; the server did not confirm the outcome, so this record must be replayed",
    )
    assert str(unknown).count("the server did not confirm the outcome") == 1
    assert "the record is kept" in str(unknown) and "retry flush() later" in str(unknown)
    assert unknown.retryable is True and unknown.next_action == "retry"


class _NonJsonResponse:
    """2xx 但响应体不是 JSON（网关/反代 HTML 页等）。"""

    def __init__(self, status_code=200):
        self.status_code = status_code
        self.url = "http://fake.test/request"

    def json(self):
        raise ValueError("not json")


def test_2xx_non_json_is_outcome_unknown_and_retryable():
    """2xx 不是确认：没有可解析的 JSON 对象时不能当作 ack，记录必须保留、按结果未知重放。"""
    calls = (
        lambda t: t.create(create_payload()),
        lambda t: t.log_sample(sample_payload()),
        lambda t: t.finish(finish_payload(revision=1)),
    )
    for call in calls:
        session = FakeSession([_NonJsonResponse(200)])
        with pytest.raises(EvalServerRejection) as excinfo:
            call(transport(session))
        assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN
        assert excinfo.value.retryable is True
        assert excinfo.value.next_action == "retry"
        assert "not a JSON object" in str(excinfo.value)
        assert "retry flush() later" in str(excinfo.value)


@pytest.mark.parametrize("body", ["ok", [], 3])
def test_2xx_json_that_is_not_an_object_is_not_an_ack(body):
    session = FakeSession([FakeResponse(200, body)])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload(revision=1))
    assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN
    assert excinfo.value.retryable is True


def test_2xx_non_json_keeps_the_queued_records_and_local_state(tmp_path):
    """端到端队列语义：200 HTML 不是 ack——flush() 抛可重试的 OUTCOME_UNKNOWN，三条记录原样保留。"""
    from swanlab.sdk.internal.core_python.eval import EvalRun

    session = FakeSession([_NonJsonResponse(200), _NonJsonResponse(200), _NonJsonResponse(200)])
    run = EvalRun(
        run_id="r",
        step=1,
        dataset="d",
        dataset_version="v1",
        scoring_rule="r@v1",
        metric="acc",
        manifest_digest="a" * 64,
        project_id="p1",
        state_dir=tmp_path,
        transport=transport(session),
    )
    run.log_sample(sample_id="q1", value=1.0, judged="correct")
    run.finish()
    assert run.pending == 3

    with pytest.raises(EvalServerRejection) as excinfo:
        run.flush()
    assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN
    assert excinfo.value.retryable is True
    assert run.pending == 3
    assert [r.kind for r in run._queue.pending()] == ["create", "sample", "finish"]
    assert len(session.calls) == 1  # 第一条就没得到确认，后面的记录没有发出去


# --------------------------------------------------------------------------- client mode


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


def test_client_mode_posts_create_sample_finish_through_the_client_request_entry_point():
    """走客户端时每次 POST 都经过 `Client.request()`——登录态续期与重试策略只在那里发生。"""
    client = _ClientLike(FakeSession())
    transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
    transport.create(create_payload())
    transport.log_sample(sample_payload())
    transport.finish(finish_payload(revision=1))
    assert client.calls == [
        ("POST", "projects/alice/mnist/evals"),
        ("POST", f"house/eval/{EVAL_ID}/samples"),
        ("POST", f"house/eval/{EVAL_ID}/finish"),
    ]


def test_api_error_raised_by_the_sdk_session_is_translated():
    """SDK 会话把非 2xx 抛成 `ApiError`；传输层必须取回响应按契约翻译，而不是把异常漏给调用方。"""
    from swanlab.exceptions import ApiError

    class _Raising(FakeSession):
        def request(self, method, url, **kwargs):  # noqa: ANN001
            response = FakeResponse(
                409,
                {
                    "status": 409,
                    "code": "TERMINAL_STATE_CONFLICT",
                    "error": "TERMINAL_STATE_CONFLICT",
                    "message": "该修订已是另一个终态",
                    "revision": 1,
                    "currentStatus": "FAILED",
                    "requestedStatus": "FINISHED",
                },
            )
            raise ApiError(response, method=method, code="TERMINAL_STATE_CONFLICT", message="conflict")

    client = _ClientLike(_Raising())
    transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
    with pytest.raises(EvalServerRejection) as excinfo:
        transport.finish(finish_payload(revision=1))
    assert excinfo.value.code is EvalErrorCode.TERMINAL_STATE_CONFLICT
    assert excinfo.value.retryable is False


def test_real_session_with_retry_contract_is_understood():
    """用真的 `SessionWithRetry` 打一个真 HTTP 服务：它确实会把 400 抛成 `ApiError`，
    而传输层仍然给出带码的拒绝——按会话类型验契约，不是按替身。"""
    import json as _json
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer

    from swanlab.sdk.internal.pkg.client.session import SessionWithRetry

    seen_paths: list[str] = []

    class _Handler(BaseHTTPRequestHandler):
        def do_POST(self):  # noqa: N802 - http.server 的接口
            seen_paths.append(self.path)
            self.rfile.read(int(self.headers.get("Content-Length", 0)))
            payload = _json.dumps(
                {
                    "code": "METRIC_NOT_REPORTED",
                    "error": "METRIC_NOT_REPORTED",
                    "message": "missing metrics",
                    "metrics": ["f1"],
                    "revision": 1,
                }
            ).encode()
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
            transport.finish(finish_payload(revision=1))
        assert excinfo.value.code is EvalErrorCode.METRIC_NOT_REPORTED
        assert excinfo.value.missing_metrics == ["f1"]
        assert seen_paths == [f"/house/eval/{EVAL_ID}/finish"]
    finally:
        server.shutdown()
        server.server_close()


def test_create_samples_finish_flow_through_a_local_fake_gateway_with_retry(tmp_path):
    """本地可控 HTTP 假网关：create 打 Server 路径、samples/finish 打 House 路径；
    样本第一次连接被断开 → 记录留在队列，下一次 flush 原样重放并成功。"""
    import json as _json
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer

    from swanlab.sdk.internal.core_python.eval import EvalRun
    from swanlab.sdk.internal.pkg.client.session import SessionWithRetry

    requests_seen: list[tuple[str, dict]] = []
    dropped_once = {"value": False}

    class _Handler(BaseHTTPRequestHandler):
        def do_POST(self):  # noqa: N802 - http.server 的接口
            body = _json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))) or b"{}")
            requests_seen.append((self.path, body))
            if self.path.endswith(f"/house/eval/{EVAL_ID}/samples") and not dropped_once["value"]:
                dropped_once["value"] = True
                self.connection.close()  # 模拟断网/连接中断：没有响应
                return
            if self.path == "/api/projects/alice/mnist/evals":
                payload = _json.dumps({"evalId": EVAL_ID}).encode()
                status = 201
            elif self.path == f"/api/house/eval/{EVAL_ID}/samples":
                payload = _json.dumps({"accepted": 1, "idempotent": 0, "contested": 0, "rejected": 0}).encode()
                status = 200
            elif self.path == f"/api/house/eval/{EVAL_ID}/finish":
                payload = _json.dumps(
                    {
                        "revision": body["revision"],
                        "status": body["status"],
                        "completed": True,
                        "publishedRevision": body["revision"],
                        "finishedAt": "2026-12-16T09:00:00Z",
                    }
                ).encode()
                status = 200
            else:  # pragma: no cover - 路径错了就该在这里暴露
                payload = b"{}"
                status = 404
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        def log_message(self, format, *args):  # noqa: A002 - 与基类签名一致，仅用于静音
            return

    server = HTTPServer(("127.0.0.1", 0), _Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        client = _ClientLike(SessionWithRetry(), base_url=f"http://127.0.0.1:{server.server_port}/api")
        t = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
        run = EvalRun(
            run_id="run_cuid",
            step=42,
            dataset="mnist",
            dataset_version="v1",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            manifest_digest=DATASET_VERSION_ID,
            project_id=PROJECT_ID,
            eval_id=EVAL_ID,
            state_dir=tmp_path,
            transport=t,
        )
        run.log_sample(sample_id="q_1", value=1.0, judged="correct", output="42")
        run.finish()

        # 第一次：create 成功，sample 连接被断开 → 记录保留（create 已出队，sample+finish 还在）
        assert run.flush() == 1
        assert [r.kind for r in run._queue.pending()] == ["sample", "finish"]
        # 第二次：sample 原样重放成功，finish 成功
        assert run.flush() == 2
        assert run.pending == 0
        assert run.state == "FINISHED"
        paths = [p for p, _ in requests_seen]
        assert paths == [
            "/api/projects/alice/mnist/evals",
            f"/api/house/eval/{EVAL_ID}/samples",  # 断连那次
            f"/api/house/eval/{EVAL_ID}/samples",  # 重放
            f"/api/house/eval/{EVAL_ID}/finish",
        ]
        create_body = requests_seen[0][1]
        assert create_body["evalId"] == EVAL_ID
        assert create_body["manifestDigest"] == DATASET_VERSION_ID
        assert create_body["metrics"] == ["accuracy"]
        sample_bodies = [b for p, b in requests_seen if p.endswith("/samples")]
        assert sample_bodies[0] == sample_bodies[1]  # 重放同一条记录，字节形状一致
        assert sample_bodies[0] == {
            "projectId": PROJECT_ID,
            "datasetVersionId": DATASET_VERSION_ID,
            "revision": 1,
            "samples": [{"sampleId": "q_1", "metric": "accuracy", "value": 1.0, "judged": "correct", "output": "42"}],
        }
        finish_body = requests_seen[-1][1]
        assert finish_body == {
            "projectId": PROJECT_ID,
            "datasetVersionId": DATASET_VERSION_ID,
            "revision": 1,
            "status": "FINISHED",
        }
    finally:
        server.shutdown()
        server.server_close()


class FakeStorageResponse:
    def __init__(self, status_code=204):
        self.status_code = status_code


class FakeStorageSession:
    def __init__(self, *responses):
        self.calls: list[dict] = []
        self._responses = list(responses or [FakeStorageResponse()])

    def post(self, url, *, data, files, timeout):  # noqa: ANN001 - requests 的签名
        self.calls.append({"url": url, "data": data, "files": files, "timeout": timeout})
        return self._responses.pop(0) if self._responses else FakeStorageResponse()


def test_upload_media_requests_a_post_policy_and_posts_the_form_unmodified():
    policy = {
        "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-generated.png",
        "url": "https://storage.test/private-bucket",
        "fields": {
            "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-generated.png",
            "Content-Type": "image/png",
            "policy": "signed-policy",
            "x-amz-signature": "sig",
        },
    }
    gateway = FakeSession([FakeResponse(200, policy)])
    storage = FakeStorageSession(FakeStorageResponse(204))
    t = transport(gateway, storage)
    data = b"\x89PNG\r\n\x1a\n" + b"x" * 32
    key = t.upload_media(
        {
            "project_id": PROJECT_ID,
            "eval_id": EVAL_ID,
            "mime_type": "image/png",
            "size": len(data),
            "name": "input.png",
            "data": data,
        }
    )
    assert key == policy["key"]
    assert gateway.calls == [
        (
            f"http://localhost:8000/api/projects/alice/mnist/evals/{EVAL_ID}/media/presign",
            {"mimeType": "image/png", "size": len(data)},
        )
    ]
    assert len(storage.calls) == 1
    assert storage.calls[0]["url"] == policy["url"]
    assert storage.calls[0]["data"] == policy["fields"]  # 不改服务端固定的策略字段
    assert storage.calls[0]["files"] == {"file": ("input.png", data, "image/png")}


def test_upload_media_supports_audio_and_video_and_enforces_their_limits():
    for mime_type, extension, limit in (
        ("audio/mpeg", "mp3", MAX_AUDIO_BYTES),
        ("audio/wav", "wav", MAX_AUDIO_BYTES),
        ("video/mp4", "mp4", MAX_VIDEO_BYTES),
        ("video/webm", "webm", MAX_VIDEO_BYTES),
    ):
        policy = {
            "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-generated.{extension}",
            "url": "https://storage.test/private-bucket",
            "fields": {"key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-generated.{extension}"},
        }
        gateway = FakeSession([FakeResponse(200, policy)])
        storage = FakeStorageSession(FakeStorageResponse(204))
        t = transport(gateway, storage)
        data = b"x" * 16
        key = t.upload_media(
            {
                "project_id": PROJECT_ID,
                "eval_id": EVAL_ID,
                "mime_type": mime_type,
                "size": len(data),
                "data": data,
            }
        )
        assert key == policy["key"]
        assert gateway.calls == [
            (
                f"http://localhost:8000/api/projects/alice/mnist/evals/{EVAL_ID}/media/presign",
                {"mimeType": mime_type, "size": len(data)},
            )
        ]
        assert storage.calls[0]["files"] == {"file": (f"media.{extension}", data, mime_type)}

        rejected_gateway = FakeSession()
        rejected_storage = FakeStorageSession()
        with pytest.raises(ValueError, match="exceeds"):
            transport(rejected_gateway, rejected_storage).upload_media(
                {
                    "project_id": PROJECT_ID,
                    "eval_id": EVAL_ID,
                    "mime_type": mime_type,
                    "size": limit + 1,
                    "data": b"",
                }
            )
        assert rejected_gateway.calls == [] and rejected_storage.calls == []


def test_upload_media_rejects_unsupported_mime_before_network():
    gateway = FakeSession()
    storage = FakeStorageSession()
    with pytest.raises(ValueError, match="unsupported media mimeType"):
        transport(gateway, storage).upload_media(
            {
                "project_id": PROJECT_ID,
                "eval_id": EVAL_ID,
                "mime_type": "audio/ogg",
                "size": 4,
                "data": b"OggS",
            }
        )
    assert gateway.calls == [] and storage.calls == []


def test_upload_media_classifies_storage_failures_as_retryable_or_not():
    policy = {
        "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png",
        "url": "https://storage.test/bucket",
        "fields": {"key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png"},
    }
    request = {
        "project_id": PROJECT_ID,
        "eval_id": EVAL_ID,
        "mime_type": "image/png",
        "size": 8,
        "data": b"\x89PNG\r\n\x1a\n",
    }
    for status, retryable in ((503, True), (400, False), (403, False)):
        t = transport(
            FakeSession([FakeResponse(200, policy)]),
            FakeStorageSession(FakeStorageResponse(status)),
        )
        with pytest.raises(EvalMediaUploadError) as excinfo:
            t.upload_media(request)
        assert excinfo.value.retryable is retryable


def test_presign_failures_are_classified_and_never_touch_storage():
    request = {
        "project_id": PROJECT_ID,
        "eval_id": EVAL_ID,
        "mime_type": "image/png",
        "size": 8,
        "data": b"\x89PNG\r\n\x1a\n",
    }
    for status, retryable in (
        (400, False),
        (401, False),
        (403, False),
        (404, False),
        (501, False),
        (408, True),
        (429, True),
        (502, True),
        (503, True),
    ):
        storage = FakeStorageSession()
        t = transport(
            FakeSession([FakeResponse(status, {"code": "MEDIA_UPLOAD_UNSUPPORTED", "message": "nope"})]),
            storage,
        )
        with pytest.raises(EvalMediaUploadError) as excinfo:
            t.upload_media(request)
        assert excinfo.value.retryable is retryable
        assert storage.calls == []


def test_sample_writes_only_house_media_refs_not_local_or_signed_data():
    session = FakeSession([FakeResponse(200)])
    media = {
        "input": [
            {
                "local_file": f"media/{EVAL_ID}/local.png",
                "mime_type": "image/png",
                "size": 123,
                "width": 32,
                "height": 16,
                "name": "input.png",
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png",
                "url": "https://storage.test/signed",
                "fields": {"policy": "signed"},
            }
        ],
        "output": [],
    }
    transport(session).log_sample(sample_payload(media=media))
    body = session.calls[0][1]
    assert body["samples"][0]["media"] == {
        "input": [
            {
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png",
                "mimeType": "image/png",
                "width": 32,
                "height": 16,
                "name": "input.png",
            }
        ],
        "output": [],
    }
    assert "local_file" not in str(body)
    assert "signed" not in str(body)


def test_sample_preserves_mixed_media_order_and_audio_video_refs():
    session = FakeSession([FakeResponse(200)])
    media = {
        "input": [
            {
                "local_file": f"media/{EVAL_ID}/one.png",
                "mime_type": "image/png",
                "size": 123,
                "width": 32,
                "height": 16,
                "name": "input.png",
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png",
            },
            {
                "local_file": f"media/{EVAL_ID}/two.mp3",
                "mime_type": "audio/mpeg",
                "size": 456,
                "name": "clip.mp3",
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/two.mp3",
            },
            {
                "local_file": f"media/{EVAL_ID}/three.mp4",
                "mime_type": "video/mp4",
                "size": 789,
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/three.mp4",
            },
        ],
        "output": [],
    }
    transport(session).log_sample(sample_payload(media=media))
    body = session.calls[0][1]
    assert body["samples"][0]["media"] == {
        "input": [
            {
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/one.png",
                "mimeType": "image/png",
                "width": 32,
                "height": 16,
                "name": "input.png",
            },
            {
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/two.mp3",
                "mimeType": "audio/mpeg",
                "name": "clip.mp3",
            },
            {
                "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/three.mp4",
                "mimeType": "video/mp4",
            },
        ],
        "output": [],
    }
    assert "local_file" not in str(body)
    assert "size" not in str(body)


def test_sample_refuses_to_write_a_media_reference_before_upload():
    session = FakeSession([FakeResponse(200)])
    with pytest.raises(ValueError, match="no uploaded key"):
        transport(session).log_sample(sample_payload(media={"input": [{"mime_type": "image/png"}]}))
    assert session.calls == []


def test_media_upload_real_session_policy_then_multipart_then_sample(tmp_path):
    """真实 Session + 本地 HTTP：POST policy 表单上传成功后才写 House 引用；503 后重新领 policy。"""
    import json as _json
    import struct
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer

    from swanlab.sdk.internal.core_python.eval import EvalRun
    from swanlab.sdk.internal.pkg.client.session import SessionWithRetry

    png = (
        b"\x89PNG\r\n\x1a\n"
        + struct.pack(">I", 13)
        + b"IHDR"
        + struct.pack(">IIBBBBB", 32, 16, 8, 2, 0, 0, 0)
        + b"\x00\x00\x00\x00"
    )
    state = {"presigns": 0, "storage_fail_once": True}
    requests_seen: list[tuple[str, bytes, dict]] = []
    storage_forms: list[tuple[bytes, str]] = []

    class _Handler(BaseHTTPRequestHandler):
        def do_POST(self):  # noqa: N802 - http.server 的接口
            length = int(self.headers.get("Content-Length", 0))
            raw = self.rfile.read(length)
            requests_seen.append((self.path, raw, dict(self.headers)))
            if self.path == "/api/projects/alice/mnist/evals":
                self._reply(201, {"evalId": EVAL_ID})
                return
            if self.path == f"/api/projects/alice/mnist/evals/{EVAL_ID}/media/presign":
                state["presigns"] += 1
                key = f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-{state['presigns']}.png"
                self._reply(
                    200,
                    {
                        "key": key,
                        "url": f"http://127.0.0.1:{state['port']}/storage/private",
                        "fields": {
                            "key": key,
                            "Content-Type": "image/png",
                            "policy": "signed-policy",
                        },
                    },
                )
                return
            if self.path == "/storage/private":
                if state["storage_fail_once"]:
                    state["storage_fail_once"] = False
                    self._reply(503, {})
                    return
                storage_forms.append((raw, self.headers.get("Content-Type", "")))
                self._reply(204, {})
                return
            if self.path == f"/api/house/eval/{EVAL_ID}/samples":
                self._reply(200, {"accepted": 1})
                return
            self._reply(404, {})

        def _reply(self, status, body):
            payload = _json.dumps(body).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            if status != 204:
                self.wfile.write(payload)

        def log_message(self, format, *args):  # noqa: A002 - 静音
            return

    server = HTTPServer(("127.0.0.1", 0), _Handler)
    state["port"] = server.server_port
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        client = _ClientLike(SessionWithRetry(), base_url=f"http://127.0.0.1:{server.server_port}/api")
        transport = HttpEvalTransport.from_client(client, username="alice", project="mnist", timeout=5)
        run = EvalRun(
            run_id="run_cuid",
            step=1,
            dataset="mnist",
            dataset_version="v1",
            scoring_rule="exact_match@v1",
            metric="accuracy",
            manifest_digest=DATASET_VERSION_ID,
            project_id=PROJECT_ID,
            eval_id=EVAL_ID,
            state_dir=tmp_path,
            transport=transport,
        )
        run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png]})
        assert run.flush() == 1  # create 成功，存储 503 让 sample 留队
        pending = run._queue.pending()
        assert [r.kind for r in pending] == ["sample"]
        assert "key" not in pending[0].payload["media"]["input"][0]
        assert run.flush() == 1
        assert run.pending == 0
        assert state["presigns"] == 2  # 每次上传尝试都重新领取 policy
        presign_bodies = [
            _json.loads(raw) for path, raw, _ in requests_seen if path.endswith(f"/evals/{EVAL_ID}/media/presign")
        ]
        assert presign_bodies == [
            {"mimeType": "image/png", "size": len(png)},
            {"mimeType": "image/png", "size": len(png)},
        ]
        assert len(storage_forms) == 1
        form_body, content_type = storage_forms[0]
        assert content_type.startswith("multipart/form-data; boundary=")
        assert b'name="policy"' in form_body and b"signed-policy" in form_body
        assert b'name="Content-Type"' in form_body and b"image/png" in form_body
        assert b'name="key"' in form_body
        assert b"server-2.png" in form_body
        assert b'name="file"' in form_body and png in form_body
        sample_body = _json.loads(
            [raw for path, raw, _ in requests_seen if path.endswith(f"/house/eval/{EVAL_ID}/samples")][0]
        )
        assert sample_body["samples"][0]["media"] == {
            "input": [
                {
                    "key": f"eval-media/{PROJECT_ID}/{EVAL_ID}/server-2.png",
                    "mimeType": "image/png",
                    "width": 32,
                    "height": 16,
                }
            ]
        }
    finally:
        server.shutdown()
        server.server_close()
