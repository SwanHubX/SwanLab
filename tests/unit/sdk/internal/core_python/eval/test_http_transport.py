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

    def json(self):
        return self._body


class FakeSession:
    def __init__(self, responses=None):
        self.calls: list[tuple[str, dict]] = []
        self._responses = list(responses or [])

    def post(self, url, json=None, timeout=None):  # noqa: A002 - requests 的签名
        self.calls.append((url, json or {}))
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
    assert url == "http://localhost:8000/api/evals/" + "b" * 32 + "/summary"
    assert body == {
        "revision": 3,
        "score": 0.82,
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


def test_free_text_is_truncated_not_dropped():
    """超限截断后仍然发送：诊断文本被截断有用，丢掉整条样本会丢分数。"""
    from swanlab.sdk.internal.core_python.eval.http import FREE_TEXT_LIMIT

    session = FakeSession()
    long_text = "x" * (FREE_TEXT_LIMIT + 500)
    transport(session).log_sample(
        {
            "eval_id": "8" * 32,
            "revision": 1,
            "sample_id": "q_1",
            "metric": "accuracy",
            "value": 0.5,
            "judged": "incorrect",
            "output": long_text,
            "reason": "short reason",
        }
    )
    sample = session.calls[0][1]["samples"][0]
    assert len(sample["output"]) <= FREE_TEXT_LIMIT
    assert sample["output"]  # 仍然发了内容，不是空串也不是被丢掉
    assert sample["reason"] == "short reason"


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
