"""HTTP 传输层：create / status 走 Server，aggregate / samples 直连 House。

用假 Session 覆盖路由、请求体、确认与错误分类；不产生网络请求。
"""

from __future__ import annotations

import json
from typing import Any

import pytest

from swanlab.exceptions import ApiError
from swanlab.sdk.internal.core_python.eval import EvalErrorCode, EvalServerRejection
from swanlab.sdk.internal.core_python.eval.http import HttpEvalTransport

_UNSET = object()


class FakeResponse:
    def __init__(self, status_code=200, body=None, *, raw_text: Any = _UNSET):
        self.status_code = status_code
        self._body = body if body is not None else {}
        self._raw_text = raw_text
        self.url = "http://fake.test/request"

    def json(self):
        if self._raw_text is not _UNSET:
            return json.loads(self._raw_text)
        return self._body


class FakeSession:
    def __init__(self, responses=None):
        self.calls: list[tuple[str, str, dict]] = []
        self.headers_seen: list[dict | None] = []
        self._responses = list(responses or [])

    def request(self, method, url, json=None, headers=None, timeout=None):  # noqa: A002 - requests signature
        self.calls.append((method, url, json or {}))
        self.headers_seen.append(headers)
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


def report_payload(**over):
    payload = {
        "kind": "aggregate",
        "eval_id": EVAL_ID,
        "project_id": PROJECT_ID,
        "dataset_version_id": DATASET_VERSION_ID,
        "metrics": [
            {
                "metric": "accuracy",
                "avg_value": 0.82,
                "reported": 500,
                "total": 500,
                "correct": 420,
                "incorrect": 80,
            }
        ],
    }
    payload.update(over)
    return payload


def sample_payload(**over):
    payload = {
        "kind": "sample",
        "eval_id": EVAL_ID,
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
        "status": "FINISHED",
    }
    payload.update(over)
    return payload


# --------------------------------------------------------------------------- create（Server）


def test_create_posts_to_project_scoped_server_route():
    session = FakeSession()
    transport(session).create(create_payload())
    method, url, body = session.calls[0]
    assert method == "POST"
    assert url == "http://localhost:8000/api/projects/alice/mnist/evals"
    assert body["evalId"] == EVAL_ID
    assert body["datasetKey"] == "ds_cuid"
    assert body["manifestDigest"] == DATASET_VERSION_ID
    assert body["targetSamples"] == 100
    assert "checkpointId" not in body


def test_multi_metric_sends_the_full_set_and_the_explicit_primary():
    session = FakeSession()
    transport(session).create(create_payload(metrics=["f1", "accuracy"], primary_metric="accuracy"))
    body = session.calls[0][2]
    assert body["metrics"] == ["f1", "accuracy"]
    assert body["primaryMetric"] == "accuracy"


def test_single_metric_sends_the_set_and_omits_the_primary():
    session = FakeSession()
    transport(session).create(create_payload(metrics=["accuracy"]))
    body = session.calls[0][2]
    assert body["metrics"] == ["accuracy"]
    assert "primaryMetric" not in body


def test_create_refuses_missing_manifest_digest_instead_of_sending_null():
    session = FakeSession()
    with pytest.raises(ValueError, match="manifest_digest"):
        transport(session).create(create_payload(manifest_digest=None))
    assert session.calls == []


# --------------------------------------------------------------------------- aggregate（House）


def test_report_posts_to_house_aggregate_route_with_api_field_names():
    session = FakeSession()
    transport(session).report(report_payload())
    method, url, body = session.calls[0]
    assert method == "POST"
    assert url == "http://localhost:8000/api/house/eval/" + EVAL_ID + "/aggregate"
    assert body == {
        "projectId": PROJECT_ID,
        "datasetVersionId": DATASET_VERSION_ID,
        "metrics": [
            {
                "metric": "accuracy",
                "avgValue": 0.82,
                "reported": 500,
                "total": 500,
                "correct": 420,
                "incorrect": 80,
            }
        ],
    }
    assert set(body["metrics"][0]) == {"metric", "avgValue", "reported", "total", "correct", "incorrect"}


def test_report_sends_multiple_metrics_and_does_not_fill_unset_counts():
    session = FakeSession()
    transport(session).report(
        report_payload(
            metrics=[
                {"metric": "accuracy", "avg_value": 0.82},
                {"metric": "f1", "avg_value": 0.77, "valued": 500, "failed": 0},
            ]
        )
    )
    body = session.calls[0][2]
    assert body["metrics"] == [
        {"metric": "accuracy", "avgValue": 0.82},
        {"metric": "f1", "avgValue": 0.77, "valued": 500, "failed": 0},
    ]


def test_report_refuses_missing_scope_without_network():
    session = FakeSession()
    with pytest.raises(ValueError, match="projectId"):
        transport(session).report(report_payload(project_id=None))
    with pytest.raises(ValueError, match="datasetVersionId"):
        transport(session).report(report_payload(dataset_version_id=None))
    assert session.calls == []


# --------------------------------------------------------------------------- samples（House）


def test_sample_posts_directly_to_house_samples_route_without_clock_fields():
    session = FakeSession()
    transport(session).log_sample(sample_payload())
    method, url, body = session.calls[0]
    assert method == "POST"
    assert url == "http://localhost:8000/api/house/eval/" + EVAL_ID + "/samples"
    assert body == {
        "projectId": PROJECT_ID,
        "datasetVersionId": DATASET_VERSION_ID,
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


def test_sample_keeps_empty_strings_and_omits_missing_optional_fields():
    session = FakeSession()
    transport(session).log_sample(sample_payload(output="", reason=""))
    sample = session.calls[0][2]["samples"][0]
    assert sample["output"] == ""
    assert sample["reason"] == ""
    session2 = FakeSession()
    transport(session2).log_sample(sample_payload(value=None, judged=None, output=None, reason=None))
    sample2 = session2.calls[0][2]["samples"][0]
    assert set(sample2) == {"sampleId", "metric"}


def test_sample_refuses_missing_scope_without_network():
    session = FakeSession()
    with pytest.raises(ValueError, match="projectId"):
        transport(session).log_sample(sample_payload(project_id=None))
    with pytest.raises(ValueError, match="datasetVersionId"):
        transport(session).log_sample(sample_payload(dataset_version_id=None))
    assert session.calls == []


# --------------------------------------------------------------------------- status（Server）


def test_finish_patches_server_eval_status_route_directly():
    session = FakeSession()
    transport(session).finish(finish_payload())
    method, url, body = session.calls[0]
    assert method == "PATCH"
    assert url == "http://localhost:8000/api/projects/alice/mnist/evals/" + EVAL_ID + "/status"
    assert body == {"status": "FINISHED"}


@pytest.mark.parametrize("status", ["RUNNING", "FINISHED", "FAILED"])
def test_finish_sends_each_status_verbatim(status):
    session = FakeSession()
    transport(session).finish(finish_payload(status=status))
    assert session.calls[0][2] == {"status": status}


# --------------------------------------------------------------------------- rejection translation


def _reject(action, status_code, body, **kwargs):
    session = FakeSession([FakeResponse(status_code, body)])
    t = transport(session)
    with pytest.raises(EvalServerRejection) as excinfo:
        getattr(t, action)(kwargs.pop("payload"))
    return excinfo.value


def test_create_digest_mismatch_is_terminal():
    rejection = _reject(
        "create", 409, {"code": "DIGEST_MISMATCH", "message": "different content"}, payload=create_payload()
    )
    assert rejection.code is EvalErrorCode.DIGEST_MISMATCH
    assert rejection.retryable is False
    assert rejection.next_action == "fix_manifest_digest"


def test_immutable_metrics_error_carries_server_declaration():
    rejection = _reject(
        "create",
        409,
        {"code": "EVAL_METRICS_IMMUTABLE", "metrics": ["f1"], "primaryMetric": "f1", "message": "fixed"},
        payload=create_payload(),
    )
    assert rejection.code is EvalErrorCode.EVAL_METRICS_IMMUTABLE
    assert rejection.metrics == ["f1"]
    assert rejection.primary_metric == "f1"
    assert rejection.retryable is False


def test_eval_id_taken_is_terminal():
    rejection = _reject("create", 409, {"code": "EVAL_ID_TAKEN", "message": "taken"}, payload=create_payload())
    assert rejection.code is EvalErrorCode.EVAL_ID_TAKEN
    assert rejection.retryable is False


def test_eval_not_found_is_typed_for_house_writes():
    rejection = _reject("report", 404, {"code": "EVAL_NOT_FOUND", "message": "missing"}, payload=report_payload())
    assert rejection.code is EvalErrorCode.EVAL_NOT_FOUND
    assert rejection.retryable is False
    assert rejection.next_action == "check_eval"


def test_dataset_version_mismatch_is_typed():
    rejection = _reject(
        "log_sample",
        409,
        {"code": "DATASET_VERSION_MISMATCH", "message": "digest differs"},
        payload=sample_payload(),
    )
    assert rejection.code is EvalErrorCode.DATASET_VERSION_MISMATCH
    assert rejection.retryable is False


@pytest.mark.parametrize(
    ("code", "expected"),
    [
        ("INVALID_PARAMETER", EvalErrorCode.INVALID_PARAMETER),
        ("INVALID_AGGREGATE", EvalErrorCode.INVALID_AGGREGATE),
        ("INVALID_SAMPLE", EvalErrorCode.INVALID_SAMPLE),
        ("OUTPUT_TOO_LONG", EvalErrorCode.OUTPUT_TOO_LONG),
    ],
)
def test_400_codes_are_typed_and_non_retryable(code, expected):
    rejection = _reject("log_sample", 400, {"code": code, "message": "bad"}, payload=sample_payload())
    assert rejection.code is expected
    assert rejection.retryable is False


def test_media_rejections_carry_sample_id():
    rejection = _reject(
        "log_sample",
        400,
        {"code": "INVALID_MEDIA", "sample": "q_001", "message": "bad media"},
        payload=sample_payload(),
    )
    assert rejection.code is EvalErrorCode.INVALID_MEDIA
    assert rejection.sample_id == "q_001"
    assert rejection.retryable is False


@pytest.mark.parametrize(
    ("status", "code", "expected", "retryable"),
    [
        (503, "EVAL_SCOPE_UNAVAILABLE", EvalErrorCode.EVAL_SCOPE_UNAVAILABLE, True),
        (503, "MEDIA_STORAGE_UNAVAILABLE", EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE, True),
        (502, "EVAL_SCOPE_UNAVAILABLE", EvalErrorCode.OUTCOME_UNKNOWN, True),
        (500, "whatever", EvalErrorCode.OUTCOME_UNKNOWN, True),
    ],
)
def test_retryable_failures_are_typed(status, code, expected, retryable):
    rejection = _reject("report", status, {"code": code, "message": "later"}, payload=report_payload())
    assert rejection.code is expected
    assert rejection.retryable is retryable


def test_known_code_at_uncontracted_status_becomes_outcome_unknown():
    rejection = _reject(
        "log_sample",
        400,
        {"code": "EVAL_NOT_FOUND", "message": "wrong status"},
        payload=sample_payload(),
    )
    assert rejection.code is EvalErrorCode.OUTCOME_UNKNOWN
    assert rejection.retryable is True


@pytest.mark.parametrize("body", ["", "[]", "null", "not-json"])
def test_2xx_without_json_object_is_not_ack(body):
    session = FakeSession([FakeResponse(200, None, raw_text=body)])
    with pytest.raises(EvalServerRejection) as excinfo:
        transport(session).finish(finish_payload())
    assert excinfo.value.code is EvalErrorCode.OUTCOME_UNKNOWN
    assert excinfo.value.retryable is True
    assert "not a JSON object" in str(excinfo.value)


def test_2xx_json_object_is_ack():
    session = FakeSession([FakeResponse(200, {"accepted": 1})])
    transport(session).report(report_payload())
    assert len(session.calls) == 1


def test_every_error_code_pins_retryable_and_next_action():
    expected = {
        EvalErrorCode.DIGEST_MISMATCH: (False, "fix_manifest_digest"),
        EvalErrorCode.EVAL_METRICS_IMMUTABLE: (False, "fix_declaration"),
        EvalErrorCode.EVAL_ID_TAKEN: (False, "new_eval_id"),
        EvalErrorCode.EVAL_NOT_FOUND: (False, "check_eval"),
        EvalErrorCode.DATASET_VERSION_MISMATCH: (False, "fix_dataset_version"),
        EvalErrorCode.INVALID_PARAMETER: (False, "fix_request"),
        EvalErrorCode.INVALID_AGGREGATE: (False, "fix_aggregate"),
        EvalErrorCode.INVALID_SAMPLE: (False, "fix_sample"),
        EvalErrorCode.OUTPUT_TOO_LONG: (False, "shorten_output"),
        EvalErrorCode.INVALID_MEDIA: (False, "fix_media"),
        EvalErrorCode.MEDIA_OBJECT_INVALID: (False, "fix_media"),
        EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE: (True, "retry"),
        EvalErrorCode.EVAL_SCOPE_UNAVAILABLE: (True, "retry"),
        EvalErrorCode.OUTCOME_UNKNOWN: (True, "retry"),
    }
    for code, (retryable, action) in expected.items():
        rejection = EvalServerRejection(code)
        assert rejection.retryable is retryable
        assert rejection.next_action == action
        assert str(rejection).count(action) <= 1


def test_recovery_hint_is_appended_once_and_keeps_code():
    rejection = EvalServerRejection(EvalErrorCode.EVAL_NOT_FOUND, message="missing")
    assert rejection.code.value in str(rejection)
    assert str(rejection).count("check evalId and projectId") == 1
    already = EvalServerRejection(
        EvalErrorCode.EVAL_NOT_FOUND,
        message="EVAL_NOT_FOUND: missing (check evalId and projectId)",
    )
    assert str(already).count("check evalId and projectId") == 1


# --------------------------------------------------------------------------- client mode


class FakeApiRaw:
    def __init__(self, response):
        self._response = response

    def json(self):
        return self._response.json()

    @property
    def status_code(self):
        return self._response.status_code


class FakeApiResponse:
    def __init__(self, response):
        self.raw = response


class FakeClient:
    def __init__(self, responses=None):
        self.calls: list[tuple[str, str, dict]] = []
        self._responses = list(responses or [])

    def request(self, method, url, **kwargs):
        self.calls.append((method, url, kwargs.get("json") or {}))
        if self._responses:
            item = self._responses.pop(0)
            if isinstance(item, Exception):
                raise item
            return FakeApiResponse(item)
        return FakeApiResponse(FakeResponse(200, {"ok": True}))


def test_client_mode_posts_create_report_sample_and_patch_status_through_client_request_entry_point():
    client = FakeClient()
    t = HttpEvalTransport.from_client(client, username="alice", project="mnist")
    t.create(create_payload())
    t.report(report_payload())
    t.log_sample(sample_payload())
    t.finish(finish_payload())
    assert [(m, u) for m, u, _ in client.calls] == [
        ("POST", "projects/alice/mnist/evals"),
        ("POST", "house/eval/" + EVAL_ID + "/aggregate"),
        ("POST", "house/eval/" + EVAL_ID + "/samples"),
        ("PATCH", "projects/alice/mnist/evals/" + EVAL_ID + "/status"),
    ]


def test_api_error_raised_by_sdk_session_is_translated_to_typed_rejection():
    response = FakeResponse(404, {"code": "EVAL_NOT_FOUND", "message": "gone"})
    client = FakeClient([ApiError(response, method="POST")])
    t = HttpEvalTransport.from_client(client, username="alice", project="mnist")
    with pytest.raises(EvalServerRejection) as excinfo:
        t.report(report_payload())
    assert excinfo.value.code is EvalErrorCode.EVAL_NOT_FOUND
