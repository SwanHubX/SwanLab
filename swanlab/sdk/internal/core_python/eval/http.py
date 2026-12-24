"""评测上报的 HTTP 传输层。

写路径：create 与展示状态走 Server；aggregate 与 samples 直连 House 公开写路由（与
``/house/metrics`` 同一网关 base 与登录态）。SDK 客户端的 base 已经包含 ``/api``，所以
House 的 ``api_prefix`` ``api/house`` 在这里写作 ``house/eval/...``：

| 端点 | body |
|---|---|
| ``POST /projects/{u}/{p}/evals`` | ``{evalId, runId, step, checkpointId?, datasetKey?, datasetName?, datasetVersion, manifestDigest, targetSamples?, scoringRuleRef, metrics, primaryMetric?}`` |
| ``POST /house/eval/{evalId}/aggregate`` | ``{projectId, datasetVersionId, metrics:[{metric, avgValue, reported?, valued?, total?, correct?, incorrect?, failed?, unjudged?}]}`` |
| ``POST /house/eval/{evalId}/samples`` | ``{projectId, datasetVersionId, samples:[{sampleId, metric, value?, judged?, output?, reason?, media?}]}`` |
| ``PATCH /projects/{u}/{p}/evals/{evalId}/status`` | ``{status}`` |

错误响应统一带 ``code`` + ``error``（同为业务码）与 ``message``。这一层只做"把一条队列记录
变成一次请求"，不做重试（重试由 :meth:`EvalRun.flush` 的 ack 语义决定）。
"""

from __future__ import annotations

from typing import Any, Optional

from requests import Session
from requests.exceptions import RequestException

from swanlab.exceptions import ApiError

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .media import ALLOWED_MIME_TYPES, MAX_MEDIA_BYTES_BY_MIME, MIME_EXTENSIONS, house_media_payload

#: ``output``/``reason`` 的单字段上限，按 **UTF-8 字节**计（House 的 ``tooLong`` 按字节限制）。
FREE_TEXT_LIMIT = 4096


def _strict_int(value: Any) -> Optional[int]:
    """回包里的整数必须真是整数：``True``/``"1"`` 不算。"""
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    return None


def _error_detail(response: Any) -> str:
    """提取业务错误码与文案用于上传诊断；不参与业务码分类。"""
    try:
        body = response.json() or {}
    except ValueError:
        return ""
    if not isinstance(body, dict):
        return ""
    code = body.get("code") or body.get("error")
    message = body.get("message")
    if isinstance(message, str) and message:
        if isinstance(code, str) and code and code not in message:
            return f"{code}: {message}"
        return message
    return code if isinstance(code, str) else ""


def _media_sample_id(body: dict[str, Any], fallback: Optional[str]) -> Optional[str]:
    for key in ("sample", "sampleId"):
        value = body.get(key)
        if isinstance(value, str) and value:
            return value
    return fallback


def _with_sample_id(message: str, sample_id: Optional[str]) -> str:
    if sample_id and sample_id not in message:
        return f"{message} (sampleId={sample_id})"
    return message


class HttpEvalTransport:
    """把队列记录发到 Server（create / status）与 House（aggregate / samples）的评测路由。"""

    def __init__(
        self,
        session: Optional[Session] = None,
        base_url: str = "",
        *,
        username: str,
        project: str,
        timeout: float = 30.0,
        headers: Optional[dict[str, str]] = None,
        client: Any = None,
        storage_session: Any = None,
    ) -> None:
        if client is None and (session is None or not base_url):
            raise ValueError("HttpEvalTransport needs either a client= or a session= with base_url=")
        self._client = client
        self._session = session
        self._base = base_url.rstrip("/")
        self._username = username
        self._project = project
        self._timeout = timeout
        #: 本地无网关时可显式传 ``Payload: {"uid": N}``；生产由网关注入，客户端不该自己造这个头。
        self._headers = dict(headers or {})
        self._storage_session = storage_session or Session()

    @classmethod
    def from_client(cls, client: Any, *, username: str, project: str, timeout: float = 30.0) -> "HttpEvalTransport":
        """用 SDK 的已登录客户端发请求：续期、重试与错误语义都沿用客户端那一套。"""
        return cls(None, "", username=username, project=project, timeout=timeout, client=client)

    # ------------------------------------------------------------------ helpers

    def _house_eval_path(self, eval_id: str, action: str) -> str:
        """House 公开写路由：``<server>/api/house/eval/{evalId}/{action}``（经同一网关登录态）。"""
        return f"house/eval/{eval_id}/{action}"

    def _write_scope(self, payload: dict[str, Any]) -> tuple[str, str]:
        """直写 House 需要的 ``projectId`` 与 ``datasetVersionId``（= 创建时的 manifestDigest）。"""
        project_id = payload.get("project_id")
        if not isinstance(project_id, str) or not project_id:
            raise ValueError(
                "direct House eval write needs projectId: the evaluation has no project_id. "
                "Pass project_id=<project CUID> to EvalRun/create_eval() (online runs expose it as Run.project_id)."
            )
        version_id = payload.get("dataset_version_id") or payload.get("manifest_digest")
        if not isinstance(version_id, str) or not version_id:
            raise ValueError(
                "direct House eval write needs datasetVersionId: the evaluation has no manifest_digest. "
                "Pass manifest_digest=<64 lowercase hex> to create_eval()/EvalRun."
            )
        return project_id, version_id

    def _request(self, method: str, path: str, body: dict[str, Any]) -> Any:
        """发一次请求，返回**响应对象**（成功或失败都返回，由 :meth:`_handle` 翻译）。"""
        if self._client is not None:
            try:
                return self._client.request(method, path, json=body, timeout=self._timeout).raw
            except ApiError as exc:
                response = getattr(exc, "response", None)
                if response is None:
                    raise
                return response
        session = self._session
        assert session is not None
        return session.request(
            method,
            f"{self._base}/{path.lstrip('/')}",
            json=body,
            headers=self._headers or None,
            timeout=self._timeout,
        )

    def _handle(self, response: Any, *, sample_id: Optional[str] = None) -> dict[str, Any]:
        """把响应翻译成成功对象或 :class:`EvalServerRejection`。

        2xx 也必须有可解析的 JSON 对象才算确认：网关/反代的错误页、被改写的响应都可能是
        200，但里面没有服务端确认。这种情况按结果未知处理，记录保留、稍后重放。
        """
        if 200 <= response.status_code < 300:
            try:
                body = response.json()
            except ValueError:
                body = None
            if isinstance(body, dict):
                return body
            raise EvalServerRejection(
                EvalErrorCode.OUTCOME_UNKNOWN,
                message=(
                    f"eval upload got HTTP {response.status_code} but the response body is not a JSON object; "
                    "the server did not confirm the outcome, so this record must be replayed"
                ),
            )

        try:
            body = response.json() or {}
        except ValueError:
            body = {}
        if not isinstance(body, dict):
            body = {}
        message = body.get("message") or body.get("error") or f"HTTP {response.status_code}"
        known = {c.value for c in EvalErrorCode}
        raw_codes: list[str] = []
        if isinstance(body.get("code"), str):
            raw_codes.append(body["code"])
        if isinstance(body.get("codes"), list):
            raw_codes.extend(c for c in body["codes"] if isinstance(c, str))
        if isinstance(body.get("error"), str):
            raw_codes.append(body["error"])
        matching = [EvalErrorCode(c) for c in raw_codes if c in known]
        status = response.status_code

        # 400：请求体/样本/媒体确定非法。
        if status == 400:
            if EvalErrorCode.OUTPUT_TOO_LONG in matching:
                max_len = _strict_int(body.get("maxLen"))
                if max_len is not None:
                    message = f"{message} (maxLen={max_len})"
                raise EvalServerRejection(EvalErrorCode.OUTPUT_TOO_LONG, message=message)
            if EvalErrorCode.INVALID_MEDIA in matching:
                resolved = _media_sample_id(body, sample_id)
                raise EvalServerRejection(
                    EvalErrorCode.INVALID_MEDIA,
                    sample_id=resolved,
                    message=_with_sample_id(message, resolved),
                )
            if EvalErrorCode.MEDIA_OBJECT_INVALID in matching:
                resolved = _media_sample_id(body, sample_id)
                raise EvalServerRejection(
                    EvalErrorCode.MEDIA_OBJECT_INVALID,
                    sample_id=resolved,
                    message=_with_sample_id(message, resolved),
                )
            if EvalErrorCode.INVALID_SAMPLE in matching:
                raise EvalServerRejection(EvalErrorCode.INVALID_SAMPLE, message=message)
            if EvalErrorCode.INVALID_AGGREGATE in matching:
                raise EvalServerRejection(EvalErrorCode.INVALID_AGGREGATE, message=message)
            if EvalErrorCode.INVALID_PARAMETER in matching:
                raise EvalServerRejection(EvalErrorCode.INVALID_PARAMETER, message=message)
            if matching:
                raise EvalServerRejection(
                    EvalErrorCode.OUTCOME_UNKNOWN,
                    message=(
                        f"{message} (HTTP {status}: not the contracted status for this code; "
                        "the server did not confirm the outcome, so this record must be replayed)"
                    ),
                )
            raise EvalServerRejection(EvalErrorCode.INVALID_PARAMETER, message=message)

        if status == 404:
            raise EvalServerRejection(EvalErrorCode.EVAL_NOT_FOUND, message=message)

        if status == 409:
            for preferred in (
                EvalErrorCode.DIGEST_MISMATCH,
                EvalErrorCode.EVAL_METRICS_IMMUTABLE,
                EvalErrorCode.EVAL_ID_TAKEN,
                EvalErrorCode.DATASET_VERSION_MISMATCH,
            ):
                if preferred not in matching:
                    continue
                if preferred is EvalErrorCode.EVAL_METRICS_IMMUTABLE:
                    declared = body.get("metrics") if isinstance(body.get("metrics"), list) else None
                    if declared:
                        message = f"{message}; the evaluation is already declared with {declared}"
                    primary_metric = body.get("primaryMetric") if isinstance(body.get("primaryMetric"), str) else None
                    if primary_metric is not None:
                        message = f"{message} (primary {primary_metric})"
                    raise EvalServerRejection(
                        preferred,
                        metrics=declared,
                        primary_metric=primary_metric,
                        message=message,
                    )
                raise EvalServerRejection(preferred, message=message)

        if status == 503 and EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE in matching:
            resolved = _media_sample_id(body, sample_id)
            raise EvalServerRejection(
                EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE,
                sample_id=resolved,
                message=_with_sample_id(message, resolved),
            )
        if status == 503 and EvalErrorCode.EVAL_SCOPE_UNAVAILABLE in matching:
            raise EvalServerRejection(EvalErrorCode.EVAL_SCOPE_UNAVAILABLE, message=message)
        if status in (429, 500, 502, 503, 504):
            raise EvalServerRejection(EvalErrorCode.OUTCOME_UNKNOWN, message=message)

        if matching:
            raise EvalServerRejection(
                EvalErrorCode.OUTCOME_UNKNOWN,
                message=(
                    f"{message} (HTTP {status}: not the contracted status for this code; "
                    "the server did not confirm the outcome, so this record must be replayed)"
                ),
            )
        raise RuntimeError(f"eval upload failed: HTTP {status} {message}")

    # ------------------------------------------------------------------ actions

    def create(self, payload: dict[str, Any]) -> None:
        eval_id = payload["eval_id"]
        digest = payload.get("manifest_digest")
        if not isinstance(digest, str) or not digest:
            raise ValueError(
                "this evaluation has no manifest_digest: the server requires manifestDigest when creating "
                "an evaluation. Pass manifest_digest=<64 lowercase hex> to create_eval()/EvalRun — it is the "
                "content hash of the dataset version and must not be invented. For an evaluation created "
                "without one, resume with the same eval_id and manifest_digest=<64 lowercase hex>; the pending "
                "create record is updated in place."
            )
        body: dict[str, Any] = {
            "evalId": eval_id,
            "runId": payload["run_id"],
            "step": payload["step"],
            "datasetVersion": payload["dataset_version"],
            "manifestDigest": digest,
            "scoringRuleRef": payload["scoring_rule"],
            "metrics": list(payload["metrics"]),
        }
        if len(payload["metrics"]) > 1:
            body["primaryMetric"] = payload["primary_metric"]
        if payload.get("dataset_key"):
            body["datasetKey"] = payload["dataset_key"]
        if payload.get("dataset_name"):
            body["datasetName"] = payload["dataset_name"]
        checkpoint = payload.get("checkpoint")
        if isinstance(checkpoint, dict):
            body["checkpoint"] = {k: v for k, v in checkpoint.items() if v is not None}
        elif checkpoint is not None:
            body["checkpointId"] = checkpoint
        if payload.get("total_samples") is not None:
            body["targetSamples"] = payload["total_samples"]
        url = f"projects/{self._username}/{self._project}/evals"
        self._handle(self._request("POST", url, body))

    def upload_media(self, payload: dict[str, Any]) -> str:
        """领取 Server 的预签名 POST policy 并表单上传；返回服务端生成的对象 key。"""
        project_id = payload.get("project_id")
        eval_id = payload.get("eval_id")
        mime_type = payload.get("mime_type")
        size = payload.get("size")
        data = payload.get("data")
        if not isinstance(project_id, str) or not project_id:
            raise ValueError("media upload needs project_id")
        if not isinstance(eval_id, str) or not eval_id:
            raise ValueError("media upload needs eval_id")
        if not isinstance(mime_type, str) or not mime_type:
            raise ValueError("media upload needs mime_type")
        if mime_type not in ALLOWED_MIME_TYPES:
            raise ValueError(f"unsupported media mimeType {mime_type!r}")
        max_bytes = MAX_MEDIA_BYTES_BY_MIME[mime_type]
        if not isinstance(size, int) or isinstance(size, bool) or size <= 0:
            raise ValueError("media upload needs a positive size")
        if size > max_bytes:
            raise ValueError(f"media upload size {size} exceeds {max_bytes} bytes for {mime_type}")
        if not isinstance(data, (bytes, bytearray, memoryview)):
            raise ValueError("media upload needs bytes")
        if len(data) != size:
            raise ValueError(f"media upload size {size} does not match the {len(data)} bytes provided")
        body: dict[str, Any] = {"mimeType": mime_type, "size": size}
        path = f"projects/{self._username}/{self._project}/evals/{eval_id}/media/presign"
        try:
            raw_response = self._request("POST", path, body)
        except (RequestException, OSError) as exc:
            raise EvalMediaUploadError("media presign request failed", retryable=True) from exc
        if not 200 <= raw_response.status_code < 300:
            detail = _error_detail(raw_response)
            retryable = raw_response.status_code in (408, 429, 502, 503)
            raise EvalMediaUploadError(
                f"media presign failed: HTTP {raw_response.status_code} {detail}".rstrip(),
                retryable=retryable,
            )
        try:
            policy = raw_response.json() or {}
        except ValueError as exc:
            raise RuntimeError("media presign response is not valid JSON") from exc
        if not isinstance(policy, dict):
            raise RuntimeError("media presign response is not an object")
        key = policy.get("key")
        url = policy.get("url")
        fields = policy.get("fields")
        if not isinstance(key, str) or not key:
            raise RuntimeError("media presign response is missing key")
        if not isinstance(url, str) or not url:
            raise RuntimeError("media presign response is missing url")
        if not isinstance(fields, dict):
            raise RuntimeError("media presign response is missing fields")
        extension = MIME_EXTENSIONS.get(mime_type, "bin")
        raw_name = payload.get("name")
        filename = raw_name if isinstance(raw_name, str) and raw_name else f"media.{extension}"
        try:
            upload_response = self._storage_session.post(
                url,
                data=fields,
                files={"file": (filename, bytes(data), mime_type)},
                timeout=self._timeout,
            )
        except RequestException as exc:
            raise EvalMediaUploadError("media upload failed before the storage replied", retryable=True) from exc
        if not 200 <= upload_response.status_code < 300:
            retryable = upload_response.status_code in (408, 429, 502, 503)
            raise EvalMediaUploadError(
                f"object storage rejected the upload: HTTP {upload_response.status_code}",
                retryable=retryable,
            )
        return key

    def report(self, payload: dict[str, Any]) -> None:
        """把一组用户算好的聚合指标直写 House。"""
        project_id, version_id = self._write_scope(payload)
        metrics: list[dict[str, Any]] = []
        for item in payload["metrics"]:
            metric: dict[str, Any] = {
                "metric": item["metric"],
                "avgValue": item["avg_value"],
            }
            for key in ("reported", "valued", "total", "correct", "incorrect", "failed", "unjudged"):
                if item.get(key) is not None:
                    metric[key] = item[key]
            metrics.append(metric)
        body = {
            "projectId": project_id,
            "datasetVersionId": version_id,
            "metrics": metrics,
        }
        url = self._house_eval_path(payload["eval_id"], "aggregate")
        self._handle(self._request("POST", url, body))

    def log_sample(self, payload: dict[str, Any]) -> None:
        """把一条逐题样本直写 House。"""
        project_id, version_id = self._write_scope(payload)
        sample: dict[str, Any] = {
            "sampleId": payload["sample_id"],
            "metric": payload["metric"],
        }
        if payload.get("value") is not None:
            sample["value"] = payload["value"]
        if payload.get("judged") is not None:
            sample["judged"] = payload["judged"]
        if payload.get("output") is not None:
            sample["output"] = payload["output"]
        if payload.get("reason") is not None:
            sample["reason"] = payload["reason"]
        media = house_media_payload(payload.get("media"))
        if media is not None:
            sample["media"] = media
        body = {
            "projectId": project_id,
            "datasetVersionId": version_id,
            "samples": [sample],
        }
        url = self._house_eval_path(payload["eval_id"], "samples")
        self._handle(self._request("POST", url, body), sample_id=payload.get("sample_id"))

    def finish(self, payload: dict[str, Any]) -> None:
        """把评测展示状态直写 Server（不经 House）。"""
        eval_id = payload["eval_id"]
        url = f"projects/{self._username}/{self._project}/evals/{eval_id}/status"
        self._handle(self._request("PATCH", url, {"status": payload["status"]}))


__all__ = ["HttpEvalTransport"]
