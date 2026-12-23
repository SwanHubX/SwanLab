"""评测上报的 HTTP 传输层。

写路径分两段：create 仍走 Server，samples / finish 直连 House 公开写路由（与 ``/house/metrics``
同一网关 base 与登录态）。SDK 客户端的 base 已经包含 ``/api``，所以 House 的 ``api_prefix``
``api/house`` 在这里写作 ``house/eval/...``：

| 端点 | body |
|---|---|
| ``POST /projects/{u}/{p}/evals`` | ``{evalId, runId, step, checkpointId?, datasetKey?, datasetName?, datasetVersion, manifestDigest, targetSamples?, scoringRuleRef, metrics, primaryMetric?}`` |
| ``POST /house/eval/{evalId}/samples`` | ``{projectId, datasetVersionId, revision, samples:[{sampleId, metric, value?, judged?, output?, reason?}]}`` |
| ``POST /house/eval/{evalId}/finish`` | ``{projectId, datasetVersionId, revision, status}`` |

错误响应统一带 ``code`` + ``error``（同为业务码）与 ``message``；批量 samples 的 409 保留
``codes[]``。关键字段：

- ``STALE_REVISION`` 带 ``currentRevision`` → 客户端 ``resync_revision()`` 后换更高修订；
- ``TERMINAL_STATE_CONFLICT`` 带 ``revision`` / ``currentStatus`` / ``requestedStatus``；
- ``METRIC_NOT_REPORTED`` 带缺失指标 ``metrics``；``METRIC_NOT_DECLARED`` 带未声明指标 ``metrics``；
- ``DECLARATION_MISMATCH`` 带 House 已登记声明里的 ``projectId`` / ``datasetVersionId``。
- ``EVAL_BUSY``（503）表示 House 未能取得该 eval 的写锁，可重试且不丢记录。

这一层只做"把一条队列记录变成一次请求"，不做重试（重试由 :meth:`EvalRun.flush` 的 ack 语义决定）。
"""

from __future__ import annotations

from typing import Any, Optional

from requests import Session
from requests.exceptions import RequestException

from swanlab.exceptions import ApiError

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .media import ALLOWED_MIME_TYPES, MAX_MEDIA_BYTES_BY_MIME, MIME_EXTENSIONS, house_media_payload

#: ``output``/``reason`` 的单字段上限，按 **UTF-8 字节**计（House 的 ``tooLong`` 用 Go
#: ``len(string)`` 按字节限制 4096）。:meth:`EvalRun.log_sample` 已经在调用点按同一口径拒绝
#: 超长文本；这里只是传输层不再裁切的说明位（House 写侧同样会拒绝 ``OUTPUT_TOO_LONG``）。
FREE_TEXT_LIMIT = 4096


def _strict_int(value: Any) -> Optional[int]:
    """回包里的整数必须真是整数：``True``/``"1"`` 不算（避免宽松转换把别人的回显当水位）。"""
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
    """把队列记录发到 Server（create）与 House（samples / finish）的评测路由。

    两种用法，区别只在"请求怎么发出去"，路由形状完全一样：

    - **走客户端**（生产路径，推荐）：``HttpEvalTransport.from_client(client, ...)``。每次请求都经过
      ``Client.request()``，所以登录态续期（``_before_request``）与重试策略都生效；非 2xx 会由
      ``SessionWithRetry`` 抛成 ``ApiError``，这里把它的响应取回来交给 :meth:`_handle` 翻译。
    - **走裸会话**（测试、无网关的本地联调）：直接给 ``session`` 与 ``base_url``。SDK 自己的会话
      对非 2xx 会抛异常，所以这一路径要求传入的会话**返回响应而不抛**（``requests.Session`` 就是）。

    :param username: 项目所属用户名（``POST /projects/:u/:p/evals`` 需要）
    :param project: 项目名
    """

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
        #: 额外的请求头。部署在网关后面时不需要；**本地无网关**的 Server 用
        #: ``Payload: {"uid": N}`` 表达身份（生产由网关注入，客户端不该自己造这个头）。
        self._headers = dict(headers or {})
        #: create 需要的、队列记录里没有的运行时上下文由调用方补齐
        self._created: set[str] = set()
        #: 表单上传到对象存储时使用独立会话，不把 SDK 登录 Cookie 带给存储域；
        #: 每次上传仍从 Server 重新领取一次性 POST policy。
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

    def _post(self, path: str, body: dict[str, Any]) -> Any:
        """发一次 POST，返回**响应对象**（成功或失败都返回，由 :meth:`_handle` 翻译）。

        ``path`` 是相对路径：走客户端时由 ``Client.request`` 拼服务地址，走裸会话时由这里拼。
        """
        if self._client is not None:
            try:
                return self._client.request("POST", path, json=body, timeout=self._timeout).raw
            except ApiError as exc:
                # SDK 的会话把非 2xx 抛成 ApiError：响应还在里面，取回来按契约翻译。
                # 没有响应（请求没发出去）才是真异常，原样抛。
                response = getattr(exc, "response", None)
                if response is None:
                    raise
                return response
        session = self._session
        assert session is not None  # 构造时已保证：要么有 client，要么有 session + base_url
        return session.post(
            f"{self._base}/{path.lstrip('/')}",
            json=body,
            headers=self._headers or None,
            timeout=self._timeout,
        )

    def _handle(self, response: Any, *, sample_id: Optional[str] = None) -> dict[str, Any]:
        """把非 2xx 响应翻译成 :class:`EvalServerRejection`（或普通错误）。

        2xx 也必须有**可解析的 JSON 对象**才算确认：网关/反代的 HTML 错误页、被改写的响应
        都可能是 200，但里面没有任何服务端确认。把 ``response.json()`` 失败当成 ``{}`` 会让
        ``flush()`` 误以为 create/sample/finish 已被接受、把队列记录删掉——不可恢复。
        这种情况按"结果未知"处理：记录保留，重放同一条（各写路由按幂等设计）。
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
        # Server 与 House 的错误体都带 `{code, error, message}`（批量 samples 的 409 仍用
        # `codes[]`）。三处都取，避免把有用的诊断吞成一句 "HTTP 4xx"。
        message = body.get("message") or body.get("error") or f"HTTP {response.status_code}"
        known = {c.value for c in EvalErrorCode}
        # 单码与多码都要认：``/samples`` 是批量端点，一条 409 可能同时命中多个样本，
        # 服务端按 ``codes[]`` 原样透传；其余端点仍是单个 ``code``。
        raw_codes: list[str] = []
        if isinstance(body.get("code"), str):
            raw_codes.append(body["code"])
        if isinstance(body.get("codes"), list):
            raw_codes.extend(c for c in body["codes"] if isinstance(c, str))
        # House 的业务拒绝把码放在 `error` 里（`{error: "METRIC_NOT_REPORTED", metrics, revision}`），
        # 而不是 `code`。只在**它就是已知码**时才当码用：`error` 别处可能是自由文本。
        if isinstance(body.get("error"), str):
            raw_codes.append(body["error"])
        declared = body.get("metrics") if isinstance(body.get("metrics"), list) else None
        matching = [EvalErrorCode(c) for c in raw_codes if c in known]
        # **状态码是契约的一部分**：同一个正文在 400 上是"确定拒绝"，在 408/409/5xx 上是
        # "服务端没能给出确定答复"。两者对队列的处置正好相反（删掉死记录 vs 保留重放），
        # 所以下面每个确定判定都必须同时满足状态码。
        if response.status_code == 400 and EvalErrorCode.METRIC_NOT_REPORTED in matching:
            # 确定的业务答复（House 400）：缺的指标在 `metrics` 里。原样重放无效——要补数据，
            # 那是**新记录**；所以 retryable=False，而 `missing_metrics` 让调用方知道补什么。
            if declared:
                message = f"{message} (missing metrics: {declared})"
            raise EvalServerRejection(
                EvalErrorCode.METRIC_NOT_REPORTED,
                missing_metrics=declared,
                message=message,
            )
        if response.status_code == 400 and EvalErrorCode.METRIC_NOT_DECLARED in matching:
            if declared:
                message = f"{message} (undeclared metrics: {declared})"
            raise EvalServerRejection(
                EvalErrorCode.METRIC_NOT_DECLARED,
                undeclared_metrics=declared,
                message=message,
            )
        if response.status_code == 400 and EvalErrorCode.REVISION_HAS_NO_SAMPLES in matching:
            latest = _strict_int(body.get("latestSampleRev"))
            if latest is not None:
                message = f"{message} (latest sample revision: {latest})"
            raise EvalServerRejection(
                EvalErrorCode.REVISION_HAS_NO_SAMPLES,
                latest_sample_revision=latest,
                message=message,
            )
        if response.status_code == 400 and EvalErrorCode.OUTPUT_TOO_LONG in matching:
            max_len = _strict_int(body.get("maxLen"))
            if max_len is not None:
                message = f"{message} (maxLen={max_len})"
            raise EvalServerRejection(EvalErrorCode.OUTPUT_TOO_LONG, message=message)
        if response.status_code == 400 and EvalErrorCode.INVALID_SAMPLE in matching:
            raise EvalServerRejection(EvalErrorCode.INVALID_SAMPLE, message=message)
        if response.status_code == 400 and EvalErrorCode.INVALID_MEDIA in matching:
            resolved_sample_id = _media_sample_id(body, sample_id)
            raise EvalServerRejection(
                EvalErrorCode.INVALID_MEDIA,
                sample_id=resolved_sample_id,
                message=_with_sample_id(message, resolved_sample_id),
            )
        if response.status_code == 400 and EvalErrorCode.MEDIA_OBJECT_INVALID in matching:
            resolved_sample_id = _media_sample_id(body, sample_id)
            raise EvalServerRejection(
                EvalErrorCode.MEDIA_OBJECT_INVALID,
                sample_id=resolved_sample_id,
                message=_with_sample_id(message, resolved_sample_id),
            )
        if response.status_code == 404 and EvalErrorCode.EVAL_NOT_DECLARED in matching:
            raise EvalServerRejection(EvalErrorCode.EVAL_NOT_DECLARED, message=message)
        if response.status_code == 503 and EvalErrorCode.EVAL_BUSY in matching:
            raise EvalServerRejection(EvalErrorCode.EVAL_BUSY, message=message)
        if response.status_code == 503 and EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE in matching:
            resolved_sample_id = _media_sample_id(body, sample_id)
            raise EvalServerRejection(
                EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE,
                sample_id=resolved_sample_id,
                message=_with_sample_id(message, resolved_sample_id),
            )
        if response.status_code == 409 and matching:
            # 多个码时按"最不可恢复"的那个抛：声明写死 / 内容冲突 > 需要换号 > 需要重同步。
            for preferred in (
                EvalErrorCode.DIGEST_MISMATCH,
                EvalErrorCode.EVAL_METRICS_IMMUTABLE,
                EvalErrorCode.DECLARATION_MISMATCH,
                EvalErrorCode.TERMINAL_STATE_CONFLICT,
                EvalErrorCode.REVISION_CLOSED,
                EvalErrorCode.STALE_REVISION,
            ):
                if preferred not in matching:
                    continue
                if preferred is EvalErrorCode.EVAL_METRICS_IMMUTABLE:
                    if declared:
                        message = f"{message}; the evaluation is already declared with {declared}"
                        if isinstance(body.get("primaryMetric"), str):
                            message = f"{message} (primary {body['primaryMetric']})"
                    primary_metric = body.get("primaryMetric") if isinstance(body.get("primaryMetric"), str) else None
                    raise EvalServerRejection(
                        preferred,
                        metrics=declared,
                        primary_metric=primary_metric,
                        message=message,
                    )
                if preferred is EvalErrorCode.DECLARATION_MISMATCH:
                    declared_project = body.get("projectId") if isinstance(body.get("projectId"), str) else None
                    declared_version = (
                        body.get("datasetVersionId") if isinstance(body.get("datasetVersionId"), str) else None
                    )
                    if declared_project is not None or declared_version is not None:
                        message = (
                            f"{message} (House declaration: projectId={declared_project}, "
                            f"datasetVersionId={declared_version})"
                        )
                    raise EvalServerRejection(
                        preferred,
                        declared_project_id=declared_project,
                        declared_dataset_version_id=declared_version,
                        message=message,
                    )
                if preferred is EvalErrorCode.TERMINAL_STATE_CONFLICT:
                    current = body.get("currentStatus") if isinstance(body.get("currentStatus"), str) else None
                    requested = body.get("requestedStatus") if isinstance(body.get("requestedStatus"), str) else None
                    if current is not None and requested is not None:
                        message = f"{message} (revision {body.get('revision')}: {current} already, not {requested})"
                    raise EvalServerRejection(
                        preferred,
                        current_status=current,
                        requested_status=requested,
                        message=message,
                    )
                if preferred is EvalErrorCode.STALE_REVISION:
                    current_revision = _strict_int(body.get("currentRevision"))
                    if current_revision is not None:
                        message = (
                            f"{message} (currentRevision={current_revision}; adopt it with "
                            "resync_revision() before replaying)"
                        )
                    raise EvalServerRejection(
                        preferred,
                        server_revision=current_revision,
                        message=message,
                    )
                raise EvalServerRejection(preferred, message=message)
        if matching:
            # 正文里出现了我们认识的码，但状态不是契约约定的那个（400 的缺指标、409 的各族）：
            # 可能是代理改写了状态、也可能是服务端把上游原话带了出来。无论哪种，它都没给出
            # 确定答复——保留记录与本地封口状态，按"同一修订重放"处理。
            raise EvalServerRejection(
                EvalErrorCode.OUTCOME_UNKNOWN,
                message=(
                    f"{message} (HTTP {response.status_code}: not the contracted status for this code; "
                    "the server did not confirm the outcome, so this record must be replayed)"
                ),
            )
        raise RuntimeError(f"eval upload failed: HTTP {response.status_code} {message}")

    # ------------------------------------------------------------------ actions

    def create(self, payload: dict[str, Any]) -> None:
        eval_id = payload["eval_id"]
        digest = payload.get("manifest_digest")
        # 服务端的创建契约要求 `manifestDigest` 是非空字符串（内容寻址的一部分）。缺失时**在本地
        # 拒绝**：发 `null` 只会换回一个指向字段名的 400，而这个字段该由调用方提供，SDK 不编造。
        if not isinstance(digest, str) or not digest:
            raise ValueError(
                "this evaluation has no manifest_digest: the server requires manifestDigest when creating "
                "an evaluation. Pass manifest_digest=<64 lowercase hex> to create_eval()/EvalRun — it is the "
                "content hash of the dataset version and must not be invented. For an evaluation created "
                "without one, resume with the same eval_id and manifest_digest=<64 lowercase hex>; the pending "
                "create record is updated in place."
            )
        body = {
            "evalId": eval_id,
            "runId": payload["run_id"],
            "step": payload["step"],
            "datasetVersion": payload["dataset_version"],
            "manifestDigest": digest,
            "scoringRuleRef": payload["scoring_rule"],
            # 契约：`metrics` 是全集（非空、去重），`primaryMetric` 是显式主指标
            # （多指标必填、必须 ∈ metrics）；单指标时省略，服务端取唯一那个。
            "metrics": list(payload["metrics"]),
        }
        if len(payload["metrics"]) > 1:
            body["primaryMetric"] = payload["primary_metric"]
        # 空值**不发**而不是发 null：服务端用 Joi，`J.string()` 收到显式 null 会 400
        # （"datasetKey must be a string"），而缺省键才是"没给"。
        if payload.get("dataset_key"):
            body["datasetKey"] = payload["dataset_key"]
        if payload.get("dataset_name"):
            body["datasetName"] = payload["dataset_name"]
        checkpoint = payload.get("checkpoint")
        if isinstance(checkpoint, dict):
            # v1 的内联形态：按 (runId, step) 幂等 upsert，缺 step 时服务端取 body.step。
            body["checkpoint"] = {k: v for k, v in checkpoint.items() if v is not None}
        elif checkpoint is not None:
            body["checkpointId"] = checkpoint
        if payload.get("total_samples") is not None:
            body["targetSamples"] = payload["total_samples"]
        url = f"projects/{self._username}/{self._project}/evals"
        self._handle(self._post(url, body))
        self._created.add(eval_id)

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
            raw_response = self._post(path, body)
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

    def log_sample(self, payload: dict[str, Any]) -> None:
        # 直连 House 的 samples schema：`projectId`/`datasetVersionId`/`revision` 与
        # `samples[].sampleId|metric` 必填，`value`/`judged`/`output`/`reason` 可选。
        # `None` 不发键（缺省 = 未上报）；但 `""` 是**真实状态**，必须发出去。
        project_id, version_id = self._write_scope(payload)
        sample = {
            "sampleId": payload["sample_id"],
            "metric": payload["metric"],
        }
        if payload.get("value") is not None:
            sample["value"] = payload["value"]
        if payload.get("judged") is not None:
            sample["judged"] = payload["judged"]
        # 超长在这里**不再裁切**：调用点已经拒绝，若仍到这里说明记录来自旧版本或被外部写入，
        # 原样发出并让服务端的 400 暴露出来，好过静默发出一个变短的版本。
        # `""` 与"没给"是两种事实：调用方给了就发（含空串），没给才不发。
        # 真值判断会把 `""` 吞成"没带键"——那样"输出为空"与"没上报输出"在线上就是同一条。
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
            "revision": payload["revision"],
            "samples": [sample],
        }
        url = self._house_eval_path(payload["eval_id"], "samples")
        self._handle(self._post(url, body), sample_id=payload.get("sample_id"))

    def finish(self, payload: dict[str, Any]) -> None:
        project_id, version_id = self._write_scope(payload)
        body = {
            "projectId": project_id,
            "datasetVersionId": version_id,
            "revision": payload["revision"],
            "status": payload["status"],
        }
        url = self._house_eval_path(payload["eval_id"], "finish")
        self._handle(self._post(url, body))


__all__ = ["HttpEvalTransport"]
