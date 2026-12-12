"""评测上报的 HTTP 传输层。

形状按 #swanlab-dev:#58 的定稿（2026-12-08），不新造风格：

| 端点 | body |
|---|---|
| ``POST /projects/{u}/{p}/evals`` | ``{evalId, runId, step, checkpointId?, datasetKey?, datasetName?, datasetVersion, manifestDigest, targetSamples?, scoringRuleRef, metricId}`` |
| ``POST /evals/{evalId}/summary`` | ``{revision, score, correct, incorrect, failed, unjudged, total}`` |
| ``POST /evals/{evalId}/samples`` | ``{revision, samples:[{sampleId, value?, judged?, output?, reason?}]}`` |
| ``POST /evals/{evalId}/finish`` | ``{revision, status}`` |

错误响应是 ``{status, message, code}``（仓库 ``errCatch`` 的统一形状），三种 409 的码：

- ``STALE_REVISION`` 额外带 ``currentRevision`` → 客户端 ``resync_revision()`` 后可一次成功；
- ``DIGEST_MISMATCH`` 额外带 ``existingDigest`` → 内容寻址冲突，重试无意义；
- ``REVISION_CLOSED`` 不带水位 → 换更高的修订号。

这一层只做"把一条队列记录变成一次请求"，不做重试（重试由 :meth:`EvalRun.flush` 的 ack 语义决定）。
"""

from __future__ import annotations

from typing import Any, Optional

from requests import Session

from swanlab.exceptions import ApiError

from .errors import EvalErrorCode, EvalServerRejection

#: ``output``/``reason`` 的单字段上限（SwanArchitect 2026-12-08 定，Server 侧 Joi ``max(4096)``）。
#: :meth:`EvalRun.log_sample` 已经在调用点拒绝超长文本；这里只是传输层不再裁切的说明位。
FREE_TEXT_LIMIT = 4096


# 队列里的 kind → 端点后缀（create 例外，它带项目路径）
_ENDPOINT_SUFFIX = {
    "summary": "summary",
    "sample": "samples",
    "finish": "finish",
}


class HttpEvalTransport:
    """把队列记录发到 Server 的评测路由。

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

    @classmethod
    def from_client(cls, client: Any, *, username: str, project: str, timeout: float = 30.0) -> "HttpEvalTransport":
        """用 SDK 的已登录客户端发请求：续期、重试与错误语义都沿用客户端那一套。"""
        return cls(None, "", username=username, project=project, timeout=timeout, client=client)

    # ------------------------------------------------------------------ helpers

    def _eval_path(self, eval_id: str, action: str) -> str:
        """评测相关端点**都是项目作用域的**（``/projects/:u/:p/evals/...``）。

        卡片上曾写成 ``/evals/:evalId/...``，但 Server 的路由挂在 ``projects`` 这个 Router 下
        （``server/router.js`` 的 ``/:projname/evals/:evalId/...``），少了项目段就是 Koa 默认 404。
        """
        return f"projects/{self._username}/{self._project}/evals/{eval_id}/{action}"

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

    def _handle(self, response: Any) -> dict[str, Any]:
        """把非 2xx 响应翻译成 :class:`EvalServerRejection`（或普通错误）。"""
        if 200 <= response.status_code < 300:
            try:
                return response.json() or {}
            except ValueError:
                return {}
        try:
            body = response.json() or {}
        except ValueError:
            body = {}
        # 服务端的错误体有两种写法：仓库惯用的 `{status, message, code}`，以及 House 侧的
        # `{error, metrics, revision}`。两处都取，避免把有用的诊断吞成一句 "HTTP 4xx"。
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
        if declared:
            # 同一个 ``metrics`` 字段在两种错误里含义不同，文案必须分开：
            # - ``EVAL_METRICS_IMMUTABLE``：它是**服务端已记录在案的声明集合**（用户照它改）；
            # - House 的 ``METRIC_NOT_REPORTED``：它是**本次没上报的已声明指标**。
            # 混成一句会让调用方把「库里存着什么」读成「我漏报了什么」。
            if EvalErrorCode.EVAL_METRICS_IMMUTABLE.value in raw_codes:
                message = f"{message}; the evaluation is already declared with {declared}"
                if isinstance(body.get("primaryMetric"), str):
                    message = f"{message} (primary {body['primaryMetric']})"
            else:
                message = f"{message} (missing metrics: {declared})"
        if EvalErrorCode.TERMINAL_STATE_CONFLICT.value in raw_codes:
            # 同一修订已经有另一个终态：把"库里是什么、你要什么"写进文案，否则调用方只知道被拒。
            current = body.get("currentStatus")
            requested = body.get("requestedStatus")
            if isinstance(current, str) and isinstance(requested, str):
                message = f"{message} (revision {body.get('revision')}: {current} already, not {requested})"
        if EvalErrorCode.SEAL_IN_PROGRESS.value in raw_codes:
            # 可重试，但"重试"要等到另一个封口有了确定结果；文案说明是谁在封、等什么。
            sealing = body.get("sealingStatus")
            if isinstance(sealing, str):
                message = (
                    f"{message} (revision {body.get('revision')} is being sealed as {sealing} "
                    "by another request; back off and replay this record once it settles)"
                )
        matching = [EvalErrorCode(c) for c in raw_codes if c in known]
        # **状态码是契约的一部分**：同一个正文在 400 上是"确定拒绝"，在 408/409/5xx 上是
        # "服务端没能给出确定答复"。两者对队列的处置正好相反（删掉死记录 vs 保留重放），
        # 所以下面每个确定判定都必须同时满足状态码。
        if response.status_code == 400 and EvalErrorCode.METRIC_NOT_REPORTED in matching:
            # 确定的业务答复（House 400）：缺的指标在 `metrics` 里。原样重放无效——要补数据，
            # 那是**新记录**；所以 retryable=False，而 `missing_metrics` 让调用方知道补什么。
            raise EvalServerRejection(
                EvalErrorCode.METRIC_NOT_REPORTED,
                missing_metrics=declared,
                message=message,
            )
        if response.status_code == 409 and matching:
            # 多个码时按"最不可恢复"的那个抛：声明写死 / 内容冲突 > 需要换号 > 需要重同步。
            for preferred in (
                EvalErrorCode.DIGEST_MISMATCH,
                EvalErrorCode.EVAL_METRICS_IMMUTABLE,
                EvalErrorCode.TERMINAL_STATE_CONFLICT,
                EvalErrorCode.REVISION_CLOSED,
                EvalErrorCode.STALE_REVISION,
                EvalErrorCode.SEAL_IN_PROGRESS,
            ):
                if preferred in matching:
                    raise EvalServerRejection(
                        preferred,
                        server_revision=body.get("currentRevision"),
                        metrics=declared if preferred is EvalErrorCode.EVAL_METRICS_IMMUTABLE else None,
                        primary_metric=(
                            body.get("primaryMetric")
                            if preferred is EvalErrorCode.EVAL_METRICS_IMMUTABLE
                            and isinstance(body.get("primaryMetric"), str)
                            else None
                        ),
                        current_status=(
                            body.get("currentStatus")
                            if preferred is EvalErrorCode.TERMINAL_STATE_CONFLICT
                            and isinstance(body.get("currentStatus"), str)
                            else None
                        ),
                        requested_status=(
                            body.get("requestedStatus")
                            if preferred is EvalErrorCode.TERMINAL_STATE_CONFLICT
                            and isinstance(body.get("requestedStatus"), str)
                            else None
                        ),
                        message=message,
                    )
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
                "content hash of the dataset version and must not be invented."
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

    def log_summary(self, payload: dict[str, Any]) -> None:
        # 注意：Server 的 summary schema 是严格对象（未知键 400，实测 "body.score" is not allowed），
        # 它只推进水位——分数由 House 从逐题明细聚合，这里不送 score。
        body = {
            "revision": payload["revision"],
            "correct": payload["correct"],
            "incorrect": payload["incorrect"],
            "failed": payload["failed"],
            "unjudged": payload["unjudged"],
            "total": payload["total"],
        }
        url = self._eval_path(payload["eval_id"], "summary")
        self._handle(self._post(url, body))

    def log_sample(self, payload: dict[str, Any]) -> None:
        # samples 的 schema：`sampleId`/`metric` 必填，`value`/`judged`/`output`/`reason` 可选。
        # `None` 不发键（缺省 = 未上报）；但 `""` 是**真实状态**，必须发出去。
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
        body = {"revision": payload["revision"], "samples": [sample]}
        url = self._eval_path(payload["eval_id"], "samples")
        self._handle(self._post(url, body))

    def finish(self, payload: dict[str, Any]) -> None:
        body = {"revision": payload["revision"], "status": payload["status"]}
        url = self._eval_path(payload["eval_id"], "finish")
        self._handle(self._post(url, body))


__all__ = ["HttpEvalTransport"]
