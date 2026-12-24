"""评测（Eval v1.2）的客户端句柄：离线队列、校验与三条写入路径。

- ``create`` 走 Server 创建 Eval 定义（metrics 声明必填）；
- ``report(...)`` 与 ``log_sample(...)`` 直连 House，前者报用户算好的最终聚合值，后者报可选
  的逐题明细；两者完全解耦，互不推导、互不覆盖；
- ``finish(status)`` 走 Server 的展示状态 PATCH，不封口任何数据；状态可任意覆盖。

没有版本水位或终态冲突。离线队列按入队顺序重放；``finish(FINISHED)`` 在本地要求
所有声明 metric 都已有聚合记录（已确认或仍在队列），并让状态记录排在必需聚合之后，任何
必需聚合没有得到 2xx 前都不会发送状态。
"""

from __future__ import annotations

import math
import pathlib
from collections.abc import Mapping, Sequence
from typing import Any, Iterable, Optional, Union

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .ids import is_valid_eval_id, is_valid_manifest_digest, new_eval_id
from .media import MEDIA_ROLES, media_local_path, prepare_media, remove_staged_media
from .queue import EvalQueue, QueueRecord
from .refs import ensure_metric_id, ensure_scoring_rule_ref
from .run_status import FAILED, FINISHED, RUNNING
from .samples import validate_sample_id
from .state import EvalStateStore
from .transport import EvalTransport, RecordingTransport
from .versioning import ensure_normalized_version

_REPORT_COUNTS = ("reported", "valued", "total", "correct", "incorrect", "failed", "unjudged")
_REPORT_KEYS = {"metric", "avg_value", "avgValue", *_REPORT_COUNTS}


class EvalRun:
    """一次评测的本地句柄。"""

    def __init__(
        self,
        *,
        run_id: str,
        step: int,
        dataset: str,
        dataset_version: str,
        scoring_rule: str,
        metric: Optional[str] = None,
        metrics: Optional[list[str]] = None,
        primary: Optional[str] = None,
        checkpoint: Optional[Union[str, dict[str, Any]]] = None,
        total_samples: Optional[int] = None,
        dataset_key: Optional[str] = None,
        manifest_digest: Optional[str] = None,
        eval_id: Optional[str] = None,
        project_id: Optional[str] = None,
        state_dir: Any = None,
        transport: Optional[EvalTransport] = None,
    ) -> None:
        if not isinstance(step, int) or isinstance(step, bool) or step < 0:
            raise ValueError(f"step must be a non-negative int, got {step!r}")
        if not dataset:
            raise ValueError("dataset must not be empty")
        if metric is not None and metrics is not None:
            raise ValueError("pass either metric= or metrics=, not both")
        declared = list(metrics) if metrics is not None else ([metric] if metric is not None else [])
        if not declared:
            raise ValueError("one of metric= or metrics= is required")
        if len(set(declared)) != len(declared):
            raise ValueError(f"metrics contains duplicates: {declared}")
        for item in declared:
            ensure_metric_id(item)
        if primary is None:
            if len(declared) > 1:
                raise ValueError(
                    f"primary= is required when declaring multiple metrics {declared}; "
                    "the primary metric decides what the list page shows and what log_sample() "
                    "reports to by default, and it must not be implied by array order"
                )
            primary = declared[0]
        elif primary not in declared:
            raise ValueError(f"primary {primary!r} is not among the declared metrics {declared}")
        ensure_scoring_rule_ref(scoring_rule)
        if total_samples is not None and (
            not isinstance(total_samples, int) or isinstance(total_samples, bool) or total_samples < 0
        ):
            raise ValueError(f"total_samples must be a non-negative int, got {total_samples!r}")

        self.eval_id = eval_id or new_eval_id()
        if not is_valid_eval_id(self.eval_id):
            raise ValueError(f"eval_id must match ^[0-9a-f]{{32}}$, got {self.eval_id!r}")

        self.dataset_version = ensure_normalized_version(dataset_version)
        self.dataset = dataset
        self.scoring_rule = scoring_rule
        self.metrics = tuple(declared)
        self.primary = primary
        self.metric = primary
        self.run_id = run_id
        self.step = step
        self.checkpoint = checkpoint
        self.total_samples = total_samples
        self.dataset_key = dataset_key
        self.project_id = project_id
        self.manifest_digest = manifest_digest

        if manifest_digest is not None:
            if not is_valid_manifest_digest(manifest_digest):
                raise ValueError(f"manifest_digest must be 64 lowercase hex characters, got {manifest_digest!r}")

        path = pathlib.Path(state_dir) if state_dir is not None else pathlib.Path(".swanlab/eval")
        self._state_dir = path
        self._queue = EvalQueue(path / "queue", self.eval_id)
        self._state_store = EvalStateStore(path / "state" / f"{self.eval_id}.json", self.eval_id)
        self._state: str = self._state_store.status
        self._transport: EvalTransport = transport or RecordingTransport()

        pending = self._queue.pending()
        self._reconcile_pending_create(pending)
        self._adopt_pending_status(pending)
        if not pending and not self._state_store.created:
            self._queue.enqueue("create", self._create_payload())

    # ---------------------------------------------------------------- resume

    def _reconcile_pending_create(self, pending: list[QueueRecord]) -> None:
        """让尚未确认的 ``create`` 与本次续传给出的 digest 保持一致。"""
        for record in pending:
            if record.kind != "create":
                continue
            queued = record.payload.get("manifest_digest")
            if not isinstance(queued, str) or not queued:
                queued = None
            if self.manifest_digest is None:
                if queued is not None:
                    self.manifest_digest = queued
                return
            if queued is not None and queued != self.manifest_digest:
                raise ValueError(
                    f"cannot resume eval {self.eval_id} with manifest_digest {self.manifest_digest!r}: "
                    f"its pending create record was written with {queued!r}. An evaluation's dataset "
                    "version content is immutable; resume with the original manifest_digest or use a new eval_id."
                )
            if queued != self.manifest_digest:
                record.payload["manifest_digest"] = self.manifest_digest
                self._queue.persist(record)
            return

    def _adopt_pending_status(self, pending: list[QueueRecord]) -> None:
        """队列里尚未确认的最后一条 status 是本地期望状态。"""
        for record in reversed(pending):
            if record.kind != "finish":
                continue
            status = record.payload.get("status")
            if status in (RUNNING, FINISHED, FAILED):
                self._state = status
            return

    @staticmethod
    def _aggregate_metrics_from_records(records: Iterable[QueueRecord]) -> set[str]:
        result: set[str] = set()
        for record in records:
            if record.kind != "aggregate":
                continue
            items = record.payload.get("metrics")
            if not isinstance(items, list):
                continue
            for item in items:
                if isinstance(item, Mapping) and isinstance(item.get("metric"), str):
                    result.add(item["metric"])
        return result

    def _reported_metrics(self) -> set[str]:
        """已获确认或仍在队列中的聚合 metric 集合。"""
        return set(self._state_store.reported_metrics) | self._aggregate_metrics_from_records(self._queue.pending())

    # ---------------------------------------------------------------- payloads

    def _create_payload(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "step": self.step,
            "dataset": self.dataset,
            "dataset_key": self.dataset_key,
            "dataset_name": self.dataset,
            "manifest_digest": self.manifest_digest,
            "dataset_version": self.dataset_version,
            "scoring_rule": self.scoring_rule,
            "metric": self.metric,
            "metrics": list(self.metrics),
            "primary_metric": self.primary,
            "checkpoint": self.checkpoint,
            "total_samples": self.total_samples,
        }

    def _house_scope(self) -> dict[str, Any]:
        """House 直写请求都带 projectId 与 datasetVersionId（= manifestDigest）。"""
        return {"project_id": self.project_id, "dataset_version_id": self.manifest_digest}

    def _resolve_metric(self, metric: Optional[str]) -> str:
        if metric is None:
            return self.metric
        if metric not in self.metrics:
            raise ValueError(f"metric {metric!r} was not declared for this evaluation (declared: {list(self.metrics)})")
        return metric

    # ---------------------------------------------------------------- report

    @staticmethod
    def _validate_avg_value(metric: str, value: Any) -> float:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise TypeError(f"metric {metric!r}: avg_value must be a number, got {type(value).__name__}")
        try:
            numeric = float(value)
        except OverflowError as exc:
            raise ValueError(f"metric {metric!r}: avg_value must be finite, got {value!r}") from exc
        if not math.isfinite(numeric):
            raise ValueError(f"metric {metric!r}: avg_value must be finite, got {value!r}")
        return numeric

    @staticmethod
    def _validate_count(metric: str, name: str, value: Any) -> int:
        if isinstance(value, bool) or not isinstance(value, int) or value < 0 or value > 0xFFFFFFFFFFFFFFFF:
            raise ValueError(f"metric {metric!r}: {name} must be a non-negative int that fits UInt64, got {value!r}")
        return value

    def _normalize_report_record(self, record: Mapping[str, Any], *, name_hint: Optional[str] = None) -> dict[str, Any]:
        if not isinstance(record, Mapping):
            raise TypeError(f"report item must be a mapping, got {type(record).__name__}")
        unknown = set(record) - _REPORT_KEYS
        if unknown:
            raise ValueError(f"unknown report field(s): {sorted(unknown)}")
        if name_hint is not None and "metric" in record and record.get("metric") != name_hint:
            raise ValueError(
                f"metric {name_hint!r}: embedded metric {record.get('metric')!r} does not match the mapping key"
            )
        metric = name_hint if name_hint is not None else record.get("metric")
        if not isinstance(metric, str):
            raise ValueError("report item needs a metric name")
        metric = ensure_metric_id(metric)
        if "avg_value" in record and "avgValue" in record:
            raise ValueError(f"metric {metric!r}: pass either avg_value or avgValue, not both")
        avg_value = record.get("avg_value", record.get("avgValue"))
        if avg_value is None:
            raise ValueError(f"metric {metric!r}: avg_value is required")
        normalized: dict[str, Any] = {
            "metric": metric,
            "avg_value": self._validate_avg_value(metric, avg_value),
        }
        for name in _REPORT_COUNTS:
            value = record.get(name)
            if value is not None:
                normalized[name] = self._validate_count(metric, name, value)
        return normalized

    def _normalize_report_input(
        self,
        metrics: Optional[Union[Mapping[str, Any], Sequence[Mapping[str, Any]]]],
        *,
        metric: Optional[str],
        avg_value: Any,
        counts: Mapping[str, Any],
    ) -> list[dict[str, Any]]:
        if metrics is not None:
            if metric is not None or avg_value is not None or any(v is not None for v in counts.values()):
                raise ValueError("pass either metrics= or metric=/avg_value=/counts, not both")
            if isinstance(metrics, Mapping):
                if not metrics:
                    raise ValueError("report() needs at least one metric")
                source: list[tuple[Optional[str], Mapping[str, Any]]] = []
                for name, spec in metrics.items():
                    if isinstance(spec, Mapping):
                        source.append((name, spec))
                    elif isinstance(spec, (int, float)) and not isinstance(spec, bool):
                        source.append((name, {"avg_value": spec}))
                    else:
                        raise TypeError(f"metrics[{name!r}] must be a mapping or number, got {type(spec).__name__}")
            elif isinstance(metrics, Sequence) and not isinstance(metrics, (str, bytes, bytearray)):
                source = [(None, item) for item in metrics]
            else:
                raise TypeError("metrics= must be a mapping or a sequence of report mappings")
        else:
            if metric is None and avg_value is None and all(v is None for v in counts.values()):
                raise ValueError("report() needs at least one metric")
            source = [
                (
                    metric,
                    {
                        **({"avg_value": avg_value} if avg_value is not None else {}),
                        **{name: value for name, value in counts.items() if value is not None},
                    },
                )
            ]

        if not 1 <= len(source) <= 256:
            raise ValueError(f"report() accepts 1..256 metrics per call, got {len(source)}")
        normalized: list[dict[str, Any]] = []
        seen: set[str] = set()
        for hint, record in source:
            item = self._normalize_report_record(record, name_hint=hint)
            if item["metric"] in seen:
                raise ValueError(f"duplicate metric in report(): {item['metric']!r}")
            seen.add(item["metric"])
            normalized.append(item)
        return normalized

    def report(
        self,
        metrics: Optional[Union[Mapping[str, Any], Sequence[Mapping[str, Any]]]] = None,
        *,
        metric: Optional[str] = None,
        avg_value: Optional[float] = None,
        reported: Optional[int] = None,
        valued: Optional[int] = None,
        total: Optional[int] = None,
        correct: Optional[int] = None,
        incorrect: Optional[int] = None,
        failed: Optional[int] = None,
        unjudged: Optional[int] = None,
    ) -> None:
        """上报用户算好的最终聚合指标（入离线队列，由 :meth:`flush` 发到 House）。

        单指标可直接传关键字::

            ev.report(metric="accuracy", avg_value=0.82, reported=500, total=500)

        多指标时传 mapping（metric -> 数值或带 ``avg_value`` 的 mapping），或传一个列表::

            ev.report({"accuracy": {"avg_value": 0.82, "reported": 500}, "f1": 0.77})
            ev.report([{"metric": "accuracy", "avg_value": 0.82}, {"metric": "f1", "avg_value": 0.77}])

        ``avg_value`` 是有限数，必填；七个计数（``reported`` / ``valued`` / ``total`` /
        ``correct`` / ``incorrect`` / ``failed`` / ``unjudged``）均为可选非负整数，未给就不发送，
        不推导、不补 0、不做跨字段一致性检测。可反复调用，同 metric 后写覆盖整行。
        """
        counts = {
            "reported": reported,
            "valued": valued,
            "total": total,
            "correct": correct,
            "incorrect": incorrect,
            "failed": failed,
            "unjudged": unjudged,
        }
        normalized = self._normalize_report_input(metrics, metric=metric, avg_value=avg_value, counts=counts)
        self._queue.enqueue(
            "aggregate",
            {"metrics": normalized, **self._house_scope()},
        )

    # ---------------------------------------------------------------- samples

    JUDGED_VALUES = ("correct", "incorrect", "failed")
    FREE_TEXT_LIMIT = 4096

    def log_sample(
        self,
        *,
        sample_id: str,
        value: Optional[float] = None,
        metric: Optional[str] = None,
        judged: Optional[str] = None,
        output: Optional[str] = None,
        reason: Optional[str] = None,
        media: Optional[Mapping[str, Any]] = None,
    ) -> None:
        """上报一条逐题结果（入离线队列，由 :meth:`flush` 发到 House）。

        同一条 ``(metric, sample_id)`` 可重复上报，后写覆盖前一格；本方法不返回修订号。样本与
        聚合完全解耦：只报样本不会派生任何 summary。``judged`` / ``value`` 的合法组合与旧版相同。
        """
        validate_sample_id(sample_id)
        resolved_metric = self._resolve_metric(metric)
        ensure_metric_id(resolved_metric)
        self._validate_sample_shape(sample_id, value, judged)
        self._validate_free_text(sample_id, output=output, reason=reason)
        prepared_media = prepare_media(media, state_dir=self._state_dir, eval_id=self.eval_id)
        try:
            payload: dict[str, Any] = {
                "sample_id": sample_id,
                "metric": resolved_metric,
                "value": value,
                "judged": judged,
                "output": output,
                "reason": reason,
                **self._house_scope(),
            }
            if prepared_media is not None:
                payload["media"] = prepared_media
            self._queue.enqueue("sample", payload)
        except BaseException:
            remove_staged_media(self._state_dir, prepared_media)
            raise

    def _validate_free_text(self, sample_id: str, *, output: Optional[str], reason: Optional[str]) -> None:
        for name, text in (("output", output), ("reason", reason)):
            if text is None:
                continue
            if not isinstance(text, str):
                raise TypeError(f"{name} must be str, got {type(text).__name__}")
            size = len(text.encode("utf-8"))
            if size > self.FREE_TEXT_LIMIT:
                raise ValueError(
                    f"sample {sample_id!r}: {name} is {size} UTF-8 bytes, exceeding "
                    f"{self.FREE_TEXT_LIMIT} (OUTPUT_TOO_LONG, maxLen={self.FREE_TEXT_LIMIT}). "
                    "Shorten it, truncate it yourself, or omit it — SwanLab will not silently "
                    "store a shortened version that looks complete."
                )

    def _validate_sample_shape(self, sample_id: str, value: Optional[float], judged: Optional[str]) -> None:
        if judged is not None and judged not in self.JUDGED_VALUES:
            raise ValueError(f"judged must be one of {self.JUDGED_VALUES} or None, got {judged!r}")
        if value is not None and (not isinstance(value, (int, float)) or isinstance(value, bool)):
            raise TypeError(f"value must be a number, got {type(value).__name__}")
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError(f"sample {sample_id!r}: value must be a finite number, got {value!r}")
        if judged == "failed":
            if value is not None:
                raise ValueError(
                    f"sample {sample_id!r}: judged='failed' must not carry a value — a score the "
                    "scoring rule itself did not stand behind would enter the metric mean"
                )
            return
        if value is None:
            if judged is None:
                raise ValueError(
                    f"sample {sample_id!r}: report a value, a judged verdict, or both. "
                    "A sample with neither contributes to neither coverage nor judgement, and "
                    "would only inflate 'reported'."
                )
            raise ValueError(
                f"sample {sample_id!r}: judged={judged!r} requires a value; a verdict without a score is a caller bug"
            )

    # ---------------------------------------------------------------- finish

    def finish(self, *, status: str = FINISHED) -> None:
        """更新评测展示状态（入队列，由 :meth:`flush` PATCH 到 Server）。

        ``status`` 可为 ``RUNNING`` / ``FINISHED`` / ``FAILED``，任意覆盖，不影响任何数据。
        调用 ``finish(FINISHED)`` 时，SDK 在本地要求每个在创建时声明的 metric 都已有聚合上报
        记录（已确认或仍在队列）；缺项直接 ``ValueError``。``finish(FAILED)`` / ``RUNNING``
        不要求聚合。状态记录总排在调用时之前入队的记录之后。
        """
        if status not in (RUNNING, FINISHED, FAILED):
            raise ValueError(f"status must be one of {(RUNNING, FINISHED, FAILED)}, got {status!r}")
        if status == FINISHED:
            missing = [name for name in self.metrics if name not in self._reported_metrics()]
            if missing:
                raise ValueError(
                    "cannot finish(FINISHED): aggregate report is missing for declared metric(s) "
                    f"{missing}; call report(...) for them before finish()"
                )
        if status == self._state:
            return
        self._queue.enqueue("finish", {"status": status})
        self._state = status

    # ---------------------------------------------------------------- queue replay

    def flush(self) -> int:
        """按入队顺序重放队列，返回成功发送的条数。

        网络/瞬时失败立即停止并保留当前及后续记录；确定拒绝按记录类型出队并抛出。
        ``finish(FINISHED)`` 只有在它之前的必需聚合已全部得到 2xx 时才会发送；如果某个必需
        聚合被确定拒绝，依赖它的待发 status 记录会被撤销、本地状态回到已确认值，调用方修正
        后重新 ``report`` 与 ``finish`` 即可。重启后同样的检查仍成立。
        """
        sent = 0
        dead_records: list[QueueRecord] = []

        def send(record: QueueRecord) -> bool:
            nonlocal sent
            if record.kind in ("aggregate", "sample"):
                if not record.payload.get("project_id"):
                    record.payload["project_id"] = self.project_id
                if not record.payload.get("dataset_version_id"):
                    record.payload["dataset_version_id"] = self.manifest_digest
            try:
                if record.kind == "sample":
                    self._upload_sample_media(record)
                method = {
                    "create": self._transport.create,
                    "aggregate": self._transport.report,
                    "sample": self._transport.log_sample,
                    "finish": self._transport.finish,
                }[record.kind]
                payload = record.to_payload()
                method(payload)
                if record.kind == "create":
                    self._state_store.mark_created()
                elif record.kind == "aggregate":
                    items = record.payload.get("metrics")
                    if isinstance(items, list):
                        self._state_store.mark_reported(
                            item["metric"]
                            for item in items
                            if isinstance(item, Mapping) and isinstance(item.get("metric"), str)
                        )
                elif record.kind == "sample":
                    remove_staged_media(self._state_dir, record.payload.get("media"))
                elif record.kind == "finish":
                    status = record.payload.get("status")
                    if status in (RUNNING, FINISHED, FAILED):
                        self._state_store.set_status(status)
                        self._state = status
            except (ConnectionError, TimeoutError, OSError):
                return False
            except EvalMediaUploadError as exc:
                if exc.retryable:
                    return False
                raise
            except EvalServerRejection as rejection:
                if self._is_dead_rejection(record, rejection):
                    dead_records.append(record)
                    if record.kind == "sample":
                        remove_staged_media(self._state_dir, record.payload.get("media"))
                raise rejection
            sent += 1
            return True

        try:
            list(self._queue.drain(send, drop_dead=self._is_dead_rejection))
        except EvalServerRejection:
            if any(record.kind == "aggregate" for record in dead_records):
                self._revoke_unsatisfied_finish()
            elif any(record.kind == "finish" for record in dead_records):
                self._state = self._state_store.status
            raise
        return sent

    def _revoke_unsatisfied_finish(self) -> None:
        """移除不再有前置聚合覆盖的待发 FINISHED 状态，并把本地状态回退到已确认值。"""
        pending = self._queue.pending()
        covered = set(self._state_store.reported_metrics)
        kept: list[QueueRecord] = []
        removed = False
        for record in pending:
            if record.kind == "aggregate":
                covered |= self._aggregate_metrics_from_records([record])
            if record.kind == "finish" and record.payload.get("status") == FINISHED:
                if any(name not in covered for name in self.metrics):
                    removed = True
                    continue
            kept.append(record)
        if removed:
            self._queue._rewrite(kept)  # noqa: SLF001 - 同一个模块的队列内务
            self._state = self._state_store.status

    def _upload_sample_media(self, record: QueueRecord) -> None:
        """在写 sample 前上传尚未上传的媒体；成功后把 key 落队列，重试不再重复上传。"""
        media = record.payload.get("media")
        if not media:
            return
        if not isinstance(media, Mapping):
            raise RuntimeError("queued sample media must be an object")
        for role in MEDIA_ROLES:
            items = media.get(role, [])
            if not isinstance(items, list):
                raise RuntimeError(f"queued sample media[{role!r}] must be a list")
            for item in items:
                if not isinstance(item, dict):
                    raise RuntimeError(f"queued sample media[{role!r}] item must be an object")
                existing_key = item.get("key")
                if isinstance(existing_key, str) and existing_key:
                    continue
                local_file = media_local_path(self._state_dir, item)
                if local_file is None or not local_file.exists():
                    raise RuntimeError(
                        f"queued sample media file is missing for role {role!r}; cannot upload this sample"
                    )
                data = local_file.read_bytes()
                upload_payload = {
                    "project_id": record.payload.get("project_id"),
                    "eval_id": record.eval_id,
                    "mime_type": item.get("mime_type"),
                    "size": len(data),
                    "data": data,
                }
                if item.get("name") is not None:
                    upload_payload["name"] = item["name"]
                key = self._transport.upload_media(upload_payload)
                if not isinstance(key, str) or not key:
                    raise RuntimeError("media upload did not return an object key")
                item["key"] = key
                self._queue.persist(record)
                try:
                    local_file.unlink(missing_ok=True)
                except OSError:
                    pass

    def _is_dead_rejection(self, record: Any, exc: BaseException) -> bool:
        if not isinstance(exc, EvalServerRejection):
            return False
        permanent = {
            EvalErrorCode.INVALID_PARAMETER,
            EvalErrorCode.INVALID_AGGREGATE,
            EvalErrorCode.INVALID_SAMPLE,
            EvalErrorCode.OUTPUT_TOO_LONG,
            EvalErrorCode.INVALID_MEDIA,
            EvalErrorCode.MEDIA_OBJECT_INVALID,
            EvalErrorCode.EVAL_NOT_FOUND,
            EvalErrorCode.DATASET_VERSION_MISMATCH,
        }
        if record.kind in ("sample", "aggregate"):
            return exc.code in permanent
        if record.kind == "finish":
            return exc.code in {EvalErrorCode.INVALID_PARAMETER, EvalErrorCode.EVAL_NOT_FOUND}
        return False

    @property
    def state(self) -> str:
        return self._state

    @property
    def pending(self) -> int:
        return len(self._queue.pending())

    @property
    def reported_metrics(self) -> frozenset[str]:
        return frozenset(self._reported_metrics())


__all__ = ["EvalRun", "RUNNING", "FINISHED", "FAILED"]
