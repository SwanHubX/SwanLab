"""`create_eval()` 返回的对象：本地校验 + 离线队列 + 修订号。

这一层刻意**不做**网络调用：所有上报先入队，由 ``flush()`` 交给传输层（create 走 Server，
samples / finish 直连 House）。摘要、计数、覆盖全部由 House 从 samples 现算，因此 v1.1 的
未发布 API 里不再有 ``log()``：``log_sample()`` 打开修订，``finish(status)`` 封当前修订。

状态机与校验都在本地完成：

- 创建即 ``RUNNING``；``finish()`` 之后不可再上报（``log_sample`` 抛错）；
- 要出更高修订：``reopen_revision()`` 把状态带回 ``RUNNING`` 并打开下一个修订，或用同一
  ``eval_id`` 续传（新对象从修订号状态文件继续，首条样本进入 N+1）；再 ``finish()`` 封口；
  已确认封口（``REVISION_CLOSED``）的旧修订待发记录不会再重放，并计入 ``closed_dropped``；
- ``log_sample()`` 要求 sample_id 合法且在本评测内唯一；
- ``dataset_version`` 必须已归一化，未归一化直接拒绝而不是替调用方改写。
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any, Optional, Union

from .errors import EvalErrorCode, EvalMediaUploadError, EvalServerRejection
from .ids import is_valid_eval_id, is_valid_manifest_digest, new_eval_id
from .media import (
    MEDIA_ROLES,
    media_local_path,
    prepare_media,
    remove_staged_media,
)
from .queue import EvalQueue, QueueRecord
from .refs import ensure_metric_id, ensure_scoring_rule_ref
from .revisions import RevisionCounter
from .samples import SampleRegistry
from .transport import EvalTransport, RecordingTransport
from .versioning import ensure_normalized_version

RUNNING = "RUNNING"
FINISHED = "FINISHED"
FAILED = "FAILED"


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
        if not isinstance(step, int) or step < 0:
            raise ValueError(f"step must be a non-negative int, got {step!r}")
        if not dataset:
            raise ValueError("dataset must not be empty")
        # 一次评估可以声明多个指标（修订仍是 eval 级：多指标只是同一修订里 metric 不同的行）。
        # `metric` 是单指标的糖，与 `metrics` 二选一。
        #
        # **顺序有语义**：`metrics[0]` 是单指标声明的糖；多指标时必须显式给 primary——
        # 列表页展示主指标、列表排序按它、`log_sample()` 不给 metric 时也记到它。
        if metric is not None and metrics is not None:
            raise ValueError("pass either metric= or metrics=, not both")
        declared = list(metrics) if metrics is not None else ([metric] if metric is not None else [])
        if not declared:
            raise ValueError("one of metric= or metrics= is required")
        if len(set(declared)) != len(declared):
            raise ValueError(f"metrics contains duplicates: {declared}")
        for _m in declared:
            ensure_metric_id(_m)

        # 主指标是**显式字段**，不是位置约定：多指标必须给，单指标可省（无歧义）。
        # 多指标时"取第一个"等于把位置语义偷偷塞回来，而改数组顺序是不会报错的。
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
        if total_samples is not None and (not isinstance(total_samples, int) or total_samples < 0):
            raise ValueError(f"total_samples must be a non-negative int, got {total_samples!r}")

        self.eval_id = eval_id or new_eval_id()
        if not is_valid_eval_id(self.eval_id):
            raise ValueError(
                f"eval_id must match ^[0-9a-f]{{32}}$, got {self.eval_id!r}. "
                "Generate it with swanlab.sdk.internal.core_python.eval.ids.new_eval_id()."
            )

        self.dataset_version = ensure_normalized_version(dataset_version)
        self.dataset = dataset
        self.scoring_rule = scoring_rule
        self.metrics = tuple(declared)
        #: 主指标（显式声明）：列表页展示它、列表排序按它、`log_sample()` 不指定 metric 时用它
        self.primary = primary
        #: 默认上报目标 = 主指标
        self.metric = primary
        self.run_id = run_id
        self.step = step
        self.checkpoint = checkpoint
        self.total_samples = total_samples
        self.dataset_key = dataset_key
        #: 项目的 CUID（不是项目名）：samples / finish 直写 House 时随每次请求携带。
        self.project_id = project_id
        # manifestDigest 由打包方（SDK）给出：House 用它做 datasetVersionId（内容寻址）。
        # v1 由调用方提供或由 dataset 打包流程产生；没有打包流程时不允许静默编造一个。
        # 与服务端同一条正则：64 位小写 hex，本地先挡住，不必等一次往返。
        if manifest_digest is not None and not is_valid_manifest_digest(manifest_digest):
            raise ValueError(f"manifest_digest must be 64 lowercase hex characters, got {manifest_digest!r}")
        self.manifest_digest = manifest_digest

        self._state: str = RUNNING
        self._samples = SampleRegistry()
        # 修订（revision）是"一次完整上报的快照"，不是"一条记录"。逐题判分挂到当前修订上，
        # 由 finish() 封口；这样 House 侧才能区分"同一修订内的真冲突"与"更高修订的合法重评"。
        self._revision_open: bool = False
        self._current_revision: int = 0
        #: 因 STALE_REVISION 被丢弃的过期记录数（不静默：它说明本地水位曾落后于服务端）
        self.stale_dropped: int = 0
        #: 因修订已封口（REVISION_CLOSED）被移出待发队列的旧修订记录数（不静默丢弃）
        self.closed_dropped: int = 0
        self._closed_revisions: set[int] = set()
        self._transport: EvalTransport = transport or RecordingTransport()

        import pathlib

        base = pathlib.Path(state_dir) if state_dir is not None else pathlib.Path(".swanlab/eval")
        self._state_dir = base
        self._queue = EvalQueue(base / "queue", self.eval_id)
        self._revisions = RevisionCounter(base / "revisions" / f"{self.eval_id}.json", self.eval_id)

        # 续传：把队列里还没确认的 (metric, sample_id) 回填进查重集合，否则重启后同一对在本地
        # 能通过、到服务端却撞上同一行键（服务端按 (sampleId, metric) 唯一）。
        pending = self._queue.pending()
        # create 记录可能在"仅本地"时入队（没有 manifest_digest）：续传补上 digest 时必须同时
        # 修好那条已入队的 create，否则它会永远以 null 重放、每次都失败。
        self._reconcile_pending_create(pending)
        self._adopt_queued_samples(pending)
        # 崩溃时未确认的样本记录仍属于那个（还没封口的）修订：续传的新样本要落回同一修订，
        # 否则新样本会开到 N+1，而 finish 封的是另一个号。
        self._adopt_open_revision_from_queue(pending)

        # 上一次进程已经把 finish 入队却没拿到确认：服务端可能已封口（也可能没有），本地初始状态
        # 应当与那条记录一致，否则对象会以 RUNNING 对外、而重放成功后状态仍停在 RUNNING。
        self._adopt_queued_finish(pending)

        # 复用一个既有评测（同一 evalId 再来一次，例如进程重启后续传）时，不再重复入队 create：
        # 创建在服务端本就幂等，但重复入队会让队列里出现两条 create，且掩盖"这是续传"这件事。
        if not self._queue.pending() and self._revisions.last_revision == 0:
            self._queue.enqueue("create", 0, self._create_payload())

    def _reconcile_pending_create(self, pending: list[QueueRecord]) -> None:
        """让尚未确认的 ``create`` 记录与本次（续传）声明的 ``manifest_digest`` 一致。

        ``create_eval()`` 允许不带 digest 地创建"仅本地"的评测（入队的 create 里是
        ``manifest_digest: null``，传输层在 ``flush()`` 时拒绝上传）。之后以同一 ``eval_id``
        续传并补上 digest 时，**必须把这条已入队的 create 改掉**：只改内存里的
        ``self.manifest_digest`` 不够，队列里那条 null 记录会永远重放、永远在本地被拒，
        文档写的"续传补齐"路径就变成了死胡同。

        反过来，create 已带 digest 而本次续传没给时，以队列里的为准（它才是服务端即将收到
        的声明，也是 samples/finish 直写 House 要带的 datasetVersionId）；两边给了不同的
        digest 则拒绝——数据集版本的内容身份写定时不可改。
        """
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

    def _adopt_queued_finish(self, pending: list[QueueRecord]) -> None:
        """队列里若有尚未确认的 ``finish``，本地初始终态取它。

        这条记录的含义是"这个修订已被要求封口，但没拿到确认"。以 RUNNING 开局会让对象在服务端
        可能已经封口的情况下继续接收写入；而以它记录的终态开局，重放成功后状态就是对的。
        """
        revisions = [record.revision for record in pending if record.kind in ("sample", "finish")]
        if not revisions:
            return
        latest = max(revisions)
        for record in reversed(pending):
            if record.kind != "finish" or record.revision != latest:
                continue
            status = record.payload.get("status")
            if status in (FINISHED, FAILED):
                self._state = status
                self._current_revision = record.revision
                self._revision_open = False
            return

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
        """直写 House 的 samples / finish 都需要 projectId 与 datasetVersionId（= manifestDigest）。"""
        return {"project_id": self.project_id, "dataset_version_id": self.manifest_digest}

    # ---------------------------------------------------------------- resume

    def _adopt_queued_samples(self, pending: list[QueueRecord]) -> None:
        """把队列里还没确认的逐题记录登记回查重集合（续传用）。

        逐题记录从多指标协议起自带 ``metric``；更早的单指标队列没有这个字段，只能用**该评测
        创建信封里声明的那个唯一指标**补上：创建记录还在队列里时它是权威来源，创建已被确认、
        信封已出队时退一步用本次续传声明的单指标（旧协议下评测只可能声明一个指标）。两者都
        拿不到时**不猜**，见 :meth:`_resolve_legacy_metric`。

        为什么不能直接跳过这些记录：跳过的代价是查重被悄悄关掉，恢复之后同一 (指标, 样本)
        会再次入队，到服务端才撞上同一行键；那时的报错指向批次，而不是指向「本地漏回填」。
        """
        legacy_metric = self._resolve_legacy_metric(pending)
        unresolved: list[str] = []
        for record in pending:
            if record.kind != "sample":
                continue
            sample_id = record.payload.get("sample_id")
            if not isinstance(sample_id, str):
                continue
            metric = record.payload.get("metric")
            if not isinstance(metric, str) or not metric:
                if legacy_metric is None:
                    unresolved.append(sample_id)
                    continue
                metric = legacy_metric
            self._samples.adopt(metric, sample_id, record.revision)
        if unresolved:
            names = ", ".join(sorted(unresolved)[:3])
            more = "..." if len(unresolved) > 3 else ""
            raise ValueError(
                f"cannot resume eval {self.eval_id}: {len(unresolved)} queued sample record(s) "
                f"({names}{more}) were written before samples carried their own metric, and the "
                f"evaluation's creation envelope is no longer in {self._queue.path}, so which metric "
                "they belong to cannot be recovered. Resume with the single metric= the evaluation "
                "was created with (declare exactly one metric) so those records can be attributed, "
                "or delete that queue file if the queued records are expendable. Resuming with "
                "duplicate detection silently disabled would let the same (metric, sample_id) be "
                "queued again."
            )

    def _adopt_open_revision_from_queue(self, pending: list[QueueRecord]) -> None:
        """队列里若有未封口的样本记录，把当前修订恢复到那一个（续传接续写入）。"""
        sample_revisions = [r.revision for r in pending if r.kind == "sample"]
        if not sample_revisions:
            return
        latest = max(sample_revisions)
        if any(r.kind == "finish" and r.revision >= latest for r in pending):
            return
        self._current_revision = latest
        self._revision_open = True

    def _resolve_legacy_metric(self, pending: list[QueueRecord]) -> Optional[str]:
        """给不含 ``metric`` 的旧逐题记录找出所属指标；没有唯一答案时返回 ``None``。"""
        for record in pending:
            if record.kind != "create":
                continue
            declared = record.payload.get("metrics")
            if isinstance(declared, (list, tuple)):
                names = [name for name in declared if isinstance(name, str) and name]
                # 新形态的信封：声明了多个指标时旧记录无法归属到其中某一个，不能退回主指标猜
                return names[0] if len(names) == 1 else None
            metric = record.payload.get("metric")
            return metric if isinstance(metric, str) and metric else None
        # 信封已出队：旧协议只可能声明一个指标，本次续传恰好也声明了一个时，它就是那个指标
        return self.metrics[0] if len(self.metrics) == 1 else None

    # ---------------------------------------------------------------- actions

    def _ensure_running(self, action: str) -> None:
        if self._state != RUNNING:
            raise RuntimeError(f"cannot {action} an evaluation that is already {self._state}")

    def _open_revision(self) -> int:
        """返回当前修订号；没有打开的修订时分配一个新的。"""
        if not self._revision_open:
            self._current_revision = self._revisions.next()
            self._revision_open = True
        return self._current_revision

    def _resolve_metric(self, metric: Optional[str]) -> str:
        """把一次上报的 metric 解析成声明集合里的那个；未声明即拒绝。"""
        if metric is None:
            return self.metric
        if metric not in self.metrics:
            raise ValueError(f"metric {metric!r} was not declared for this evaluation (declared: {list(self.metrics)})")
        return metric

    JUDGED_VALUES = ("correct", "incorrect", "failed")
    #: output/reason 的单字段上限（SwanArchitect 2026-12-08 定）。**超限直接拒绝，不截断**：
    #: 截断版进库后"短了但看着正常"，日后再补完整版又会变成同一修订两行，SDK 替调用方决定不了。
    #: 单位是 **UTF-8 字节**：House 的 ``tooLong`` 用 Go ``len(string)`` 按字节数限制 4096，
    #: 按 Python 字符数限制会让一个 4096 个汉字的 output 通过本地校验、到 House 才被拒。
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
    ) -> int:
        """上报一条逐题结果，返回它所属的修订号。

        四种合法组合（其余一律拒绝，见 :meth:`_validate_sample_shape`）：

        ====================  =========  ==============================================
        ``judged``           ``value``  含义
        ====================  =========  ==============================================
        ``correct``/``incorrect``  必须有     判出了对错
        ``None``（unjudged）  必须有     有分数、没给判定
        ``failed``            **不得有**   规则跑挂；带分数会让"规则自己否认的分数"进均值
        都没有                —          拒绝：既不贡献覆盖也不贡献判定
        ====================  =========  ==============================================

        ``media`` 可选地携带图片/音频/视频证据，按角色分组：``{"input": [...], "output": [...],
        "reason": [...]}``。每项可以是本地路径、bytes 或二进制文件对象；支持 png/jpeg/webp（图片
        ≤10 MiB）、audio/mpeg 与 audio/wav（音频 ≤25 MiB）、video/mp4 与 video/webm（视频 ≤100 MiB）；
        每个字段最多 8 项（图片+音频+视频合计，允许混排并保持顺序）；可选文件名按 UTF-8 ≤256 字节
        且不含控制字符，图片宽高范围 1..100000。文件在调用点校验并快照到本地队列目录，上传发生在
        ``flush()``；预签名 URL/表单字段不落盘，样本只引用上传成功后的对象 key。
        """
        self._ensure_running("log_sample")
        resolved_metric = self._resolve_metric(metric)
        self._validate_sample_shape(sample_id, value, judged)
        self._validate_free_text(sample_id, output=output, reason=reason)
        # 先校验（不改集合）→ 入队 → 再登记：入队失败时本地状态不动，调用方原样重试不会被误报重复。
        prospective_revision = self._current_revision if self._revision_open else self._revisions.last_revision + 1
        self._samples.check(resolved_metric, sample_id, prospective_revision)
        prepared_media = prepare_media(media, state_dir=self._state_dir, eval_id=self.eval_id)
        # 逐题判分不独立成修订：同一 rev 的样本共享修订号，由 finish() 封当前修订。
        try:
            revision = self._open_revision()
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
            self._queue.enqueue("sample", revision, payload)
        except BaseException:
            remove_staged_media(self._state_dir, prepared_media)
            raise
        self._samples.adopt(resolved_metric, sample_id, revision)
        return revision

    def _validate_free_text(self, sample_id: str, *, output: Optional[str], reason: Optional[str]) -> None:
        """超长自由文本直接拒绝，交回调用方决定（缩短、自行截断、或不传）。

        上限按 **UTF-8 字节数**计，与 House 的 ``tooLong``（Go ``len(s) > 4096``）同一口径：
        一个汉字占 3 字节，所以 4096 个汉字（12288 字节）必须在本地就被拒绝，而不是入队后
        被 House 以 ``OUTPUT_TOO_LONG`` 拒掉。纯 ASCII 时字节数 = 字符数，与旧口径一致。
        """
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
        """拒绝两类对称的坏形状，它们会让 House 的计数口径失真。"""
        if judged is not None and judged not in self.JUDGED_VALUES:
            raise ValueError(f"judged must be one of {self.JUDGED_VALUES} or None, got {judged!r}")
        if value is not None and (not isinstance(value, (int, float)) or isinstance(value, bool)):
            raise TypeError(f"value must be a number, got {type(value).__name__}")
        if isinstance(value, float) and not math.isfinite(value):
            # NaN/Inf 不是合法分数：标准 JSON 表示不了，一旦入队 requests 序列化会抛
            # InvalidJSONError（是 OSError 的子类，被 flush 当成网络失败吞掉），队首永远出不去。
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

    def finish(self, *, status: str = FINISHED) -> None:
        """结束评测（``FINISHED`` 或 ``FAILED``）。已以同一终态结束时重复调用是幂等的。

        封口可能被服务端拒绝，而拒绝之后本地状态以**服务端的事实**为准：

        - 缺指标（``METRIC_NOT_REPORTED``）→ 本地回退到 ``RUNNING``、该修订重新打开，补报后可再封；
        - 没有样本（``REVISION_HAS_NO_SAMPLES``）→ 同样回退到 ``RUNNING``，补样本后重封；
        - 该修订已是另一个终态（``TERMINAL_STATE_CONFLICT``）→ 本地采纳服务端的终态，不再持有自己的；
        - 5xx / 结果未知 → 本地状态不动，记录保留并按同一修订重放。

        跨进程续传见 :func:`swanlab.create_eval` 的"续传与恢复语义"：新修订要报齐全量指标。
        要出更高修订，可调用 :meth:`reopen_revision` 把状态带回 ``RUNNING`` 后继续写样本。
        """
        if status not in (FINISHED, FAILED):
            raise ValueError(f"status must be {FINISHED} or {FAILED}, got {status!r}")
        if self._state != RUNNING:
            if self._state == status:
                return
            raise RuntimeError(f"evaluation already finished as {self._state}, cannot become {status}")
        # 封口必须封**已经承载数据的那一个修订**：有打开的修订就复用它，否则（例如零样本的
        # FAILED）才新开一个；不能另开 N+1 去封 N 里的样本。
        revision = self._current_revision if self._revision_open else self._open_revision()
        # 先入队再改本地终态：写入失败时对象不能停在一个"服务端永远不会知道"的终态上。
        self._queue.enqueue("finish", revision, {"status": status, "complete": True, **self._house_scope()})
        self._state = status
        self._revision_open = False

    # ---------------------------------------------------------------- transport

    def resync_revision(self, server_revision: int, *, drop_stale: bool = True) -> int:
        """采纳服务端的修订号（``STALE_REVISION`` 之后的必经一步）。

        **重放同一条记录是行不通的**：``STALE_REVISION`` 的含义是"你要写的号小于服务端水位"，
        把水位采纳到本地之后，那条记录仍然是"更小的号"，再发一次只会再被拒一次——原地循环。
        所以默认处置是**丢弃这条过期记录**（它的内容已被更新的修订取代），并记入
        :attr:`stale_dropped`。

        :param server_revision: 服务端当前水位（``currentRevision``）
        :param drop_stale: 是否把队列里所有"号小于新水位"的记录清掉；关掉它只是为了排查
        """
        if server_revision < self._revisions.last_revision:
            raise ValueError(
                f"server revision {server_revision} is behind the local counter "
                f"{self._revisions.last_revision}; refusing to move the watermark backwards"
            )
        self._revisions.adopt(server_revision)
        self._revision_open = False
        self._current_revision = server_revision
        if drop_stale:
            self._drop_records_below(server_revision)
        return self._revisions.last_revision

    def _drop_records_below(self, revision: int) -> int:
        """删掉队列里修订号小于 ``revision`` 的记录（create 除外），返回删除条数。

        被丢弃的样本记录同时释放本地登记与暂存媒体（与 :meth:`_drop_closed_revisions` 一致）：
        它们已被服务端更高水位取代、不会再重放，继续留在磁盘上只会随修订 churn 越积越多。
        """
        kept = []
        dropped = 0
        for record in self._queue.pending():
            if record.kind != "create" and record.revision < revision:
                dropped += 1
                if record.kind == "sample":
                    sample_id = record.payload.get("sample_id")
                    metric = record.payload.get("metric")
                    if isinstance(sample_id, str) and isinstance(metric, str):
                        self._samples.discard(metric, sample_id, record.revision)
                remove_staged_media(self._state_dir, record.payload.get("media"))
                continue
            kept.append(record)
        if dropped:
            self._queue._rewrite(kept)  # noqa: SLF001 - 同一个模块的队列内务
            self.stale_dropped += dropped
        return dropped

    def reopen_revision(self) -> int:
        """结束当前修订并打开更高的修订，返回新修订号。

        用于 rev N 已封口（``FINISHED``/``FAILED``）或 ``REVISION_CLOSED`` 之后继续写：
        本地状态回到 ``RUNNING``，后续 ``log_sample`` 落在 N+1，再由 ``finish`` 封口。
        House 对更高修订写入/封口会把整条评估带回 ``RUNNING``。

        已被服务端确认封口（``REVISION_CLOSED``）的修订留下的待发记录（``create``
        除外）不会再重放，也不会阻塞新修订：它们会移出队列并计入 :attr:`closed_dropped`。
        尚未确认封口的本地记录不受影响（例如刚 ``finish()`` 还没 ``flush()`` 的修订）。
        """
        self._drop_closed_revisions()
        self._state = RUNNING
        self._revision_open = False
        return self._open_revision()

    def _drop_closed_revisions(self) -> int:
        """把已确认封口修订的待发记录（``create`` 除外）移出队列并计数。

        这些记录重放多少次都只会再收到同一个 ``REVISION_CLOSED``，留在队首会把更高
        修订的新样本/封口全部挡住。出队不是静默丢失：每条都计入 :attr:`closed_dropped`，
        同时释放样本标识与本地暂存媒体，调用方可在新修订里重报同一题。
        """
        if not self._closed_revisions:
            return 0
        kept = []
        dropped = 0
        for record in self._queue.pending():
            if record.kind != "create" and record.revision in self._closed_revisions:
                dropped += 1
                if record.kind == "sample":
                    sample_id = record.payload.get("sample_id")
                    metric = record.payload.get("metric")
                    if isinstance(sample_id, str) and isinstance(metric, str):
                        self._samples.discard(metric, sample_id, record.revision)
                remove_staged_media(self._state_dir, record.payload.get("media"))
                continue
            kept.append(record)
        if dropped:
            self._queue._rewrite(kept)  # noqa: SLF001 - 同一个模块的队列内务
            self.closed_dropped += dropped
        return dropped

    #: 按记录类型区分"这条记录本身永远不会成功"的业务拒绝：内容不变，重放多少次都是同一个答复。
    #: 留在队首会把它后面的记录（包括用来补数据的那条）全部挡住，所以让它出队；拒绝照样抛给调用方。
    #: 声明缺失/不一致（``EVAL_NOT_DECLARED``/``DECLARATION_MISMATCH``）是整条评估的配置问题，
    #: 不属于某条样本自身的内容错误，保留记录让错误保持可见。
    DEAD_REJECTIONS = {
        "sample": (
            EvalErrorCode.INVALID_SAMPLE,
            EvalErrorCode.OUTPUT_TOO_LONG,
            EvalErrorCode.METRIC_NOT_DECLARED,
            EvalErrorCode.INVALID_MEDIA,
            EvalErrorCode.MEDIA_OBJECT_INVALID,
        ),
        "finish": (
            EvalErrorCode.METRIC_NOT_REPORTED,
            EvalErrorCode.REVISION_HAS_NO_SAMPLES,
            EvalErrorCode.TERMINAL_STATE_CONFLICT,
        ),
    }

    def flush(self) -> int:
        """按序重放队列，返回成功发送的条数。

        发送函数返回 False（例如网络错误）时立即停止，剩余记录原样留在盘上。
        被 :attr:`DEAD_REJECTIONS` 拒绝的那一条会出队（它永远不可能成功），其余保留。
        ``REVISION_CLOSED`` 表示该修订已被服务端封口：这个修订的待发记录（``create``
        除外）全部移出队列并计入 :attr:`closed_dropped`，避免下一次重放/新修订被它们阻塞。
        """
        sent = 0

        def send(record) -> bool:  # noqa: ANN001
            nonlocal sent
            if record.kind in ("sample", "finish"):
                # 旧版本地队列可能没有直写 House 的字段：用对象当前的身份补齐，避免发空 projectId。
                if not record.payload.get("project_id"):
                    record.payload["project_id"] = self.project_id
                if not record.payload.get("dataset_version_id"):
                    record.payload["dataset_version_id"] = self.manifest_digest
            try:
                if record.kind == "sample":
                    self._upload_sample_media(record)
                method = {
                    "create": self._transport.create,
                    "sample": self._transport.log_sample,
                    "finish": self._transport.finish,
                }[record.kind]
                payload = record.to_payload()
                method(payload)
                if record.kind == "sample":
                    remove_staged_media(self._state_dir, record.payload.get("media"))
                if record.kind == "finish":
                    # 重放成功 = 服务端确已封口：把状态对齐到这条记录（重启后 local 可能是 RUNNING）
                    status = record.payload.get("status")
                    if status in (FINISHED, FAILED) and record.revision == self._revisions.last_revision:
                        self._state = status
                        self._current_revision = record.revision
                        self._revision_open = False
            except (ConnectionError, TimeoutError, OSError):
                # 只把"网络类失败"当作可重试：记录保留，下次重放同一条。
                return False
            except EvalMediaUploadError as exc:
                if exc.retryable:
                    return False
                raise
            except EvalServerRejection as rejection:
                # 各种拒绝的处置不同：刷新水位 / 换修订 / 补数据 / 直接失败。除"这条记录永远不可能
                # 成功"的那几种外，记录一律保留，由调用方按处置结果决定何时重放——flush() 不去猜
                # 该不该改历史。
                if rejection.code is EvalErrorCode.TERMINAL_STATE_CONFLICT and record.kind == "finish":
                    # 服务端说这个修订已经是另一个终态：本地不能继续持有自己的那个。按服务端的
                    # currentStatus 校正（"哪个终态生效"是服务端的事实，不是本地那句 finish()）。
                    self._adopt_server_terminal_state(record.revision, rejection.current_status)
                if (
                    rejection.code in (EvalErrorCode.METRIC_NOT_REPORTED, EvalErrorCode.REVISION_HAS_NO_SAMPLES)
                    and record.kind == "finish"
                ):
                    # 封口因为"缺指标"/"没有样本"被拒 = **这个修订没有封上**。本地要一起回退：
                    # 状态回到 RUNNING、修订重新打开，补报落回同一个修订；否则对象会停在 FINISHED
                    # （连补报都发不出去），或者补报开一个新修订、新修订只带着补报的数据，同样封不上。
                    self._undo_rejected_seal(record.revision)
                if record.kind == "sample" and self._is_dead_rejection(record, rejection):
                    # 这条样本被 House 确定拒绝且已出队；本地不能再把它的标识占住，
                    # 否则调用方修正内容后连重试入口都没有。
                    sample_id = record.payload.get("sample_id")
                    metric = record.payload.get("metric")
                    if isinstance(sample_id, str) and isinstance(metric, str):
                        self._samples.discard(metric, sample_id, record.revision)
                    remove_staged_media(self._state_dir, record.payload.get("media"))
                if rejection.code is EvalErrorCode.REVISION_CLOSED and record.kind != "create":
                    self._closed_revisions.add(record.revision)
                raise rejection
            # 其它异常（例如配置缺失、未知错误）是配置/编程错误，必须让调用方看见，
            # 不能被"0 条已发送"悄悄吞掉；此时记录同样保留在盘上。
            sent += 1
            return True

        try:
            list(self._queue.drain(send, drop_dead=self._is_dead_rejection))
        except EvalServerRejection as rejection:
            if rejection.code is EvalErrorCode.REVISION_CLOSED:
                self._drop_closed_revisions()
            raise
        return sent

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
        return isinstance(exc, EvalServerRejection) and exc.code in self.DEAD_REJECTIONS.get(record.kind, ())

    def _undo_rejected_seal(self, revision: int) -> None:
        """撤销一次被服务端拒绝的封口：状态回到 ``RUNNING``，并把这个修订重新打开。

        两件事必须一起做。只改状态不改修订，补报就会开新修订；只改修订不改状态，``log_sample``
        连调用都会被"已经 FINISHED"挡下——用户明明什么都没封上，却已经动不了了。

        **先看修订号再动状态**：迟到的拒绝属于更早的修订，它说明不了"我现在这个修订"有没有封上，
        拿它把当前状态改回 RUNNING 会把一个已经封好的修订说成还在跑。
        """
        if revision != self._revisions.last_revision:
            return
        self._state = RUNNING
        self._current_revision = revision
        self._revision_open = True

    def _adopt_server_terminal_state(self, revision: int, status: Optional[str]) -> None:
        """服务端说该修订已是另一个终态时，把本地状态校正成**服务端的**那个。

        同样的修订号前提：服务端对 ``revision`` 的回答只对那个修订有效。同修订的终态必须与
        服务端一致——否则对象对外显示 FAILED，而库里是 FINISHED，读回与本地各说一套。
        """
        if revision != self._revisions.last_revision:
            return
        if status not in (FINISHED, FAILED):
            return
        self._state = status
        self._current_revision = revision
        self._revision_open = False

    @property
    def state(self) -> str:
        return self._state

    @property
    def current_revision(self) -> int:
        return self._current_revision

    @property
    def revision_open(self) -> bool:
        return self._revision_open

    @property
    def last_revision(self) -> int:
        return self._revisions.last_revision

    @property
    def pending(self) -> int:
        return len(self._queue.pending())


__all__ = ["EvalRun", "RUNNING", "FINISHED", "FAILED"]
