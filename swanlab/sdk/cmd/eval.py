"""`swanlab.create_eval()`：创建一次评测。

这一层做四件事：参数校验、把状态目录定位到当前 run 的目录下（没有 run 时退回工作目录）、
**解析这次运行在服务端的身份**（实验 CUID、工作区、项目）、按身份选传输层，然后返回
:class:`EvalRun`。

**创建本身不发网络请求**：上报先落盘进离线队列，`flush()` 时才交给传输层。默认传输层是
:class:`HttpEvalTransport`：create 走 Server `POST /projects/:u/:p/evals`，samples / finish
直连 House 公开写路由（复用 SDK 已登录客户端：同一套网关登录态、续期、重试与错误语义）；
离线、本地模式或身份未知时退回 :class:`UnavailableTransport`，此时 `flush()` 明确说明
"不会上传"，而不是让调用方误以为已经上传。

v1.1 尚未发布，本版 API 删除了只上报整组摘要的 `EvalRun.log()`：摘要、计数、覆盖全部由
House 从 samples 现算；`log_sample()` 打开修订，`finish(status)` 封当前修订。
"""

import pathlib
from typing import Any, NoReturn, Optional

from swanlab.sdk.internal.core_python import client as sdk_client
from swanlab.sdk.internal.core_python.eval.http import HttpEvalTransport
from swanlab.sdk.internal.core_python.eval.run import FAILED, FINISHED, EvalRun
from swanlab.sdk.internal.core_python.eval.transport import EvalTransport
from swanlab.sdk.internal.run import get_run, has_run

__all__ = ["create_eval", "UnavailableTransport"]


class UnavailableTransport:
    """没有已登录在线客户端时的传输层：明确失败，不伪装成功。"""

    def _fail(self) -> NoReturn:
        raise NotImplementedError(
            "SwanLab eval upload is unavailable: no authenticated online SDK client was found. "
            "This build can create an evaluation, validate it and queue its records locally, "
            "but cannot send them; records stay in the local queue and can be replayed once an "
            "online client is available."
        )

    def create(self, payload: dict[str, Any]) -> None:
        self._fail()

    def upload_media(self, payload: dict[str, Any]) -> str:
        self._fail()

    def log_sample(self, payload: dict[str, Any]) -> None:
        self._fail()

    def finish(self, payload: dict[str, Any]) -> None:
        self._fail()


def create_eval(
    *,
    step: int,
    dataset: str,
    dataset_version: str,
    scoring_rule: str,
    metric: Optional[str] = None,
    metrics: Optional[list[str]] = None,
    primary: Optional[str] = None,
    checkpoint: Optional[str] = None,
    total_samples: Optional[int] = None,
    manifest_digest: Optional[str] = None,
    run: Any = None,
    eval_id: Optional[str] = None,
    project_id: Optional[str] = None,
    state_dir: Any = None,
    transport: Optional[EvalTransport] = None,
) -> EvalRun:
    """创建一次评测，返回可上报的句柄。

    :param step: 被评的 step
    :param dataset: 项目内数据集名
    :param dataset_version: 不可变版本串，必须已归一化（SDK 不做静默改写）
    :param scoring_rule: 计分规则引用，形如 ``exact_match@v1``
    :param metric: 指标名（与 ``Series.key`` 规则一致）；单指标时用它
    :param metrics: 声明多个指标；与 ``metric`` 二选一
    :param primary: 主指标。**多指标时必填**、且必须是 ``metrics`` 的成员；单指标时可省
        （唯一那个即主指标）。主指标决定列表页展示哪个指标、列表排序按哪个，
        以及 ``log_sample()`` 不指定 metric 时记到哪个——所以它必须是显式字段，不能靠数组顺序
    :param checkpoint: 已登记的 Checkpoint 的 cuid（可选）
    :param total_samples: 目标题数（可选）
    :param manifest_digest: 数据集内容摘要（64 位小写 hex）。服务端用它把数据集版本做成内容寻址的
        实体，**在线创建时必填**；没有打包流程时不能静默编造一个，所以这里不做默认值。省略它
        只能得到"仅本地"的评测（记录可入队，``flush()`` 会在本地拒绝上传）；之后以同一
        ``eval_id`` 续传并补上 ``manifest_digest`` 时，这条尚未确认的 create 记录会就地更新，
        之后即可正常上传。若 create 已带 digest，续传必须给同一个 digest
    :param run: 显式指定 run；省略时使用当前 run
    :param eval_id: 复用既有评测时传入，默认新生成 32 位 hex
    :param project_id: 项目 CUID；省略时取当前 run 的 ``project_id``。samples / finish 直写
        House 需要它（不是项目名）
    :param state_dir: 队列与修订号状态目录，默认在 run 目录下
    :param transport: 传输层。默认按当前运行自动选择：在线且能取到工作区/项目时用
        :class:`HttpEvalTransport`（复用 SDK 已认证的会话），否则用 :class:`UnavailableTransport`
        ——后者不会上传，``flush()`` 会明确说明这一点，而不是假装成功

    **续传与恢复语义**（传 ``eval_id`` 复用既有评测时）：

    - 队列里还没确认的记录会按序重放，已登记的 ``(metric, sample_id)`` 会回填进本地查重集合；
    - create 记录里还没有 ``manifest_digest`` 时，本次续传给出的 digest 会被写回那条记录
      （内存与队列文件一起更新）；create 已带 digest 时以它为准，给出不同的 digest 会被拒绝；
    - 修订号**只前进**：进程重启后新上报会落到新的修订；
    - 因此**跨进程恢复时，新修订里必须把声明的指标全部报齐**再 ``finish()``——服务端按修订
      校验完整性，只补报缺的那一个指标，新修订里仍然缺其余指标（会得到带缺项的拒绝，而不是静默通过）；
    - 同一个进程内不需要这样：``finish()`` 被封口拒绝时（例如缺指标/没有样本）本地状态会
      回退到 ``RUNNING`` 并把那个修订重新打开，补报落回**同一个**修订后可以再封；
    - 要写更高修订：完成 rev N 后调用 ``reopen_revision()``（或续传同一个 ``eval_id``），
      状态回到 ``RUNNING``，下一批样本进入 N+1。
    - 若写入/封口收到 ``REVISION_CLOSED``（该修订已被服务端封口）：该修订的待发记录
      （``create`` 除外）会移出队列并计入 ``EvalRun.closed_dropped``，不会在下次
      ``flush()`` 重放或阻塞新修订；``reopen_revision()`` 后在 N+1 修订重报即可。

    **拒绝与恢复指引**（``EvalServerRejection``）：

    - 先看 ``rejection.retryable``：它表示“同一条记录原样重放是否可能成功”，不是“以后还有救”。
      ``True`` 时记录保留、稍后再次 ``flush()`` 同一条即可（``EVAL_BUSY`` /
      ``MEDIA_STORAGE_UNAVAILABLE`` / ``OUTCOME_UNKNOWN``，``next_action == "retry"``；SDK 不做
      自动退避，也不解析 ``Retry-After``）。
    - ``STALE_REVISION``：``retryable=False``、``next_action == "resync_revision"``；先调用
      ``resync_revision(currentRevision)`` 采纳服务端水位，默认丢弃更旧修订的待发记录并计入
      ``EvalRun.stale_dropped``（句柄内可读计数，不持久化到磁盘）。
    - ``REVISION_CLOSED``：``retryable=False``、``next_action == "reopen_revision"``；不要重放
      同一条记录，调用 ``reopen_revision()`` 开 N+1。已确认封口修订的待发记录不会在重启或
      reopen 后阻塞新修订，其清理计数为 ``EvalRun.closed_dropped``（与 ``stale_dropped`` 一样
      是句柄内可观察计数，不承诺跨句柄累计）。
    - 其它拒绝的 ``next_action``（如 ``report_missing_metrics`` / ``report_samples`` /
      ``adopt_server_status``）见 :class:`swanlab.sdk.internal.core_python.eval.errors.EvalServerRejection`
      类文档的逐码表；错误 ``message`` 缺少指引时也会附带对应提示。

    **媒体证据（图片/音频/视频）示例**：``log_sample(media=...)`` 的 ``input`` / ``output`` / ``reason``
    每个字段接受本地路径、bytes 或二进制文件对象；每字段最多 8 项（图片+音频+视频合计，允许混排并
    保持上报顺序）。图片仅 png/jpeg/webp（单张 ≤10 MiB），音频仅 audio/mpeg、audio/wav（单张 ≤25 MiB），
    视频仅 video/mp4、video/webm（单张 ≤100 MiB）；可选文件名按 UTF-8 ≤256 字节且不含控制字符，
    图片宽高范围 1..100000。
    媒体先快照到本地队列；``flush()`` 时先领取 Server 的预签名 POST policy 上传，成功后才把
    服务端生成的 key 写进样本引用。预签名 URL 与表单字段不落盘：

    >>> ev = swanlab.create_eval(step=100, dataset="vqa", dataset_version="v1",
    ...                          scoring_rule="accuracy@v1", metric="accuracy",
    ...                          manifest_digest=dataset_digest)
    >>> ev.log_sample(
    ...     sample_id="q_1", value=1.0, judged="correct", output="a red apple",
    ...     media={
    ...         "input": ["images/q_1.png", "audio/question.wav"],
    ...         "output": [answer_png_bytes, "video/answer.mp4"],
    ...         "reason": [open("images/q_1_reason.jpg", "rb")],
    ...     },
    ... )
    >>> ev.flush()
    >>> ev.finish()
    """
    target_run = run
    if target_run is None and has_run():
        target_run = get_run()
    if target_run is None:
        raise RuntimeError("create_eval() needs an active run: call swanlab.init() first, or pass run=...")

    # 服务端按 `Experiment.cuid` 查实验，`Run.id` 是展示用 ID（发过去只会 404）。取不到 CUID 时
    # **不猜**：猜错的后果是创建失败在服务端、错误信息离根因很远。
    run_id = getattr(target_run, "experiment_id", None)
    if not run_id:
        raise RuntimeError(
            "create_eval() needs the experiment CUID of an online run: the server looks experiments up by "
            "cuid, and Run.id is only the display id. Call swanlab.init() in online mode first (a local or "
            "offline run has no server-side experiment). If you use a non-default core, note that the "
            "identity is only exposed by the built-in Python core."
        )

    # samples / finish 直连 House，必须带 projectId（项目 CUID，不是项目名）。Run 暴露只读
    # `project_id`（取自当前在线上下文）；拿不到时明确拒绝，不去查/猜一个项目 ID。
    resolved_project_id = project_id or getattr(target_run, "project_id", None)
    if not resolved_project_id:
        raise RuntimeError(
            "create_eval() needs the project CUID of an online run: samples and finish are written "
            "directly to House and require projectId. Call swanlab.init() in online mode first, or "
            "pass project_id=<project CUID>."
        )

    if state_dir is None:
        base = getattr(target_run, "dir", None)
        state_dir = pathlib.Path(base) / "eval" if base else pathlib.Path.cwd() / ".swanlab" / "eval"

    return EvalRun(
        run_id=str(run_id),
        manifest_digest=manifest_digest,
        step=step,
        dataset=dataset,
        dataset_version=dataset_version,
        scoring_rule=scoring_rule,
        metric=metric,
        metrics=metrics,
        primary=primary,
        checkpoint=checkpoint,
        total_samples=total_samples,
        eval_id=eval_id,
        project_id=str(resolved_project_id),
        state_dir=state_dir,
        transport=transport or _default_transport(target_run),
    )


def _default_transport(target_run: Any) -> EvalTransport:
    """按当前运行选择默认传输层：能拿到在线身份就用 HTTP，否则明确不可上传。"""
    live = sdk_client.current()
    workspace = getattr(target_run, "workspace", None)
    project = getattr(target_run, "project", None)
    if live is None or not workspace or not project:
        return UnavailableTransport()
    # 走客户端而不是裸会话：每次请求都经过 `Client.request()`，登录态续期与重试策略都生效。
    return HttpEvalTransport.from_client(live, username=workspace, project=project)


_ = (FINISHED, FAILED)  # re-exported for callers that need the status constants
