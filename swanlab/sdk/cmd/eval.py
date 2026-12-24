"""`swanlab.create_eval()`：创建一次评测并返回可上报的句柄。

这一层做四件事：参数校验、把状态目录定位到当前 run 的目录下（没有 run 时退回工作目录）、
**解析这次运行在服务端的身份**（实验 CUID、工作区、项目）、按身份选传输层，然后返回
:class:`EvalRun`。

**创建本身不发网络请求**：上报先落盘进离线队列，`flush()` 时才交给传输层。默认传输层是
:class:`HttpEvalTransport`：

- create 与 `finish(status)` 走 Server；
- `report(...)`（用户算好的最终聚合）与 `log_sample(...)`（可选的逐题明细）直连 House
  公开写路由（复用 SDK 已登录客户端：同一套网关登录态、续期、重试与错误语义）。

House 不做任何从样本到 summary 的聚合；summary 只来自 `report(...)`。两者互不推导、互不覆盖。
创建时仍必须声明 metric 集合；SDK 在 `finish(FINISHED)` 前要求每个声明 metric 都已有聚合记录
（已确认或仍在队列），`finish(FAILED)` 可以没有任何指标。`finish(status)` 只更新展示状态，
可任意覆盖，不封口任何数据。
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

    def report(self, payload: dict[str, Any]) -> None:
        self._fail()

    def log_sample(self, payload: dict[str, Any]) -> None:
        self._fail()

    def finish(self, payload: dict[str, Any]) -> None:
        self._fail()


def create_eval(
    *,
    step: int,
    dataset_name: str,
    dataset_version: str,
    scoring_rule_ref: str,
    metric: Optional[str] = None,
    metrics: Optional[list[str]] = None,
    checkpoint_id: Optional[str] = None,
    target_samples: Optional[int] = None,
    manifest_digest: Optional[str] = None,
    run: Any = None,
    eval_id: Optional[str] = None,
    project_id: Optional[str] = None,
    state_dir: Any = None,
    transport: Optional[EvalTransport] = None,
) -> EvalRun:
    """创建一次评测，返回可上报的句柄。

    :param step: 被评的 step
    :param dataset_name: 项目内数据集名
    :param dataset_version: 不可变版本串，必须已归一化（SDK 不做静默改写）
    :param scoring_rule_ref: 计分规则引用，形如 ``exact_match@v1``
    :param metric: 指标名（与 ``Series.key`` 规则一致）；单指标时用它
    :param metrics: 声明多个指标（有序）；与 ``metric`` 二选一，创建时必填。列表首项即主指标
        （``metrics[0]``）：决定列表页展示哪个指标、列表排序按哪个，以及 ``log_sample()``
        不指定 metric 时记到哪个
    :param checkpoint_id: 已登记的 Checkpoint 的 cuid（可选）
    :param target_samples: 目标题数（可选）
    :param manifest_digest: 数据集内容摘要（64 位小写 hex）。服务端用它把数据集版本做成内容寻址的
        实体，**在线创建时必填**；没有打包流程时不能静默编造一个，所以这里不做默认值。省略它
        只能得到"仅本地"的评测（记录可入队，``flush()`` 会在本地拒绝上传）；之后以同一
        ``eval_id`` 续传并补上 ``manifest_digest`` 时，这条尚未确认的 create 记录会就地更新，
        之后即可正常上传。若 create 已带 digest，续传必须给同一个 digest
    :param run: 显式指定 run；省略时使用当前 run
    :param eval_id: 复用既有评测时传入，默认新生成 32 位 hex
    :param project_id: 项目 CUID；省略时取当前 run 的 ``project_id``。report / samples 直写
        House 需要它（不是项目名）
    :param state_dir: 离线队列与本地确认状态目录，默认在 run 目录下
    :param transport: 传输层。默认按当前运行自动选择：在线且能取到工作区/项目时用
        :class:`HttpEvalTransport`（复用 SDK 已认证的会话），否则用 :class:`UnavailableTransport`
        ——后者不会上传，``flush()`` 会明确说明这一点，而不是假装成功

    **上报 API**（句柄方法）：

    - ``report(...)``：上报用户算好的最终聚合，可一次报 1..256 个 metric，每个给有限数
      ``avg_value``，以及可选的 ``reported / valued / total / correct / incorrect / failed /
      unjudged`` 非负整数计数；未给=未知，不推导、不补 0。直写 House
      ``POST /api/house/eval/:evalId/aggregate``，可反复调用、同 metric 后写覆盖整行。
    - ``log_sample(...)``：上报可选的逐题明细，直写 House ``POST /api/house/eval/:evalId/samples``。
      同一条 ``(metric, sample_id)`` 可重报并覆盖，按后写为准；显式 ``metric`` 只做 Series key
      校验，不要求属于创建时声明的 metrics。
    - ``finish(status)``：PATCH Server ``/projects/:u/:p/evals/:evalId/status``，status 可取
      ``RUNNING / FINISHED / FAILED``，任意覆盖。``FINISHED`` 要求每个声明 metric 都已有聚合
      记录（已确认或仍在队列），缺失会抛 ``ValueError`` 并列出缺项；``FAILED`` 不强求聚合。
    - ``flush()``：按入队顺序发送。任一必需聚合在得到 2xx 前，排在它后面的状态记录不会发出；
      确定性拒绝会出队并抛出，瞬时失败保留记录，稍后重试同一条。

    **续传与恢复语义**（传 ``eval_id`` 复用既有评测时）：

    - 队列里还没确认的记录会按原顺序重放；已确认的聚合 metric 与状态保存在 ``state_dir``；
    - create 记录里还没有 ``manifest_digest`` 时，本次续传给出的 digest 会被写回那条记录；
      create 已带 digest 时以它为准，给出不同的 digest 会被拒绝；
    - 同一聚合 metric 可反复上报，后写覆盖；``finish(FINISHED)`` 的本地检查在重启后仍成立；
    - 服务端返回确定拒绝时（如 ``EVAL_NOT_FOUND`` / ``DATASET_VERSION_MISMATCH`` /
      ``INVALID_SAMPLE``），SDK 不无限重试；可重试的 ``EVAL_SCOPE_UNAVAILABLE`` /
      ``MEDIA_STORAGE_UNAVAILABLE`` / ``OUTCOME_UNKNOWN`` 保留记录并等待下一次 ``flush()``。

    **媒体证据（图片/音频/视频）示例**：``log_sample(media=...)`` 的 ``input`` / ``output`` / ``reason``
    每个字段接受本地路径、bytes 或二进制文件对象；每字段最多 8 项（图片+音频+视频合计，允许混排并
    保持上报顺序）。图片仅 png/jpeg/webp（≤10 MiB），音频仅 audio/mpeg、audio/wav（≤25 MiB），
    视频仅 video/mp4、video/webm（≤100 MiB）；可选文件名 ≤256 字节且不含控制字符。媒体先快照到
    本地队列；``flush()`` 时先领取 Server 预签名 POST policy 上传，成功后才把对象 key 写进样本引用。

    只有最终聚合、没有逐题明细的评测::

        >>> ev = swanlab.create_eval(
        ...     step=100, dataset_name="vqa", dataset_version="v1",
        ...     scoring_rule_ref="accuracy@v1", metric="accuracy",
        ...     manifest_digest=dataset_digest,
        ... )
        >>> ev.report(metric="accuracy", avg_value=0.82, reported=500, total=500)
        >>> ev.finish()   # 已覆盖声明的 accuracy
        >>> ev.flush()

    同时上报聚合与逐题明细::

        >>> ev = swanlab.create_eval(
        ...     step=100, dataset_name="vqa", dataset_version="v1",
        ...     scoring_rule_ref="accuracy@v1", metric="accuracy",
        ...     manifest_digest=dataset_digest,
        ... )
        >>> ev.log_sample(
        ...     sample_id="q_1", value=1.0, judged="correct", output="a red apple",
        ...     media={"input": ["images/q_1.png"], "output": [alpha_png_bytes]},
        ... )
        >>> ev.report(metric="accuracy", avg_value=0.82, reported=500, total=500)
        >>> ev.finish()
        >>> ev.flush()
    """
    target_run = run
    if target_run is None and has_run():
        target_run = get_run()
    if target_run is None:
        raise RuntimeError("create_eval() needs an active run: call swanlab.init() first, or pass run=...")

    run_id = getattr(target_run, "experiment_id", None)
    if not run_id:
        raise RuntimeError(
            "create_eval() needs the experiment CUID of an online run: the server looks experiments up by "
            "cuid, and Run.id is only the display id. Call swanlab.init() in online mode first (a local or "
            "offline run has no server-side experiment). If you use a non-default core, note that the "
            "identity is only exposed by the built-in Python core."
        )

    resolved_project_id = project_id or getattr(target_run, "project_id", None)
    if not resolved_project_id:
        raise RuntimeError(
            "create_eval() needs the project CUID of an online run: aggregate and sample writes go "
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
        dataset_name=dataset_name,
        dataset_version=dataset_version,
        scoring_rule_ref=scoring_rule_ref,
        metric=metric,
        metrics=metrics,
        checkpoint_id=checkpoint_id,
        target_samples=target_samples,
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
    return HttpEvalTransport.from_client(live, username=workspace, project=project)


_ = (FINISHED, FAILED)
