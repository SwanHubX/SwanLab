"""`create_eval()` 公共接口的测试：参数校验、身份解析、状态目录定位与无客户端时的明确失败。"""

from typing import Any, cast

import pytest

from swanlab.sdk.cmd.eval import UnavailableTransport, create_eval
from swanlab.sdk.internal.core_python.eval import RecordingTransport


class FakeRun:
    """真实 ``Run`` 的形状：``id`` 是展示用 run ID，服务端按 ``experiment_id``（CUID）定位实验。"""

    def __init__(
        self,
        run_id: str = "run-abc",
        directory: Any = None,
        experiment_id: Any = "exp-cuid-abc",
        project_id: Any = "proj-cuid-abc",
        workspace: Any = "alice",
        project: Any = "mnist",
    ) -> None:
        self.id = run_id
        self.dir = directory
        self.experiment_id = experiment_id
        self.project_id = project_id
        self.workspace = workspace
        self.project = project


def _kwargs(**over: Any) -> dict[str, Any]:
    base = dict(
        step=1000,
        dataset_name="mnist",
        dataset_version="v2",
        scoring_rule_ref="exact_match@v1",
        metric="accuracy",
    )
    base.update(over)
    return base


def test_returns_running_eval_bound_to_the_run(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    assert ev.state == "RUNNING"
    assert (tmp_path / "eval" / "queue").exists()


def test_binds_to_the_experiment_cuid_not_the_display_run_id(tmp_path):
    """服务端按 `Experiment.cuid` 查实验；用 `Run.id`（展示用 run ID）只会 404。"""
    run = FakeRun(run_id="k8eyu347", directory=tmp_path, experiment_id="xdy9r91az18e71qaus69sbva")
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    assert ev.run_id == "xdy9r91az18e71qaus69sbva"
    assert ev.run_id != run.id


def test_refuses_to_guess_when_the_cuid_is_unknown(tmp_path):
    """拿不到 CUID 时不退回 slug 去猜：那只会把失败推迟到服务端，且错误信息离根因很远。"""
    run = FakeRun(directory=tmp_path, experiment_id=None)
    with pytest.raises(RuntimeError, match="CUID"):
        create_eval(run=run, transport=RecordingTransport(), **_kwargs())


def test_refuses_to_guess_when_the_project_cuid_is_unknown(tmp_path):
    """samples / finish 直写 House 需要 projectId；拿不到时明确拒绝，不拿项目名去猜。"""
    run = FakeRun(directory=tmp_path, project_id=None)
    with pytest.raises(RuntimeError, match="project CUID"):
        create_eval(run=run, transport=RecordingTransport(), **_kwargs())


def test_binds_the_project_cuid_for_direct_house_writes(tmp_path):
    run = FakeRun(directory=tmp_path, project_id="project-cuid-xyz")
    ev = create_eval(run=run, transport=RecordingTransport(), manifest_digest="a" * 64, **_kwargs())
    assert ev.project_id == "project-cuid-xyz"
    ev.log_sample(sample_id="q_1", value=0.5, judged="correct")
    sample = [r for r in ev._queue.pending() if r.kind == "sample"][0]
    assert sample.payload["project_id"] == "project-cuid-xyz"
    assert sample.payload["manifest_digest"] == "a" * 64


def test_needs_a_run():
    with pytest.raises(RuntimeError, match="active run"):
        create_eval(**_kwargs())


def test_unknown_transport_fails_loudly_instead_of_pretending(tmp_path):
    # 没有登录客户端/工作区时默认传输层是"不可上传"，而不是伪装成功
    ev = create_eval(run=FakeRun(directory=tmp_path), **_kwargs())
    assert isinstance(ev._transport, UnavailableTransport)
    assert ev.pending == 1
    # 没有已登录客户端是配置错误，不是"网络抖动"，所以必须抛出来而不是返回 0 条已发送
    with pytest.raises(NotImplementedError, match="upload is unavailable"):
        ev.flush()
    assert ev.pending == 1  # 抛错也不丢记录，路由上线后可重放


def test_manifest_digest_is_forwarded_to_the_run(tmp_path):
    """创建请求必须带非空 digest（服务端的内容寻址要求）；公开入口要能把它传进来。"""
    digest = "a" * 64
    ev = create_eval(
        run=FakeRun(directory=tmp_path), transport=RecordingTransport(), manifest_digest=digest, **_kwargs()
    )
    assert ev.manifest_digest == digest
    create = [r for r in ev._queue.pending() if r.kind == "create"][0]
    assert create.payload["manifest_digest"] == digest


def test_default_transport_is_http_when_the_run_is_online(tmp_path, monkeypatch):
    """在线身份齐备时，公共入口默认给出真正的 HTTP 传输层（复用 SDK 已认证的会话）。"""
    import requests

    from swanlab.sdk.cmd import eval as cmd_eval
    from swanlab.sdk.internal.core_python.eval.http import HttpEvalTransport

    class _Live:
        base_url = "https://api.example.test/api"
        session = requests.Session()

    monkeypatch.setattr(cmd_eval.sdk_client, "current", lambda: _Live())
    ev = create_eval(run=FakeRun(directory=tmp_path), **_kwargs())
    assert isinstance(ev._transport, HttpEvalTransport)


def test_dataset_version_is_rejected_not_rewritten(tmp_path):
    with pytest.raises(ValueError, match="not normalized"):
        create_eval(run=FakeRun(directory=tmp_path), **_kwargs(dataset_version=" v2"))


def test_records_survive_and_replay_later(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    ev.log_sample(sample_id="q_1", value=1.0, judged="correct")
    first_transport = cast(RecordingTransport, ev._transport)
    # simulate a new process that picks the same eval back up
    again = create_eval(run=run, transport=RecordingTransport(), eval_id=ev.eval_id, **_kwargs())
    assert again.pending == 2  # 续传：create（首次入队的那条）+ sample，不重复入队 create
    again_transport = cast(RecordingTransport, again._transport)
    assert again.flush() == 2
    assert [name for name, _ in again_transport.calls] == ["create", "log_sample"]
    assert first_transport.calls == []


def test_resuming_with_digest_repairs_the_pending_create_record(tmp_path):
    """不带 digest 只能得到"仅本地"的评测；续传补 digest 时必须把队里那条 null create 一起修好。"""
    digest = "b" * 64
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    assert ev.pending == 1
    assert [r for r in ev._queue.pending() if r.kind == "create"][0].payload["manifest_digest"] is None

    resumed = create_eval(
        run=run,
        transport=RecordingTransport(),
        eval_id=ev.eval_id,
        manifest_digest=digest,
        **_kwargs(),
    )
    creates = [r for r in resumed._queue.pending() if r.kind == "create"]
    assert len(creates) == 1  # 没有重复入队 create
    assert creates[0].payload["manifest_digest"] == digest
    assert resumed.manifest_digest == digest
    assert resumed.flush() == 1
    assert resumed.pending == 0


def test_resume_without_digest_adopts_the_queued_digest(tmp_path):
    digest = "c" * 64
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), manifest_digest=digest, **_kwargs())
    again = create_eval(run=run, transport=RecordingTransport(), eval_id=ev.eval_id, **_kwargs())
    assert again.manifest_digest == digest


def test_resume_with_a_different_digest_is_rejected(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), manifest_digest="a" * 64, **_kwargs())
    with pytest.raises(ValueError, match="immutable"):
        create_eval(
            run=run,
            transport=RecordingTransport(),
            eval_id=ev.eval_id,
            manifest_digest="b" * 64,
            **_kwargs(),
        )


def test_public_type_stub_declares_create_eval():
    """`swanlab/__init__.pyi` 是顶层公开 API 的单一事实源：运行时导出的 create_eval 必须在存根里。"""
    from pathlib import Path

    import swanlab

    stub = Path(swanlab.__file__).with_name("__init__.pyi").read_text(encoding="utf-8")
    assert "def create_eval(" in stub
    assert '"create_eval"' in stub


def test_renamed_parameters_are_carried_into_the_handle_and_queue(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(
        run=run,
        transport=RecordingTransport(),
        step=100,
        scoring_rule_ref="exact_match@v1",
        dataset_name="mnist",
        dataset_version="v2",
        metrics=["f1", "accuracy"],
        checkpoint_id="ck_cuid",
        target_samples=100,
        manifest_digest="a" * 64,
    )
    assert ev.dataset_name == "mnist"
    assert ev.scoring_rule_ref == "exact_match@v1"
    assert ev.metrics == ("f1", "accuracy")
    assert ev.metric == "f1"  # metrics[0] 即主指标，没有 primary 参数
    assert ev.checkpoint_id == "ck_cuid"
    assert ev.target_samples == 100
    create = [r for r in ev._queue.pending() if r.kind == "create"][0]
    assert create.payload["scoring_rule_ref"] == "exact_match@v1"
    assert create.payload["dataset_name"] == "mnist"
    assert create.payload["metrics"] == ["f1", "accuracy"]
    assert create.payload["checkpoint_id"] == "ck_cuid"
    assert create.payload["target_samples"] == 100
    assert "primary_metric" not in create.payload


def test_removed_primary_and_legacy_parameter_names_are_not_accepted(tmp_path):
    run = FakeRun(directory=tmp_path)
    for legacy in (
        {"dataset": "mnist"},
        {"scoring_rule": "exact_match@v1"},
        {"total_samples": 100},
        {"checkpoint": "ck_cuid"},
        {"primary": "accuracy"},
    ):
        with pytest.raises(TypeError):
            create_eval(run=run, transport=RecordingTransport(), **_kwargs(**legacy))
