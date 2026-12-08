"""`create_eval()` 公共接口的测试：参数校验、状态目录定位、路由未定稿时的明确失败。"""

from typing import Any, cast

import pytest

from swanlab.sdk.cmd.eval import UnavailableTransport, create_eval
from swanlab.sdk.internal.core_python.eval import RecordingTransport


class FakeRun:
    def __init__(self, run_id: str = "run-abc", directory: Any = None) -> None:
        self.id = run_id
        self.dir = directory


def _kwargs(**over: Any) -> dict[str, Any]:
    base = dict(
        step=1000,
        dataset="mnist",
        dataset_version="v2",
        scoring_rule="exact_match@v1",
        metric="accuracy",
    )
    base.update(over)
    return base


def test_returns_running_eval_bound_to_the_run(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    assert ev.state == "RUNNING"
    assert ev.run_id == "run-abc"
    assert (tmp_path / "eval" / "queue").exists()


def test_needs_a_run():
    with pytest.raises(RuntimeError, match="active run"):
        create_eval(**_kwargs())


def test_unknown_transport_fails_loudly_instead_of_pretending(tmp_path):
    ev = create_eval(run=FakeRun(directory=tmp_path), **_kwargs())
    assert isinstance(ev._transport, UnavailableTransport)
    assert ev.pending == 1
    # 路由没实现是配置错误，不是"网络抖动"，所以必须抛出来而不是返回 0 条已发送
    with pytest.raises(NotImplementedError, match="routes are not available yet"):
        ev.flush()
    assert ev.pending == 1  # 抛错也不丢记录，路由上线后可重放


def test_dataset_version_is_rejected_not_rewritten(tmp_path):
    with pytest.raises(ValueError, match="not normalized"):
        create_eval(run=FakeRun(directory=tmp_path), **_kwargs(dataset_version=" v2"))


def test_records_survive_and_replay_later(tmp_path):
    run = FakeRun(directory=tmp_path)
    ev = create_eval(run=run, transport=RecordingTransport(), **_kwargs())
    ev.log(score=0.82, correct=82, incorrect=18)
    first_transport = cast(RecordingTransport, ev._transport)
    # simulate a new process that picks the same eval back up
    again = create_eval(run=run, transport=RecordingTransport(), eval_id=ev.eval_id, **_kwargs())
    assert again.last_revision == 1
    assert again.pending == 2  # 续传：create（首次入队的那条）+ summary，不重复入队 create
    again_transport = cast(RecordingTransport, again._transport)
    assert again.flush() == 2
    assert [name for name, _ in again_transport.calls] == ["create", "log_summary"]
    assert first_transport.calls == []
