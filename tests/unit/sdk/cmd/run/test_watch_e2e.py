"""
@author: Nexisato
@file: test_watch_e2e.py
@time: 2026/12/9
@description: swanlab.watch() / swanlab.unwatch() 顶层 API：导出、存根、委托与生命周期集成
"""

import ast
import inspect
from pathlib import Path
from typing import Any, cast
from unittest.mock import MagicMock

import pytest

import swanlab
from swanlab.sdk.cmd.init import init
from swanlab.sdk.internal.bus import MetricLogEvent

torch = pytest.importorskip("torch")

_STUB_PATH = Path(swanlab.__file__).parent / "__init__.pyi"


def _stub_tree() -> ast.Module:
    return ast.parse(_STUB_PATH.read_text(encoding="utf-8"))


def _stub_functions(tree: ast.Module) -> dict:
    return {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}


def _stub_all(tree: ast.Module) -> list:
    for node in tree.body:
        if (
            isinstance(node, ast.Assign)
            and isinstance(node.value, ast.List)
            and any(isinstance(target, ast.Name) and target.id == "__all__" for target in node.targets)
        ):
            return [element.value for element in node.value.elts if isinstance(element, ast.Constant)]
    raise AssertionError("__all__ not found in swanlab/__init__.pyi")


def _stub_defaults(node: ast.FunctionDef) -> dict:
    args = node.args.args
    positional = args[len(args) - len(node.args.defaults) :]
    return {argument.arg: ast.literal_eval(default) for argument, default in zip(positional, node.args.defaults)}


class TestExports:
    def test_top_level(self):
        assert callable(swanlab.watch)
        assert callable(swanlab.unwatch)
        assert "watch" in swanlab.__all__
        assert "unwatch" in swanlab.__all__

    def test_sdk_namespace(self):
        import swanlab.sdk as sdk

        assert sdk.watch is swanlab.watch
        assert sdk.unwatch is swanlab.unwatch
        assert "watch" in sdk.__all__
        assert "unwatch" in sdk.__all__

    def test_run_methods_exist(self):
        assert hasattr(swanlab.Run, "watch")
        assert hasattr(swanlab.Run, "unwatch")

    def test_docstring_comes_from_run_method(self):
        """_make_run_cmd 复用 Run 方法文档，无需重复维护"""
        assert swanlab.watch.__doc__ == swanlab.Run.watch.__doc__
        assert swanlab.unwatch.__doc__ == swanlab.Run.unwatch.__doc__
        assert swanlab.watch.__name__ == "watch"
        assert swanlab.unwatch.__name__ == "unwatch"


class TestTypeStub:
    def test_declared_and_exported(self):
        tree = _stub_tree()
        functions = _stub_functions(tree)
        assert "watch" in functions and "unwatch" in functions
        exported = _stub_all(tree)
        assert "watch" in exported and "unwatch" in exported

    def test_watch_signature_matches_implementation(self):
        """存根签名与默认值必须与 Run.watch 的实现一致，避免两处漂移"""
        node = _stub_functions(_stub_tree())["watch"]
        params = inspect.signature(swanlab.Run.watch).parameters
        named = [name for name, param in params.items() if param.kind is not inspect.Parameter.VAR_KEYWORD]
        assert [argument.arg for argument in node.args.args] == [name for name in named if name != "self"]
        assert node.args.kwarg is not None and node.args.kwarg.arg == "kwargs"

        defaults = _stub_defaults(node)
        assert defaults == {name: params[name].default for name in defaults}

    def test_unwatch_signature_matches_implementation(self):
        node = _stub_functions(_stub_tree())["unwatch"]
        params = inspect.signature(swanlab.Run.unwatch).parameters
        named = [name for name, param in params.items() if param.kind is not inspect.Parameter.VAR_KEYWORD]
        assert [argument.arg for argument in node.args.args] == [name for name in named if name != "self"]

        defaults = _stub_defaults(node)
        assert defaults == {name: params[name].default for name in defaults}


class TestDelegation:
    def test_watch_forwards_all_arguments(self):
        run = init(mode="disabled")
        run._components._watcher = MagicMock()
        model = torch.nn.Linear(2, 3)

        run.watch(model, log="parameters", log_freq=2, bins=8, prefix="enc", log_graph=True)

        run._components._watcher.watch.assert_called_once_with(
            model, log="parameters", log_freq=2, bins=8, prefix="enc", log_graph=True
        )

    def test_top_level_watch_reaches_watcher(self):
        run = init(mode="disabled")
        run._components._watcher = MagicMock()
        model = torch.nn.Linear(2, 3)

        swanlab.watch(model)

        run._components._watcher.watch.assert_called_once_with(
            model, log="gradients", log_freq=1000, bins=64, prefix=None
        )

    @pytest.mark.parametrize("models", [None], ids=["all"])
    def test_unwatch_forwards(self, models):
        run = init(mode="disabled")
        run._components._watcher = MagicMock()

        run.unwatch()

        run._components._watcher.unwatch.assert_called_once_with(None)

    def test_top_level_unwatch_single_model(self):
        run = init(mode="disabled")
        run._components._watcher = MagicMock()
        model = torch.nn.Linear(2, 3)

        swanlab.unwatch(model)

        run._components._watcher.unwatch.assert_called_once_with(model)


class TestRequiresActiveRun:
    def test_watch_without_run(self):
        with pytest.raises(RuntimeError):
            swanlab.watch(torch.nn.Linear(2, 3))

    def test_unwatch_without_run(self):
        with pytest.raises(RuntimeError):
            swanlab.unwatch()

    def test_watch_after_finish(self):
        run = init(mode="disabled")
        swanlab.finish()
        with pytest.raises(RuntimeError):
            run.watch(torch.nn.Linear(2, 3))


class TestDisabledMode:
    def test_watch_registers_no_hook(self):
        init(mode="disabled")
        model = torch.nn.Linear(2, 3)

        swanlab.watch(model, log="all", log_freq=1)
        model(torch.randn(4, 2)).sum().backward()

        assert model._forward_hooks == {}
        assert len(model.weight._backward_hooks or {}) == 0
        swanlab.finish()

    def test_validation_still_applies(self):
        init(mode="disabled")
        model = torch.nn.Linear(2, 3)
        with pytest.raises(ValueError):
            swanlab.watch(model, log=cast(Any, "gradient"))
        with pytest.raises(ValueError):
            swanlab.watch(model, log_freq=0)
        with pytest.raises(ValueError):
            swanlab.watch(model, bins=513)
        with pytest.raises(TypeError):
            swanlab.watch(cast(Any, "not-a-model"))
        with pytest.raises(ValueError):
            swanlab.watch([])
        # 校验失败不会污染模型，也不会残留追踪条目
        assert model._forward_hooks == {}
        swanlab.finish()

    def test_unwatch_without_watch(self):
        init(mode="disabled")
        swanlab.unwatch(torch.nn.Linear(2, 3))
        swanlab.unwatch()
        swanlab.finish()


class TestRuntimeMode:
    def test_hooks_follow_run_lifecycle(self):
        """真实模式下 watch 挂上 hook，finish 后 hook 被摘掉"""
        run = init(mode="local")
        model = torch.nn.Linear(2, 3)

        swanlab.watch(model, log="all", log_freq=1)
        assert model._forward_hooks
        assert len(model.weight._backward_hooks or {}) == 1

        model(torch.randn(4, 2)).sum().backward()
        assert set(run._components.watcher.pop_pending()) == {
            "gradients/weight",
            "gradients/bias",
            "parameters/weight",
            "parameters/bias",
        }

        run.unwatch(model)
        assert model._forward_hooks == {}
        assert len(model.weight._backward_hooks or {}) == 0

        swanlab.finish()

    def test_finish_unwatches_automatically(self):
        run = init(mode="local")
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="all", log_freq=1)

        swanlab.finish()

        assert model._forward_hooks == {}
        assert len(model.weight._backward_hooks or {}) == 0
        # finish 后继续 backward 不报错，也不再产生数据
        model(torch.randn(4, 2)).sum().backward()
        assert run._components.watcher.pop_pending() == {}


def _async_result() -> dict:
    """async_log 的返回值函数，放在模块级便于 spawn 模式复用"""
    return {"aux": 1}


def _record_events(monkeypatch, run) -> list:
    """拦截 emitter，记录真正发出的 MetricLogEvent，用于断言 step 与 key 对齐"""
    events = []
    original = run._components.emitter.emit

    def emit(event):
        if isinstance(event, MetricLogEvent):
            events.append(event)
        else:
            original(event)

    monkeypatch.setattr(run._components.emitter, "emit", emit)
    return events


class TestStepAlignment:
    def test_implicit_step_is_shared(self, monkeypatch):
        """watch 采集的直方图与用户指标落在同一个（自增）step"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="all", log_freq=1)

        model(torch.randn(4, 2)).sum().backward()
        swanlab.log({"loss": 0.5})

        assert len(events) == 1
        assert events[0].step == 0  # 全局 step 从 -1 起自增
        assert set(events[0].data) == {
            "loss",
            "gradients/weight",
            "gradients/bias",
            "parameters/weight",
            "parameters/bias",
        }
        swanlab.finish()

    def test_explicit_step_has_no_offset(self, monkeypatch):
        """用户显式传 step 时直方图不错位到上一个 step，也不把全局 step 推爆"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="gradients", log_freq=1)

        for index in range(3):
            model(torch.randn(4, 2)).sum().backward()
            swanlab.log({"loss": float(index)}, step=10 * (index + 1))

        assert [event.step for event in events] == [10, 20, 30]
        for event in events:
            assert {"gradients/weight", "gradients/bias"} <= set(event.data)

        # 全局 step 只被用户显式 step 推进（30），下一次自增是 31
        swanlab.log({"tail": 0})
        assert events[-1].step == 31
        assert "gradients/weight" not in events[-1].data
        swanlab.finish()

    def test_multiple_backwards_in_one_step(self, monkeypatch):
        """同一 step 内多次 forward/backward 只落一份，不产生冗余记录"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="all", log_freq=1)

        for _ in range(3):
            model(torch.randn(4, 2)).sum().backward()
        swanlab.log({"loss": 0.1})

        assert len(events) == 1
        assert len(events[0].data) == 5  # loss + 4 个直方图 key
        swanlab.finish()

    def test_user_key_wins(self, monkeypatch):
        """用户显式 log 的同名 key 覆盖自动采集值"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="gradients", log_freq=1)
        custom = swanlab.Histogram([0.1, 0.2, 0.3])

        model(torch.randn(4, 2)).sum().backward()
        swanlab.log({"gradients/weight": custom})

        assert events[0].data["gradients/weight"] is custom
        assert "gradients/bias" in events[0].data
        swanlab.finish()


class TestPendingConsumption:
    def test_invalid_log_does_not_consume(self, monkeypatch):
        """data / step 校验失败时不消费 pending，下一次有效 log 仍能带上"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="gradients", log_freq=1)
        model(torch.randn(4, 2)).sum().backward()

        swanlab.log(cast(Any, "not-a-dict"))
        swanlab.log({"loss": 1}, step=-1)
        assert events == []

        swanlab.log({"loss": 0.5})
        assert {"gradients/weight", "gradients/bias"} <= set(events[0].data)
        swanlab.finish()

    def test_async_log_does_not_steal_pending(self, monkeypatch):
        """async_log 后台回调不消费 pending，避免抢走主循环的直方图"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="parameters", log_freq=1)
        model(torch.randn(4, 2))

        swanlab.async_log(_async_result, step=5, mode="threading").result()

        assert len(events) == 1
        assert events[0].step == 5
        assert events[0].data == {"aux": 1}

        swanlab.log({"loss": 0.5})
        assert "parameters/weight" in events[1].data
        swanlab.finish()


class TestFinishFlush:
    def test_flush_without_any_log(self, monkeypatch):
        """只 watch 从不 log：finish() 兜底上报，不丢数据"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="all", log_freq=1)
        model(torch.randn(4, 2)).sum().backward()

        swanlab.finish()

        assert len(events) == 1
        assert events[0].step == 0
        assert {"gradients/weight", "parameters/weight"} <= set(events[0].data)

    def test_nothing_to_flush(self, monkeypatch):
        """没有采集到数据时 finish 不产生空事件"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        swanlab.watch(torch.nn.Linear(2, 3), log="all", log_freq=1)

        swanlab.finish()

        assert events == []

    def test_second_run_restarts_numbering(self, monkeypatch):
        """第二个 Run 无残留 hook，模型前缀从 0 重新计数"""
        init(mode="local")
        swanlab.watch([torch.nn.Linear(2, 3), torch.nn.Linear(2, 3)], log="parameters", log_freq=1)
        swanlab.finish()

        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="parameters", log_freq=1)
        model(torch.randn(4, 2))
        swanlab.log({"loss": 0.0})

        assert {"parameters/weight", "parameters/bias"} <= set(events[0].data)
        assert not any(key.startswith("parameters/model_") for key in events[0].data)
        swanlab.finish()


def _watch_keys(monkeypatch, *, prefix: str, log_before_finish: bool) -> list:
    """在同一个模型上跑一次 watch，返回最终上报的自动指标 key（排除用户指标）"""
    run = init(mode="local")
    events = _record_events(monkeypatch, run)
    model = torch.nn.Linear(2, 3)
    swanlab.watch(model, log="parameters", log_freq=1, prefix=prefix)
    model(torch.randn(4, 2))

    if log_before_finish:
        swanlab.log({"loss": 0.5})
    swanlab.finish()

    return sorted(key for event in events for key in event.data if key != "loss")


class TestKeySanitization:
    """自动采集的 key 与用户 key 走同一套清洗规则，两条上报路径结果一致"""

    def test_invalid_key_dropped_in_log_path(self, monkeypatch):
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="parameters", log_freq=1, prefix="bad\nname")
        model(torch.randn(4, 2))

        swanlab.log({"loss": 0.5})

        assert set(events[0].data) == {"loss"}
        swanlab.finish()

    def test_invalid_key_dropped_in_finish_path(self, monkeypatch):
        """兜底上报同样丢弃非法 key，且不会产生空记录"""
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="parameters", log_freq=1, prefix="bad\nname")
        model(torch.randn(4, 2))

        swanlab.finish()

        assert events == []

    def test_long_key_truncated_the_same_in_both_paths(self, monkeypatch):
        """超过 512 字符的自动 key 在 log 与 finish 两条路径上截断结果一致"""
        prefix = "p" * 600

        via_log = _watch_keys(monkeypatch, prefix=prefix, log_before_finish=True)
        via_finish = _watch_keys(monkeypatch, prefix=prefix, log_before_finish=False)

        assert via_log == via_finish
        assert via_log
        assert all(len(key) <= 512 for key in via_log)

    def test_valid_prefix_untouched(self, monkeypatch):
        """合法 key 不会被清洗改动"""
        keys = _watch_keys(monkeypatch, prefix="enc", log_before_finish=True)
        assert keys == ["parameters/enc/bias", "parameters/enc/weight"]

    def test_user_key_still_wins_after_sanitization(self, monkeypatch):
        run = init(mode="local")
        events = _record_events(monkeypatch, run)
        model = torch.nn.Linear(2, 3)
        swanlab.watch(model, log="gradients", log_freq=1)
        custom = swanlab.Histogram([0.1, 0.2])
        model(torch.randn(4, 2)).sum().backward()

        swanlab.log({"gradients/weight": custom})

        assert events[0].data["gradients/weight"] is custom
        swanlab.finish()
