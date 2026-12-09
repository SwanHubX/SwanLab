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
