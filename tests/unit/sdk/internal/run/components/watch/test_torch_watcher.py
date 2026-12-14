"""
@author: Nexisato
@file: test_watcher.py
@time: 2026/12/9
@description: TorchWatcher 和 NullWatcher 测试
"""

import gc
import threading
import time
import weakref
from types import SimpleNamespace
from typing import Any, cast
from unittest.mock import MagicMock

import pytest

from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.run.components import _factory_watcher
from swanlab.sdk.internal.run.components.watch import NullWatcher, TorchWatcher, WatcherProtocol, utils
from swanlab.sdk.internal.run.components.watch import watcher as watcher_module

torch = pytest.importorskip("torch")
nn = torch.nn

_INPUT_SHAPE = (2,)


def _model() -> "nn.Module":
    return nn.Linear(2, 3)


def _train_step(model) -> None:
    """执行一次前向和反向计算，触发梯度与参数回调"""
    model(torch.randn(4, *_INPUT_SHAPE)).sum().backward()


def _forward(model) -> None:
    model(torch.randn(4, *_INPUT_SHAPE))


def _collect(watcher: TorchWatcher, models, *, log: str = "parameters", log_freq: int = 1, **kwargs) -> set:
    """注册 + 跑一次 forward，返回本次产生的 key 集合"""
    watcher.watch(models, log=log, log_freq=log_freq, **kwargs)
    for model in _iter_models(models):
        _forward(model)
    return set(watcher.pop_pending())


def _iter_models(models):
    if isinstance(models, dict):
        return list(models.values())
    if isinstance(models, (list, tuple)):
        return list(models)
    return [models]


def _hook_count_forward(model) -> int:
    """模型上已注册的 forward hook 数量"""
    return len(model._forward_hooks)


def _hook_count(param) -> int:
    """参数上已注册的 backward hook 数量"""
    return len(param._backward_hooks or {})


class TestLogModes:
    @pytest.mark.parametrize(
        ("log", "expected"),
        [
            ("gradients", {"gradients/weight", "gradients/bias"}),
            ("parameters", {"parameters/weight", "parameters/bias"}),
            (
                "all",
                {
                    "gradients/weight",
                    "gradients/bias",
                    "parameters/weight",
                    "parameters/bias",
                },
            ),
        ],
    )
    def test_histogram_kinds(self, log, expected):
        """log 决定注册哪些采集回调"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log=log, log_freq=1)
        _train_step(model)
        assert set(watcher.pop_pending()) == expected

    def test_log_none_registers_no_hook(self):
        """log=None 时校验参数后直接返回，不注册回调也不占用模型编号"""
        watcher = TorchWatcher()
        first = _model()
        second = _model()
        watcher.watch(first, log=None, log_freq=1)
        _train_step(first)
        assert watcher.pop_pending() == {}
        assert first._forward_hooks == {}
        assert _hook_count(first.weight) == 0
        assert watcher._models == {}
        assert watcher._model_counter == 0

        # 不应影响后续模型的默认前缀，也不阻碍对同一模型重新启用采集
        watcher.watch(second, log="parameters", log_freq=1)
        _forward(second)
        assert set(watcher.pop_pending()) == {"parameters/weight", "parameters/bias"}

        watcher.watch(first, log="parameters", log_freq=1)
        _forward(first)
        assert set(watcher.pop_pending()) == {"parameters/model_1/weight", "parameters/model_1/bias"}

    @pytest.mark.parametrize("log", ["gradient", "PARAMETERS", 1, True, ["all"]])
    def test_invalid_log(self, log):
        with pytest.raises(ValueError):
            TorchWatcher().watch(_model(), log=log)


class TestLogFreq:
    def test_default_does_not_emit_on_first_step(self):
        """默认 log_freq=1000，第一步不产生数据"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="all")
        _train_step(model)
        assert watcher.pop_pending() == {}

    @pytest.mark.parametrize("log_freq", [1, 2, 3])
    def test_emit_rhythm(self, log_freq):
        """按 forward/backward 次数精确触发"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="gradients", log_freq=log_freq)
        for step in range(1, log_freq * 2 + 1):
            _train_step(model)
            pending = watcher.pop_pending()
            assert bool(pending) is (step % log_freq == 0)

    @pytest.mark.parametrize("log_freq", [0, -1])
    def test_non_positive(self, log_freq):
        with pytest.raises(ValueError):
            TorchWatcher().watch(_model(), log_freq=log_freq)

    @pytest.mark.parametrize("log_freq", [True, False, 1.5, "10", None])
    def test_invalid_type(self, log_freq):
        with pytest.raises(TypeError):
            TorchWatcher().watch(_model(), log_freq=log_freq)


class TestEvalSkip:
    def test_eval_forward_does_not_emit(self):
        """eval() 期间不采集权重直方图"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1)
        model.eval()
        _forward(model)
        assert watcher.pop_pending() == {}

    def test_eval_does_not_consume_log_freq(self):
        """eval 不消耗 log_freq 计数，切回 train 后按原次数采集"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=2)

        model.train()
        _forward(model)  # 计数 1
        assert watcher.pop_pending() == {}

        model.eval()
        _forward(model)  # 计数不推进
        _forward(model)
        assert watcher.pop_pending() == {}

        model.train()
        _forward(model)  # 计数 2 → 触发
        assert set(watcher.pop_pending()) == {"parameters/weight", "parameters/bias"}


class TestNaming:
    def test_single_model_has_no_prefix(self):
        assert _collect(TorchWatcher(), _model()) == {"parameters/weight", "parameters/bias"}

    def test_sequence_model_index(self):
        """序列多模型：首个不带前缀，第二个 model_1"""
        model1, model2 = _model(), _model()
        keys = _collect(TorchWatcher(), [model1, model2])
        assert keys == {
            "parameters/weight",
            "parameters/bias",
            "parameters/model_1/weight",
            "parameters/model_1/bias",
        }

    def test_mapping_uses_keys(self):
        keys = _collect(TorchWatcher(), {"actor": _model(), "critic": _model()})
        assert keys == {
            "parameters/actor/weight",
            "parameters/actor/bias",
            "parameters/critic/weight",
            "parameters/critic/bias",
        }

    def test_prefix_single_model(self):
        assert _collect(TorchWatcher(), _model(), prefix="enc") == {"parameters/enc/weight", "parameters/enc/bias"}

    def test_prefix_sequence(self):
        """序列 + prefix：编号从 model_0 起，首个也带编号"""
        keys = _collect(TorchWatcher(), [_model(), _model()], prefix="enc")
        assert keys == {
            "parameters/enc/model_0/weight",
            "parameters/enc/model_0/bias",
            "parameters/enc/model_1/weight",
            "parameters/enc/model_1/bias",
        }

    def test_prefix_mapping(self):
        keys = _collect(TorchWatcher(), {"actor": _model()}, prefix="ppo")
        assert keys == {"parameters/ppo/actor/weight", "parameters/ppo/actor/bias"}

    def test_multiple_watch_calls_share_counter(self):
        """多次 watch 与一次传多个模型的编号结果一致"""
        watcher = TorchWatcher()
        model1, model2 = _model(), _model()
        watcher.watch(model1, log="parameters", log_freq=1)
        watcher.watch(model2, log="parameters", log_freq=1)
        _forward(model1)
        _forward(model2)
        assert set(watcher.pop_pending()) == {
            "parameters/weight",
            "parameters/bias",
            "parameters/model_1/weight",
            "parameters/model_1/bias",
        }

    def test_gradient_key_order(self):
        """梯度指标 key 以 gradients 开头"""
        watcher = TorchWatcher()
        model1, model2 = _model(), _model()
        watcher.watch([model1, model2], log="gradients", log_freq=1)
        _train_step(model1)
        _train_step(model2)
        assert set(watcher.pop_pending()) == {
            "gradients/weight",
            "gradients/bias",
            "gradients/model_1/weight",
            "gradients/model_1/bias",
        }

    def test_mapping_does_not_consume_counter(self):
        """映射自带名字，不推进自动编号"""
        watcher = TorchWatcher()
        watcher.watch({"actor": _model()}, log="parameters", log_freq=1)
        watcher.watch(_model(), log="parameters", log_freq=1)
        assert watcher._model_counter == 1

    @pytest.mark.parametrize("prefix", ["/ enc /", "enc", "enc/", "  enc  "])
    def test_prefix_is_cleaned(self, prefix):
        assert _collect(TorchWatcher(), _model(), prefix=prefix) == {"parameters/enc/weight", "parameters/enc/bias"}

    def test_blank_prefix_falls_back(self):
        assert _collect(TorchWatcher(), _model(), prefix="   ") == {"parameters/weight", "parameters/bias"}

    def test_invalid_prefix_type(self):
        with pytest.raises(TypeError):
            TorchWatcher().watch(_model(), prefix=cast(Any, 1))

    def test_new_watcher_resets_counter(self):
        """每个 Run 的 watcher 独立编号"""
        watcher1 = TorchWatcher()
        watcher1.watch([_model(), _model()], log="parameters", log_freq=1)
        watcher2 = TorchWatcher()
        assert _collect(watcher2, _model()) == {"parameters/weight", "parameters/bias"}


class TestInvalidModels:
    @pytest.mark.parametrize("models", [[], {}, ()], ids=["empty-list", "empty-dict", "empty-tuple"])
    def test_empty_containers(self, models):
        with pytest.raises(ValueError):
            TorchWatcher().watch(models)

    @pytest.mark.parametrize("models", ["model", 42, None, [_model(), 42], {"actor": 42}], ids=lambda x: str(x)[:12])
    def test_not_a_module(self, models):
        with pytest.raises(TypeError):
            TorchWatcher().watch(models)

    def test_nested_non_module_in_sequence(self):
        with pytest.raises(TypeError):
            TorchWatcher().watch([_model(), "not-a-model"])


class TestDuplicate:
    def test_watch_twice(self):
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model)
        with pytest.raises(ValueError):
            watcher.watch(model)

    def test_same_model_twice_in_one_call(self):
        model = _model()
        with pytest.raises(ValueError):
            TorchWatcher().watch([model, model])

    def test_same_model_under_two_names(self):
        model = _model()
        with pytest.raises(ValueError):
            TorchWatcher().watch({"a": model, "b": model})

    def test_idx_collision_is_rejected_and_rolls_back(self):
        watcher = TorchWatcher()
        models = [_model(), _model(), _model()]
        watcher.watch(models[0], log="parameters", log_freq=1)
        watcher.watch(models[1], log="parameters", log_freq=1)

        with pytest.raises(ValueError, match="model prefix"):
            watcher.watch(models[2], log="parameters", log_freq=1, idx=0)

        assert watcher._model_counter == 2
        assert len(watcher._models) == 2
        assert _hook_count_forward(models[2]) == 0

        watcher.watch(models[2], log="parameters", log_freq=1)
        for model in models:
            _forward(model)
        keys = set(watcher.pop_pending())
        assert len(keys) == 6
        assert "parameters/model_2/weight" in keys

    def test_duplicate_mapping_path_is_rejected(self):
        watcher = TorchWatcher()
        first, second = _model(), _model()
        watcher.watch({"actor": first}, log="parameters", log_freq=1)

        with pytest.raises(ValueError, match="model prefix"):
            watcher.watch({"actor": second}, log="parameters", log_freq=1)

        assert _hook_count_forward(second) == 0
        _forward(first)
        assert set(watcher.pop_pending()) == {"parameters/actor/weight", "parameters/actor/bias"}

    def test_automatic_path_cannot_collide_with_mapping(self):
        watcher = TorchWatcher()
        models = [_model(), _model(), _model()]
        watcher.watch({"model_1": models[0]}, log="parameters", log_freq=1)
        watcher.watch(models[1], log="parameters", log_freq=1)

        with pytest.raises(ValueError, match="model prefix"):
            watcher.watch(models[2], log="parameters", log_freq=1)

        assert watcher._model_counter == 1
        assert _hook_count_forward(models[2]) == 0

    def test_lower_nonconflicting_idx_does_not_reset_counter(self):
        watcher = TorchWatcher()
        models = [_model(), _model(), _model()]
        watcher.watch(models[0], log="parameters", log_freq=1, idx=5)
        watcher.watch(models[1], log="parameters", log_freq=1, idx=1)
        assert watcher._model_counter == 6

        watcher.watch(models[2], log="parameters", log_freq=1)
        _forward(models[2])
        assert set(watcher.pop_pending()) == {"parameters/model_6/weight", "parameters/model_6/bias"}

    def test_sanitized_key_collision_within_same_model_is_rejected(self):
        """超长前缀导致同一模型的多个参数截断后重名时，应在注册阶段报错并回滚"""
        watcher = TorchWatcher()
        model = _model()
        with pytest.raises(ValueError, match="collides"):
            watcher.watch(model, log="parameters", log_freq=1, prefix="a" * 600)
        assert watcher._models == {}
        assert watcher._model_counter == 0
        assert _hook_count_forward(model) == 0

    def test_sanitized_key_collision_across_models_is_rejected(self):
        """两个仅末尾不同的超长前缀截断后重名时，第二个模型注册应报错并保留第一个模型"""
        watcher = TorchWatcher()
        first = torch.nn.Linear(2, 3, bias=False)
        second = torch.nn.Linear(2, 3, bias=False)
        base = "a" * 600
        watcher.watch(first, log="parameters", log_freq=1, prefix=f"{base}_1")

        with pytest.raises(ValueError, match="collides"):
            watcher.watch(second, log="parameters", log_freq=1, prefix=f"{base}_2")

        assert len(watcher._models) == 1
        assert _hook_count_forward(second) == 0
        _forward(first)
        assert len(watcher.pop_pending()) == 1

    def test_hierarchical_key_collision_across_models_is_rejected(self):
        """不同前缀与子模块名拼出相同最终指标名时，应在注册阶段报错"""
        watcher = TorchWatcher()
        parent = torch.nn.ModuleDict({"a/b": torch.nn.Linear(2, 3, bias=False)})
        child = torch.nn.ModuleDict({"b": torch.nn.Linear(2, 3, bias=False)})
        watcher.watch({"net": parent}, log="parameters", log_freq=1)

        with pytest.raises(ValueError, match="collides"):
            watcher.watch({"net/a": child}, log="parameters", log_freq=1)

        assert _hook_count_forward(child) == 0

    def test_invalid_control_char_in_prefix_is_rejected_at_watch_time(self):
        watcher = TorchWatcher()
        model = _model()
        with pytest.raises(ValueError):
            watcher.watch(model, log="parameters", log_freq=1, prefix="bad\nname")
        assert watcher._models == {}
        assert _hook_count_forward(model) == 0

    def test_dynamic_param_collision_within_same_model_is_skipped(self, monkeypatch):
        """watch 后同模型新增参数若清洗后与已有参数重名，跳过新参数且不覆盖已有直方图"""
        import swanlab.sdk.internal.run.components.watch.watcher as watcher_mod

        warning = MagicMock()
        monkeypatch.setattr(watcher_mod.console, "warning", warning)
        watcher = TorchWatcher()
        model = torch.nn.Linear(2, 3, bias=False)
        watcher.watch(model, log="parameters", log_freq=1, prefix="a" * 600)

        # 动态添加 bias：6 元素 weight 与 3 元素 bias 截断后会落到同一个 512 字符 key
        model.bias = torch.nn.Parameter(torch.randn(3))
        _forward(model)

        pending = watcher.pop_pending()
        assert len(pending) == 1
        hist = next(iter(pending.values()))
        assert sum(hist.values) == 6
        assert any("collides" in call.args[0] for call in warning.call_args_list)

        # 再次 forward 不重复刷屏告警
        warning.reset_mock()
        _forward(model)
        assert not any("collides" in call.args[0] for call in warning.call_args_list)

    def test_dynamic_param_collision_across_models_is_skipped(self, monkeypatch):
        """watch 后新增参数若与另一个已注册模型的指标重名，跳过新参数且不覆盖对方"""
        import swanlab.sdk.internal.run.components.watch.watcher as watcher_mod

        warning = MagicMock()
        monkeypatch.setattr(watcher_mod.console, "warning", warning)

        class _Shell(torch.nn.Module):
            def forward(self, x):
                return x

        watcher = TorchWatcher()
        first = _Shell()
        second = torch.nn.Linear(2, 3, bias=False)
        base = "a" * 600
        watcher.watch(first, log="parameters", log_freq=1, prefix=f"{base}_1")
        watcher.watch(second, log="parameters", log_freq=1, prefix=f"{base}_2")

        # 先记录 second 的 6 元素 weight，再给 first 动态加 3 元素参数并触发 forward
        _forward(second)
        first.extra = torch.nn.Parameter(torch.randn(3))
        _forward(first)

        pending = watcher.pop_pending()
        assert len(pending) == 1
        hist = next(iter(pending.values()))
        assert sum(hist.values) == 6
        assert any("collides" in call.args[0] for call in warning.call_args_list)

    def test_dynamic_param_reserves_key_against_later_watch(self):
        """合法的动态新增参数应正常采集并记入已占用 key，阻止后续模型注册重名指标"""

        class _Container(torch.nn.Module):
            def __init__(self) -> None:
                super().__init__()
                self.layers = torch.nn.ModuleDict()

            def forward(self, x):
                return x

        watcher = TorchWatcher()
        first = _Container()
        watcher.watch({"net": first}, log="parameters", log_freq=1)

        first.layers["a/b"] = torch.nn.Linear(2, 3, bias=False)
        _forward(first)
        pending = watcher.pop_pending()
        assert set(pending) == {"parameters/net/layers.a/b.weight"}

        second = torch.nn.ModuleDict({"b": torch.nn.Linear(2, 3, bias=False)})
        with pytest.raises(ValueError, match="collides"):
            watcher.watch({"net/layers.a": second}, log="parameters", log_freq=1)
        assert _hook_count_forward(second) == 0


class TestRollback:
    def test_multi_model_registration_is_atomic(self, monkeypatch):
        """第二个模型注册失败时，清理第一个模型的回调和追踪信息"""
        watcher = TorchWatcher()
        model1, model2 = _model(), _model()
        real = nn.Linear.register_forward_hook
        calls = []

        def boom(self, hook):
            calls.append(self)
            if len(calls) == 2:
                raise RuntimeError("registration failed")
            return real(self, hook)

        with monkeypatch.context() as patch:
            patch.setattr(nn.Linear, "register_forward_hook", boom)
            with pytest.raises(RuntimeError):
                watcher.watch([model1, model2], log="parameters", log_freq=1)

        assert model1._forward_hooks == {}
        assert watcher._models == {}
        assert watcher._model_counter == 0
        # 清理后可以重新 watch，不保留旧 key
        assert _collect(watcher, [model1, model2]) == {
            "parameters/weight",
            "parameters/bias",
            "parameters/model_1/weight",
            "parameters/model_1/bias",
        }

    def test_partial_gradient_hooks_are_removed(self, monkeypatch):
        """部分梯度回调注册失败时，移除已注册的回调"""
        watcher = TorchWatcher()
        model = nn.Sequential(nn.Linear(2, 3), nn.Linear(3, 1))
        real = torch.Tensor.register_hook
        calls = []

        def boom(self, hook):
            calls.append(self)
            if len(calls) == 2:
                raise RuntimeError("registration failed")
            return real(self, hook)

        with monkeypatch.context() as patch:
            patch.setattr(torch.Tensor, "register_hook", boom)
            with pytest.raises(RuntimeError):
                watcher.watch(model, log="gradients")

        assert all(_hook_count(param) == 0 for param in model.parameters())
        assert watcher._models == {}


class TestUnwatch:
    def test_unwatch_single(self):
        watcher = TorchWatcher()
        model1, model2 = _model(), _model()
        watcher.watch([model1, model2], log="all", log_freq=1)
        watcher.unwatch(model1)
        _train_step(model1)
        assert watcher.pop_pending() == {}
        assert model1._forward_hooks == {}
        # 另一个模型不受影响
        _train_step(model2)
        assert set(watcher.pop_pending()) == {
            "gradients/model_1/weight",
            "gradients/model_1/bias",
            "parameters/model_1/weight",
            "parameters/model_1/bias",
        }

    def test_unwatch_sequence(self):
        watcher = TorchWatcher()
        models = [_model(), _model()]
        watcher.watch(models, log="parameters", log_freq=1)
        watcher.unwatch(models)
        for model in models:
            _forward(model)
        assert watcher.pop_pending() == {}

    def test_unwatch_all(self):
        watcher = TorchWatcher()
        models = [_model(), _model()]
        watcher.watch(models, log="parameters", log_freq=1)
        watcher.unwatch()
        for model in models:
            _forward(model)
        assert watcher.pop_pending() == {}
        assert watcher._models == {}
        # 全部卸载后自动编号归零
        assert _collect(watcher, _model()) == {"parameters/weight", "parameters/bias"}

    def test_unwatch_unknown_model_is_noop(self):
        watcher = TorchWatcher()
        watcher.unwatch(_model())

    def test_unwatch_empty_sequence_is_noop(self):
        TorchWatcher().unwatch([])

    def test_rewatch_after_unwatch(self):
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1)
        watcher.unwatch(model)
        watcher.watch(model, log="parameters", log_freq=1)
        _forward(model)
        assert set(watcher.pop_pending()) == {"parameters/weight", "parameters/bias"}

    def test_model_without_trainable_params(self):
        """没有可训练参数的模型仍可登记与卸载"""
        watcher = TorchWatcher()
        model = nn.Linear(2, 3)
        model.requires_grad_(False)
        watcher.watch(model, log="gradients", log_freq=1)
        _forward(model)
        assert watcher.pop_pending() == {}
        watcher.unwatch(model)


class TestPendingBuffer:
    def test_same_key_overwritten(self):
        """同一 step 内多次采集只保留最新一份"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1)
        for _ in range(3):
            _forward(model)
        pending = watcher.pop_pending()
        assert len(pending) == 2

    def test_pop_clears(self):
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1)
        _forward(model)
        assert watcher.pop_pending()
        assert watcher.pop_pending() == {}


class TestIsolation:
    def test_hook_failure_does_not_break_training(self, monkeypatch):
        """分桶异常不影响前向和反向计算"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="all", log_freq=1)

        def boom(*args, **kwargs):
            raise RuntimeError("binning failed")

        with monkeypatch.context() as patch:
            patch.setattr(watcher_module, "tensor_to_histogram", boom)
            _train_step(model)

        assert watcher.pop_pending() == {}

    def test_missing_numpy_fails_before_registration(self, monkeypatch):
        watcher = TorchWatcher()
        model = _model()
        vendor = watcher_module.vendor
        real_import = vendor.importlib.import_module
        monkeypatch.delattr(vendor, "np", raising=False)

        def import_without_numpy(name, *args, **kwargs):
            if name == "numpy":
                raise ModuleNotFoundError("No module named 'numpy'", name="numpy")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(vendor.importlib, "import_module", import_without_numpy)
        with pytest.raises(ImportError) as exc_info:
            watcher.watch(model, log="all", log_freq=1)

        assert 'pip install "swanlab[media]"' in str(exc_info.value)
        assert _hook_count_forward(model) == 0
        assert _hook_count(model.weight) == 0
        assert watcher._models == {}
        assert watcher._model_counter == 0

        watcher.watch(model, log=None)
        assert watcher.pop_pending() == {}
        watcher.unwatch()

    def test_dead_run_skips_collection(self):
        """Run 结束后回调不再采集"""
        watcher = TorchWatcher(is_alive=lambda: False)
        model = _model()
        watcher.watch(model, log="all", log_freq=1)
        _train_step(model)
        assert watcher.pop_pending() == {}

    def test_close_blocks_in_flight_emit_write(self, monkeypatch):
        """已在执行分桶的回调在 close() 后不得再把结果写入缓冲"""
        import swanlab.sdk.internal.run.components.watch.watcher as watcher_mod

        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1)
        real_to_histogram = watcher_mod.tensor_to_histogram

        def close_mid_binning(tensor, bins, **kwargs):
            hist = real_to_histogram(tensor, bins, **kwargs)
            watcher.close()
            return hist

        monkeypatch.setattr(watcher_mod, "tensor_to_histogram", close_mid_binning)
        _forward(model)

        assert watcher.pop_pending() == {}
        assert _hook_count_forward(model) == 0

    def test_model_can_be_collected(self):
        """模型回收后自动清理追踪信息，不延长模型生命周期"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="all", log_freq=1)
        ref = weakref.ref(model)
        del model
        gc.collect()
        assert ref() is None
        assert watcher._models == {}


class TestNullWatcher:
    def test_registers_no_hook(self):
        watcher = NullWatcher()
        model = _model()
        watcher.watch(model, log="all", log_freq=1)
        _train_step(model)
        assert model._forward_hooks == {}
        assert _hook_count(model.weight) == 0
        assert watcher.pop_pending() == {}

    def test_unwatch_is_noop(self):
        watcher = NullWatcher()
        watcher.unwatch()
        watcher.unwatch(_model())

    def test_still_validates(self):
        watcher = NullWatcher()
        with pytest.raises(ValueError):
            watcher.watch(_model(), log="invalid")
        with pytest.raises(ValueError):
            watcher.watch(_model(), log_freq=0)
        with pytest.raises(ValueError):
            watcher.watch(_model(), bins=513)
        with pytest.raises(ValueError):
            watcher.watch([])
        with pytest.raises(TypeError):
            watcher.watch(42)

    def test_satisfies_protocol(self):
        assert isinstance(NullWatcher(), WatcherProtocol)
        assert isinstance(TorchWatcher(), WatcherProtocol)


class TestFactory:
    @staticmethod
    def _ctx(mode: str) -> RunContext:
        return cast(RunContext, SimpleNamespace(config=SimpleNamespace(settings=SimpleNamespace(mode=mode))))

    def test_disabled_returns_null_watcher(self):
        assert isinstance(_factory_watcher(self._ctx("disabled"), None), NullWatcher)

    @pytest.mark.parametrize("mode", ["local", "offline", "online"])
    def test_runtime_modes_return_torch_watcher(self, mode):
        is_alive = lambda: True  # noqa: E731
        watcher = _factory_watcher(self._ctx(mode), is_alive)
        assert isinstance(watcher, TorchWatcher)
        assert watcher._is_alive is is_alive


class TestWandbCompat:
    """支持的 wandb 参数直接映射，不支持的参数提示后忽略"""

    @pytest.fixture(autouse=True)
    def _reset_warnings(self, monkeypatch):
        # 告警是进程级去重，逐例重置才能观察“只提示一次”
        monkeypatch.setattr(utils, "ONCE_LOGGED_REASONS", set())

    @staticmethod
    def _capture_warnings(monkeypatch):
        warning = MagicMock()
        monkeypatch.setattr(utils.console, "warning", warning)
        return warning

    def test_log_graph_warns_once_per_process(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        watcher = TorchWatcher()

        watcher.watch(_model(), log_graph=True, log="parameters", log_freq=1)
        # 第二次调用不应重复提示
        watcher.watch(_model(), log_graph=True, log="parameters")

        warning.assert_called_once()
        assert "log_graph" in warning.call_args.args[0]

    def test_log_graph_false_is_silent(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        TorchWatcher().watch(_model(), log_graph=False)
        warning.assert_not_called()

    def test_num_bins_acts_as_alias(self):
        """num_bins 在 bins 保持默认值时生效"""
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, num_bins=8)
        _forward(model)
        assert len(watcher.pop_pending()["parameters/weight"].values) == 8

    def test_explicit_bins_wins_with_warning(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, bins=16, num_bins=8)
        _forward(model)

        assert len(watcher.pop_pending()["parameters/weight"].values) == 16
        warning.assert_called_once()
        assert "Conflicting" in warning.call_args.args[0]

    def test_explicit_default_bins_64_wins_over_num_bins(self, monkeypatch):
        """显式传入 bins=64 时也应优先于 num_bins，不被当作未传参数"""
        warning = self._capture_warnings(monkeypatch)
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, bins=64, num_bins=8)
        _forward(model)

        assert len(watcher.pop_pending()["parameters/weight"].values) == 64
        warning.assert_called_once()
        assert "Conflicting" in warning.call_args.args[0]

    def test_num_bins_out_of_range(self):
        with pytest.raises(ValueError):
            TorchWatcher().watch(_model(), num_bins=1000)

    def test_num_bins_wrong_type_is_ignored(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, num_bins="8")
        _forward(model)

        assert len(watcher.pop_pending()["parameters/weight"].values) == 64
        warning.assert_called_once()

    def test_idx_sets_starting_index(self):
        watcher = TorchWatcher()
        watcher.watch(_model(), log="parameters", log_freq=1, idx=3)
        assert watcher._model_counter == 4
        # 后续 watch 继续用 Run 级编号
        assert _collect(watcher, _model()) == {"parameters/model_4/weight", "parameters/model_4/bias"}

    def test_idx_zero_keeps_clean_keys(self):
        assert _collect(TorchWatcher(), _model(), idx=0) == {"parameters/weight", "parameters/bias"}

    def test_idx_sequence_is_ignored(self, monkeypatch):
        """不支持索引列表，提示后使用 Run 自动编号"""
        warning = self._capture_warnings(monkeypatch)
        keys = _collect(TorchWatcher(), _model(), idx=[0, 1])
        assert keys == {"parameters/weight", "parameters/bias"}
        warning.assert_called_once()
        assert "idx" in warning.call_args.args[0]

    def test_negative_idx_is_ignored(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        assert _collect(TorchWatcher(), _model(), idx=-1) == {"parameters/weight", "parameters/bias"}
        warning.assert_called_once()

    def test_idx_ignored_when_prefix_given(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        keys = _collect(TorchWatcher(), _model(), idx=3, prefix="enc")
        assert keys == {"parameters/enc/weight", "parameters/enc/bias"}
        warning.assert_called_once()

    def test_unknown_kwargs_warn_and_ignore(self, monkeypatch):
        """不支持的采集选项（如激活值直方图）提示后忽略"""
        warning = self._capture_warnings(monkeypatch)
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, activations=True)

        assert _hook_count_forward(model) == 1
        _forward(model)
        assert set(watcher.pop_pending()) == {"parameters/weight", "parameters/bias"}
        warning.assert_called_once()
        assert "activations" in warning.call_args.args[0]

    def test_criterion_is_silently_ignored(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        TorchWatcher().watch(_model(), criterion="something")
        warning.assert_not_called()

    def test_null_watcher_resolves_compat_too(self, monkeypatch):
        warning = self._capture_warnings(monkeypatch)
        watcher = NullWatcher()
        model = _model()
        watcher.watch(model, log_graph=True, num_bins=8, activations=True)

        assert model._forward_hooks == {}
        assert watcher.pop_pending() == {}
        # log_graph 与未知参数各提示一次
        assert warning.call_count == 2


class TestEvalSkipGradients:
    """eval() 期间既不采集梯度，也不消耗 log_freq 计数"""

    def test_eval_gradient_not_collected(self):
        watcher = TorchWatcher()
        model = _model()
        model.eval()
        watcher.watch(model, log="gradients", log_freq=1)

        _train_step(model)

        assert watcher.pop_pending() == {}

    def test_eval_does_not_consume_gradient_log_freq(self):
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="gradients", log_freq=2)

        _train_step(model)  # 计数 1
        assert watcher.pop_pending() == {}

        model.eval()
        _train_step(model)  # eval 期间不计数
        _train_step(model)
        assert watcher.pop_pending() == {}

        model.train()
        _train_step(model)  # 计数 2 → 上报
        assert set(watcher.pop_pending()) == {"gradients/weight", "gradients/bias"}

    def test_train_mode_still_collects_after_eval(self):
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="gradients", log_freq=1)

        model.eval()
        _train_step(model)
        assert watcher.pop_pending() == {}

        model.train()
        _train_step(model)
        assert set(watcher.pop_pending()) == {"gradients/weight", "gradients/bias"}


class _LayeredModel(nn.Module):
    """带多层与模拟 MoE 专家结构的测试模型，便于验证 glob 过滤与静态预算"""

    def __init__(self) -> None:
        super().__init__()
        self.layers = nn.ModuleList(
            [
                nn.ModuleDict(
                    {
                        "attention": nn.Linear(2, 2),
                        "mlp": nn.Linear(2, 2),
                    }
                )
                for _ in range(3)
            ]
        )
        self.experts = nn.ModuleList([nn.Linear(2, 2) for _ in range(4)])

    def forward(self, x):
        out = x
        for layer in self.layers:
            out = layer["mlp"](layer["attention"](out))
        for expert in self.experts:
            out = out + expert(x)
        return out


class TestFilteringAndBudget:
    """include / exclude 过滤与 max_params 注册期预算在注册 hook 前生效"""

    def test_include_and_exclude_filter_before_hook_registration(self):
        watcher = TorchWatcher()
        model = _LayeredModel()
        watcher.watch(
            model,
            log="gradients",
            log_freq=1,
            include=["layers.*.attention.*", "experts.0.*"],
            exclude="*.bias",
        )

        # 未命中的参数不得注册任何 backward hook
        for name, param in model.named_parameters():
            expected_hook = (
                1
                if (name.startswith(("layers.", "experts.0.")) and "attention" in name or name == "experts.0.weight")
                and not name.endswith(".bias")
                else 0
            )
            assert _hook_count(param) == expected_hook, f"unexpected hook count for {name}"

        _train_step(model)
        assert set(watcher.pop_pending()) == {
            "gradients/layers.0.attention.weight",
            "gradients/layers.1.attention.weight",
            "gradients/layers.2.attention.weight",
            "gradients/experts.0.weight",
        }

    def test_excluded_colliding_param_does_not_fail_watch(self):
        """被 exclude 排除的参数不会进入 key 清洗查重，不触发重名报错"""
        watcher = TorchWatcher()
        model = nn.Linear(2, 3)
        # 超长前缀下 weight 与 bias 截断会撞名；排除 bias 后应正常注册
        watcher.watch(model, log="parameters", log_freq=1, prefix="a" * 600, exclude="bias")
        _forward(model)
        assert len(watcher.pop_pending()) == 1

    def test_zero_match_emits_warning(self, monkeypatch):
        warning = MagicMock()
        monkeypatch.setattr(watcher_module.console, "warning", warning)
        watcher = TorchWatcher()
        model = _model()

        watcher.watch(model, log="gradients", log_freq=1, include="nonexistent.*")

        assert any("matched 0 parameters" in call.args[0] for call in warning.call_args_list)
        assert all(_hook_count(p) == 0 for p in model.parameters())
        _train_step(model)
        assert watcher.pop_pending() == {}

    def test_max_params_selects_evenly_and_stays_consistent_across_steps(self, monkeypatch):
        """超出 max_params 时按层序均匀抽取固定子集，覆盖首尾且跨 step key 连续"""
        warning = MagicMock()
        monkeypatch.setattr(watcher_module.console, "warning", warning)
        watcher = TorchWatcher()
        model = _LayeredModel()  # 共 20 个参数
        all_names = [name for name, _ in model.named_parameters()]

        watcher.watch(model, log="gradients", log_freq=1, max_params=4)

        hooked = [name for name, p in model.named_parameters() if _hook_count(p) == 1]
        assert len(hooked) == 4
        assert hooked[0] == all_names[0]
        assert hooked[-1] == all_names[-1]
        assert any("truncated to max_params=4" in call.args[0] for call in warning.call_args_list)

        _train_step(model)
        first_keys = set(watcher.pop_pending())
        _train_step(model)
        second_keys = set(watcher.pop_pending())
        assert first_keys == second_keys == {f"gradients/{name}" for name in hooked}

    def test_max_params_counts_parameters_not_double_in_all_mode(self):
        """log='all' 下 max_params 按参数个数计数，保证权重与梯度对应同一批参数"""
        watcher = TorchWatcher()
        model = _LayeredModel()
        watcher.watch(model, log="all", log_freq=1, max_params=3)
        _train_step(model)
        keys = set(watcher.pop_pending())
        grad_names = {k.removeprefix("gradients/") for k in keys if k.startswith("gradients/")}
        param_names = {k.removeprefix("parameters/") for k in keys if k.startswith("parameters/")}
        assert len(grad_names) == 3
        assert grad_names == param_names

    def test_high_param_count_warns_when_max_params_unset(self, monkeypatch):
        warning = MagicMock()
        monkeypatch.setattr(watcher_module.console, "warning", warning)
        monkeypatch.setattr(watcher_module, "HIGH_PARAM_WARNING_THRESHOLD", 4)
        watcher = TorchWatcher()
        model = _LayeredModel()

        watcher.watch(model, log="gradients", log_freq=1)
        assert any("consider passing" in call.args[0] for call in warning.call_args_list)

    def test_dynamic_params_respect_filters_and_budget_and_excluded_stay_skipped(self):
        """watch 后动态新增的参数必须遵守 include/exclude 与剩余 max_params 预算，已被排除的旧参数不会回流"""

        class _DynamicModel(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                self.keep_a = nn.Parameter(torch.randn(4))
                self.skip_b = nn.Parameter(torch.randn(4))

            def forward(self, x):
                return x

        watcher = TorchWatcher()
        model = _DynamicModel()
        # 仅允许 keep_*，预算 2（已用 1，余 1）
        watcher.watch(model, log="parameters", log_freq=1, include="keep_*", max_params=2)

        model.skip_dynamic = nn.Parameter(torch.randn(4))  # 不匹配 include
        model.keep_c = nn.Parameter(torch.randn(4))  # 匹配 include 且消耗最后 1 个预算
        model.keep_d = nn.Parameter(torch.randn(4))  # 匹配 include 但超出预算
        model(torch.randn(1))

        assert set(watcher.pop_pending()) == {"parameters/keep_a", "parameters/keep_c"}

    def test_max_samples_forwarded_to_tensor_to_histogram(self, monkeypatch):
        seen_max_samples = []
        real = watcher_module.tensor_to_histogram

        def spy(tensor, bins, *, max_samples=watcher_module.DEFAULT_MAX_SAMPLES):
            seen_max_samples.append(max_samples)
            return real(tensor, bins, max_samples=max_samples)

        monkeypatch.setattr(watcher_module, "tensor_to_histogram", spy)
        watcher = TorchWatcher()
        model = _model()
        watcher.watch(model, log="parameters", log_freq=1, max_samples=128)
        _forward(model)
        assert seen_max_samples == [128, 128]

    @pytest.mark.parametrize("bad_patterns", [123, "", ["valid", ""], ["valid", 42]])
    def test_invalid_patterns_rejected(self, bad_patterns):
        with pytest.raises((TypeError, ValueError)):
            TorchWatcher().watch(_model(), include=bad_patterns)
        with pytest.raises((TypeError, ValueError)):
            NullWatcher().watch(_model(), exclude=bad_patterns)

    @pytest.mark.parametrize("bad_limit", [0, -1, True, 1.5, "10"])
    def test_invalid_max_params_and_max_samples_rejected(self, bad_limit):
        with pytest.raises((TypeError, ValueError)):
            TorchWatcher().watch(_model(), max_params=bad_limit)
        with pytest.raises((TypeError, ValueError)):
            NullWatcher().watch(_model(), max_params=bad_limit)
        with pytest.raises((TypeError, ValueError)):
            TorchWatcher().watch(_model(), max_samples=bad_limit)
        with pytest.raises((TypeError, ValueError)):
            NullWatcher().watch(_model(), max_samples=bad_limit)


class TestConcurrencyAndSparseGrad:
    """多线程计数安全、并发采集上限与真实稀疏梯度回归测试"""

    def test_gradient_probe_count_is_thread_safe(self):
        emitted = []
        emitted_lock = threading.Lock()
        model = _model()

        def emit(key, grad):
            with emitted_lock:
                emitted.append(key)

        probe = watcher_module.GradientProbe("gradients/w", log_freq=5, emit=emit, model_ref=weakref.ref(model))
        grad = torch.randn(4)
        barrier = threading.Barrier(8)

        def worker():
            barrier.wait()
            for _ in range(50):
                probe(grad)

        threads = [threading.Thread(target=worker) for _ in range(8)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()

        # 8 线程 × 50 次 = 400 次触发，log_freq=5 → 精确发射 80 次，无丢失更新
        assert len(emitted) == 80

    def test_concurrency_semaphore_caps_parallel_binning(self, monkeypatch):
        """多线程并发触发采集时，同时执行 tensor_to_histogram 的线程数不超过 max_concurrency"""
        active = 0
        max_active = 0
        state_lock = threading.Lock()
        real = watcher_module.tensor_to_histogram

        def slow_binning(tensor, bins, *, max_samples=watcher_module.DEFAULT_MAX_SAMPLES):
            nonlocal active, max_active
            with state_lock:
                active += 1
                max_active = max(max_active, active)
            try:
                time.sleep(0.02)
                return real(tensor, bins, max_samples=max_samples)
            finally:
                with state_lock:
                    active -= 1

        monkeypatch.setattr(watcher_module, "tensor_to_histogram", slow_binning)
        watcher = TorchWatcher(max_concurrency=2)
        emit = watcher._emit(bins=8, max_samples=256)
        barrier = threading.Barrier(8)

        def worker(idx: int):
            barrier.wait()
            emit(f"gradients/p_{idx}", torch.randn(64))

        threads = [threading.Thread(target=worker, args=(i,)) for i in range(8)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()

        assert max_active <= 2
        assert len(watcher.pop_pending()) == 8

    def test_concurrent_emit_pop_and_close_does_not_deadlock(self):
        watcher = TorchWatcher(max_concurrency=2)
        model = _model()
        watcher.watch(model, log="all", log_freq=1)
        errors = []

        def trainer():
            try:
                for _ in range(20):
                    _train_step(model)
            except BaseException as exc:
                errors.append(exc)

        def flusher():
            try:
                for _ in range(20):
                    watcher.pop_pending()
                    time.sleep(0.001)
            except BaseException as exc:
                errors.append(exc)

        threads = [threading.Thread(target=trainer), threading.Thread(target=flusher)]
        for t in threads:
            t.start()
        time.sleep(0.01)
        watcher.close()
        for t in threads:
            t.join(timeout=5)
            assert not t.is_alive()

        assert errors == []

    def test_sparse_embedding_gradient_hook(self):
        """nn.Embedding(sparse=True) 反向传播产生的混合稀疏 COO 梯度可正常采集"""
        watcher = TorchWatcher()
        emb = nn.Embedding(num_embeddings=64, embedding_dim=8, sparse=True)
        watcher.watch(emb, log="gradients", log_freq=1)

        out = emb(torch.tensor([1, 3, 1, 7]))
        out.sum().backward()

        pending = watcher.pop_pending()
        assert set(pending) == {"gradients/weight"}
        hist = pending["gradients/weight"]
        assert hist.is_valid
        assert sum(hist.values) == 64 * 8

    def test_real_dtensor_parameter_and_gradient_hooks_issue_no_collectives(self):
        """真实 2-rank DeviceMesh + DTensor 参数在 forward/backward hook 中零通信采集本地分片"""
        dist = pytest.importorskip("torch.distributed")
        dtensor_mod = pytest.importorskip("torch.distributed.tensor")
        fake_pg = pytest.importorskip("torch.testing._internal.distributed.fake_pg")
        dispatch_mod = pytest.importorskip("torch.utils._python_dispatch")

        class _ShardedModule(nn.Module):
            def __init__(self, mesh) -> None:
                super().__init__()
                # 全局形状 (4, 3) = 12 元素；当前 rank 0 分片形状 (2, 3) = 6 元素
                self.weight = nn.Parameter(
                    dtensor_mod.DTensor.from_local(torch.randn(2, 3), mesh, [dtensor_mod.Shard(0)])
                )

            def forward(self, x):
                return x @ self.weight.to_local().T

        dist.init_process_group("fake", store=fake_pg.FakeStore(), rank=0, world_size=2)
        try:
            mesh = dtensor_mod.init_device_mesh("cpu", (2,))
            model = _ShardedModule(mesh)
            watcher = TorchWatcher()
            watcher.watch(model, log="all", log_freq=1)

            collectives = []

            class CatchCollective(dispatch_mod.TorchDispatchMode):
                def __torch_dispatch__(self, func, types, args=(), kwargs=None):
                    if "c10d" in str(func):
                        collectives.append(str(func))
                    return func(*args, **(kwargs or {}))

            with CatchCollective():
                model(torch.randn(4, 3)).sum().backward()

            pending = watcher.pop_pending()
            assert collectives == []
            assert set(pending) == {"parameters/weight", "gradients/weight"}
            assert sum(pending["parameters/weight"].values) == 6
            assert sum(pending["gradients/weight"].values) == 6
            watcher.close()
        finally:
            dist.destroy_process_group()
