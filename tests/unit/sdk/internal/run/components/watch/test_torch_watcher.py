"""
@author: Nexisato
@file: test_watcher.py
@time: 2026/12/9
@description: TorchWatcher 和 NullWatcher 测试
"""

import gc
import weakref
from types import SimpleNamespace
from typing import Any, cast
from unittest.mock import MagicMock

import pytest

from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.run.components import _factory_watcher
from swanlab.sdk.internal.run.components.watch import NullWatcher, TorchWatcher, WatcherProtocol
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

        def close_mid_binning(tensor, bins):
            hist = real_to_histogram(tensor, bins)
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
        monkeypatch.setattr(watcher_module, "_WARNED_COMPAT", set())

    @staticmethod
    def _capture_warnings(monkeypatch):
        warning = MagicMock()
        monkeypatch.setattr(watcher_module.console, "warning", warning)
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
