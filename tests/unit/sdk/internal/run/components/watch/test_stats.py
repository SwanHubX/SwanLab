"""
@author: Nexisato
@file: test_stats.py
@time: 2026/12/9
@description: tensor_to_histogram 测试
"""

import math
import sys
import warnings
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

from swanlab.sdk.internal.run.components.watch import stats
from swanlab.sdk.internal.run.components.watch.stats import tensor_to_histogram
from swanlab.sdk.internal.run.transforms.histogram import Histogram

torch = pytest.importorskip("torch")

# Histogram 会对零宽桶发出 warning
_WARN_PATH = "swanlab.sdk.internal.run.transforms.histogram.console.warning"


def _assert_valid_histogram(h: Histogram, total: int) -> None:
    """直方图必须有效：边界严格递增、有限，且各桶计数之和等于期望总数"""
    assert isinstance(h, Histogram)
    assert h.is_valid
    assert len(h.bins) == len(h.values) + 1
    assert sum(h.values) == total
    assert all(math.isfinite(edge) for edge in h.bins)
    assert all(high > low for low, high in zip(h.bins, h.bins[1:]))


def _histogram(tensor, bins: int = 8) -> Histogram:
    h = tensor_to_histogram(tensor, bins)
    assert h is not None
    return h


class TestShape:
    @pytest.mark.parametrize("shape", [(32,), (4, 8), (2, 3, 5), (2, 2, 2, 3)], ids=["1d", "2d", "3d", "4d"])
    def test_flatten_to_equal_width_bins(self, shape):
        """任意维度都会被展平分桶，总计数等于元素个数"""
        h = _histogram(torch.randn(*shape), bins=8)
        _assert_valid_histogram(h, total=math.prod(shape))
        assert len(h.values) == 8

    def test_edges_anchor_to_extremes(self):
        """首尾边界等于张量的最小值和最大值"""
        t = torch.randn(64)
        h = _histogram(t, bins=16)
        assert h.bins[0] == float(t.min())
        assert h.bins[-1] == float(t.max())

    def test_requires_grad_tensor(self):
        """requires_grad 张量先 detach，不会把计算图带进分桶"""
        t = torch.randn(16, requires_grad=True)
        _assert_valid_histogram(_histogram(t), total=16)

    def test_parameter(self):
        """nn.Parameter 与普通张量行为一致"""
        _assert_valid_histogram(_histogram(torch.nn.Parameter(torch.randn(16))), total=16)


class TestConstantTensor:
    @pytest.mark.parametrize(
        "tensor, expected_bins",
        [
            (torch.zeros(10), [-0.5, 0.5]),
            (torch.full((5,), -3.0), [-3.5, -2.5]),
            (torch.full((3,), 7.25), [6.75, 7.75]),
        ],
        ids=["zeros", "negative", "positive"],
    )
    def test_constant_gets_symmetric_pad(self, tensor, expected_bins):
        """常量张量使用单桶对称区间，避免零宽桶"""
        with patch(_WARN_PATH) as warning:
            h = _histogram(tensor)
        warning.assert_not_called()
        assert h.values == [tensor.numel()]
        assert h.bins == expected_bins

    @pytest.mark.parametrize("value", [1e308, -1e308, sys.float_info.max, -sys.float_info.max])
    def test_huge_constant_keeps_finite_edges(self, value):
        """极大浮点数常量使用 nextafter 避免边界溢出"""
        t = torch.full((5,), value, dtype=torch.float64)
        with patch(_WARN_PATH) as warning:
            h = _histogram(t)
        warning.assert_not_called()
        _assert_valid_histogram(h, total=5)
        assert len(h.values) == 1

    def test_scalar_tensor(self):
        """0 维张量视作单元素张量"""
        h = _histogram(torch.tensor(3.0))
        _assert_valid_histogram(h, total=1)
        assert h.bins == [2.5, 3.5]


class TestNonFinite:
    @pytest.mark.parametrize(
        "tensor",
        [
            torch.full((4,), float("nan")),
            torch.full((4,), float("inf")),
            torch.full((4,), float("-inf")),
        ],
        ids=["nan", "inf", "-inf"],
    )
    def test_no_finite_values_returns_none(self, tensor):
        """全非有限值没有可统计的数值，返回 None 而不是抛错"""
        assert tensor_to_histogram(tensor) is None

    def test_mixed_values_only_count_finite(self):
        """NaN / ±Inf 被剔除，其余值正常分桶"""
        t = torch.tensor([float("nan"), 1.0, 2.0, float("inf")])
        _assert_valid_histogram(_histogram(t, bins=2), total=2)

    @pytest.mark.parametrize("shape", [(0,), (0, 3), (2, 0)], ids=["1d", "2d", "middle"])
    def test_empty_tensor_returns_none(self, shape):
        """空张量没有可统计的数值"""
        assert tensor_to_histogram(torch.empty(*shape)) is None


class TestDtype:
    @pytest.mark.parametrize(
        "dtype",
        [torch.float16, torch.bfloat16, torch.int64, torch.int32, torch.bool],
        ids=["fp16", "bf16", "int64", "int32", "bool"],
    )
    def test_cast_to_float32(self, dtype):
        """半精度与整型无法直接 histc / isfinite，统一转 float32 后分桶"""
        t = torch.randint(0, 5, (16,)).to(dtype)
        _assert_valid_histogram(_histogram(t, bins=4), total=16)

    @pytest.mark.skipif(not hasattr(torch, "float8_e4m3fn"), reason="torch 不支持 float8")
    def test_float8(self):
        """float8 同样转 float32 后分桶"""
        t = torch.randn(16).to(torch.float8_e4m3fn)
        _assert_valid_histogram(_histogram(t, bins=4), total=16)

    @pytest.mark.parametrize("dtype", [torch.complex64, torch.complex128], ids=["complex64", "complex128"])
    def test_complex_returns_none_and_logs_once(self, dtype, monkeypatch):
        """复数没有全序关系，返回 None；同一原因只 debug 一次"""
        monkeypatch.setattr(stats, "_LOGGED_REASONS", set())
        t = torch.tensor([1 + 2j, 3 + 4j], dtype=dtype)
        with patch("swanlab.sdk.internal.run.components.watch.stats.console.debug") as debug:
            assert tensor_to_histogram(t) is None
            assert tensor_to_histogram(t) is None
        debug.assert_called_once()


class TestSparse:
    def test_implicit_zeros_backfilled(self):
        """隐式零回填到包含 0.0 的桶，计数包含被省略的元素"""
        sparse = torch.sparse_coo_tensor(
            torch.tensor([[0, 1], [0, 1]]),
            torch.tensor([2.0, -1.0]),
            (2, 2),
        )
        h = _histogram(sparse, bins=3)
        # -1.0 在第一个桶，2.0 在最后一个桶，两个隐式零在中间桶
        assert h.values == [1, 2, 1]
        assert h.bins == [-1.0, 0.0, 1.0, 2.0]

    def test_all_implicit_zeros(self):
        """稀疏张量没有任何存储值且 numel > 0，等价于全 0 张量"""
        sparse = torch.sparse_coo_tensor(torch.empty((2, 0), dtype=torch.long), torch.empty(0), (2, 3))
        h = _histogram(sparse)
        assert h.values == [6]
        _assert_valid_histogram(h, total=6)

    def test_empty_sparse_returns_none(self):
        """零元素稀疏张量没有可统计的数值"""
        sparse = torch.sparse_coo_tensor(torch.empty((2, 0), dtype=torch.long), torch.empty(0), (0, 0))
        assert tensor_to_histogram(sparse) is None

    def test_zero_outside_stored_range(self):
        """隐式零把区间扩展到 0.0，避免零被错误计入边缘桶"""
        sparse = torch.sparse_coo_tensor(torch.tensor([[0, 0], [0, 1]]), torch.tensor([-5.0, -3.0]), (1, 4))
        h = _histogram(sparse, bins=5)
        _assert_valid_histogram(h, total=4)
        assert h.bins[0] == -5.0 and h.bins[-1] == 0.0

    @pytest.mark.parametrize(
        ("values", "dtype"),
        [
            ([-1.0, 3.0], torch.float32),
            ([-torch.finfo(torch.float32).max, torch.finfo(torch.float32).max], torch.float32),
            ([-torch.finfo(torch.float64).max, torch.finfo(torch.float64).max], torch.float64),
        ],
        ids=["normal", "float32-max", "float64-max"],
    )
    def test_sparse_matches_dense(self, values, dtype):
        """同一张量的稀疏与稠密表示必须得到同一个直方图（含隐式零的桶位）"""
        indices = torch.tensor([[0] * len(values), list(range(len(values)))])
        sparse = torch.sparse_coo_tensor(indices, torch.tensor(values, dtype=dtype), (1, len(values) + 1))

        assert _histogram(sparse, bins=4).values == _histogram(sparse.to_dense(), bins=4).values

    def test_csr_falls_back_to_dense(self):
        """CSR 等非 COO 布局无法 reshape，转稠密后分桶"""
        with warnings.catch_warnings():
            # CSR 目前仍是 beta API，创建时会打一条 PyTorch 自己的 UserWarning
            warnings.simplefilter("ignore", UserWarning)
            csr = torch.sparse_csr_tensor(
                torch.tensor([0, 2, 3]),
                torch.tensor([0, 2, 1]),
                torch.tensor([1.0, 2.0, 3.0]),
                (2, 3),
            )
        _assert_valid_histogram(_histogram(csr, bins=4), total=6)


class TestBins:
    @pytest.mark.parametrize("bins", [1, 64, 512])
    def test_boundary_bins(self, bins):
        """桶数边界值可用，且产出对应数量的桶"""
        h = _histogram(torch.randn(128), bins=bins)
        assert len(h.values) == bins
        _assert_valid_histogram(h, total=128)

    @pytest.mark.parametrize("bins", [np.int64(8), np.uint64(8)])
    def test_numpy_integer_bins(self, bins):
        """numpy 整数视作合法桶数"""
        assert len(_histogram(torch.randn(16), bins=bins).values) == 8

    @pytest.mark.parametrize("bins", [0, -1, 513])
    def test_out_of_range_bins(self, bins):
        with pytest.raises(ValueError):
            tensor_to_histogram(torch.randn(8), bins=bins)

    @pytest.mark.parametrize("bins", [True, False, 1.5, "8", None])
    def test_invalid_bins_type(self, bins):
        with pytest.raises(TypeError):
            tensor_to_histogram(torch.randn(8), bins=bins)


class TestInputValidation:
    @pytest.mark.parametrize(
        "data", [[1.0, 2.0], np.array([1.0, 2.0]), None, "tensor"], ids=["list", "numpy", "none", "str"]
    )
    def test_non_tensor_rejected(self, data):
        """非张量输入直接抛出 TypeError"""
        with pytest.raises(TypeError):
            tensor_to_histogram(data)


class TestDeviceFallback:
    """设备不支持 histc 时改用 CPU，并记录设备类型"""

    def test_default_device_does_not_affect_edges(self):
        tensor = torch.tensor([0.0, 1.0, 2.0, 3.0], device="cpu")
        with torch.device("meta"):
            h = _histogram(tensor, bins=2)

        assert h.values == [2, 2]
        assert h.bins == [0.0, 1.5, 3.0]

    @staticmethod
    def _stub_torch(real_histc, error):
        calls = []
        failed = []

        def histc(input_tensor, bins, tmin, tmax):
            calls.append(input_tensor.device.type)
            # 第一次调用模拟不支持 histc，第二次调用必须成功
            if not failed:
                failed.append(True)
                raise error
            return real_histc(input_tensor, bins, tmin, tmax)

        return SimpleNamespace(histc=histc), calls

    @pytest.mark.parametrize(
        "error",
        [RuntimeError("histc not implemented for MPS"), NotImplementedError("histc not implemented")],
        ids=["runtime-error", "not-implemented"],
    )
    def test_fallback_then_cache(self, error, monkeypatch):
        monkeypatch.setattr(stats, "_NO_HISTC_DEVICES", set())
        stub, calls = self._stub_torch(torch.histc, error)

        counts = stats._bincount(stub, torch.rand(16), 4, -1.0, 1.0, 16)
        assert sum(counts) == 16
        assert stats._NO_HISTC_DEVICES == {"cpu"}

        # 使用缓存后不再尝试原设备，只调用一次 histc
        calls.clear()
        stats._bincount(stub, torch.rand(8), 4, -1.0, 1.0, 8)
        assert calls == ["cpu"]

    def test_supported_device_called_once(self, monkeypatch):
        """设备正常时不走回退，也不污染缓存"""
        monkeypatch.setattr(stats, "_NO_HISTC_DEVICES", set())
        calls = []

        def histc(input_tensor, bins, tmin, tmax):
            calls.append(input_tensor.device.type)
            return torch.histc(input_tensor, bins, tmin, tmax)

        counts = stats._bincount(SimpleNamespace(histc=histc), torch.rand(8), 4, -1.0, 1.0, 8)
        assert sum(counts) == 8
        assert calls == ["cpu"]
        assert stats._NO_HISTC_DEVICES == set()

    @pytest.mark.parametrize(
        "error",
        [RuntimeError("CUDA out of memory."), RuntimeError("transient device error")],
        ids=["oom", "transient-runtime-error"],
    )
    def test_transient_runtime_error_is_not_cached(self, error, monkeypatch):
        """显存不足等瞬时 RuntimeError 不应写入不支持缓存，直接向上抛出"""
        monkeypatch.setattr(stats, "_NO_HISTC_DEVICES", set())
        stub, _ = self._stub_torch(torch.histc, error)

        with pytest.raises(RuntimeError):
            stats._bincount(stub, torch.rand(8), 4, -1.0, 1.0, 8)

        assert stats._NO_HISTC_DEVICES == set()


class TestExtremeRange:
    """极值区间必须保留所有样本"""

    @pytest.mark.parametrize(
        ("values", "bins"),
        [
            ([0.0, torch.finfo(torch.float32).max], 4),
            ([-torch.finfo(torch.float32).max, torch.finfo(torch.float32).max], 4),
            ([0.0, 1.0, torch.finfo(torch.float32).max], 4),
            ([1e-38, torch.finfo(torch.float32).max], 8),
        ],
        ids=["zero-to-max", "symmetric-max", "mixed-magnitude", "tiny-and-max"],
    )
    def test_total_count_preserved(self, values, bins):
        tensor = torch.tensor(values)
        _assert_valid_histogram(_histogram(tensor, bins=bins), total=tensor.numel())

    def test_upper_end_is_not_lost(self):
        """最大有限值必须计入最后一个桶"""
        t = torch.tensor([0.0, torch.finfo(torch.float32).max])
        h = _histogram(t, bins=4)
        assert h.values == [1, 0, 0, 1]

    @pytest.mark.parametrize("dtype", [torch.float32, torch.float64], ids=["float32", "float64"])
    def test_symmetric_extremes_keep_all_buckets(self, dtype):
        """linspace 溢出时仍保留全部桶，避免丢失分布信息"""
        limit = float(torch.finfo(dtype).max)
        t = torch.tensor([-limit, 0.0, limit], dtype=dtype)
        h = _histogram(t, bins=4)

        assert len(h.values) == 4
        # 三个样本分别在第一个桶、中间桶和最后一个桶
        assert h.values == [1, 0, 1, 1]
        assert h.bins[0] == -limit
        assert h.bins[-1] == limit
        _assert_valid_histogram(h, total=3)

    def test_adjacent_float64_values_still_collapse(self):
        """真正无法再细分的窄区间仍然退化为单桶"""
        base = 1.0
        t = torch.tensor([base, math.nextafter(base, 2.0)], dtype=torch.float64)
        h = _histogram(t, bins=4)
        assert len(h.values) == 1
        _assert_valid_histogram(h, total=2)

    def test_float64_symmetric_max_keeps_total(self):
        limit = torch.finfo(torch.float64).max
        t = torch.tensor([-limit, limit], dtype=torch.float64)
        _assert_valid_histogram(_histogram(t, bins=4), total=2)

    def test_wide_range_still_bins_normally(self):
        """普通区间仍使用 histc 分桶，不调用缩放算法"""
        t = torch.tensor([0.0, 1.0, 2.0, 3.0])
        h = _histogram(t, bins=4)
        assert h.values == [1, 1, 1, 1]

    @pytest.mark.parametrize(
        "tensor",
        [
            torch.tensor([0.0, torch.finfo(torch.float32).max]),
            torch.tensor([-torch.finfo(torch.float32).max, torch.finfo(torch.float32).max]),
            torch.tensor([-torch.finfo(torch.float64).max, torch.finfo(torch.float64).max], dtype=torch.float64),
        ],
        ids=["zero-to-max", "symmetric-float32", "symmetric-float64"],
    )
    def test_histc_not_called_for_wide_ranges(self, monkeypatch, tensor):
        """区间有溢出风险时不调用 histc，避免错桶或进程中止"""
        calls = []
        real = stats._histc

        def spy(*args, **kwargs):
            calls.append(args)
            return real(*args, **kwargs)

        monkeypatch.setattr(stats, "_histc", spy)
        _histogram(tensor, bins=4)
        assert calls == []

    def test_histc_still_used_for_normal_range(self, monkeypatch):
        """普通区间仍在原设备分桶"""
        calls = []
        real = stats._histc

        def spy(*args, **kwargs):
            calls.append(args)
            return real(*args, **kwargs)

        monkeypatch.setattr(stats, "_histc", spy)
        _histogram(torch.randn(64), bins=8)
        assert len(calls) == 1

    @pytest.mark.parametrize(
        ("dtype", "tmin", "tmax", "bins", "expected"),
        [
            (torch.float32, -1.0, 1.0, 64, False),
            (torch.float32, 0.0, float(torch.finfo(torch.float32).max), 4, True),
            (torch.float32, 0.0, float(torch.finfo(torch.float32).max), 1, False),
            (torch.float64, -float(torch.finfo(torch.float64).max), float(torch.finfo(torch.float64).max), 4, True),
        ],
        ids=["normal", "float32-overflow", "float32-one-bucket", "float64-overflow"],
    )
    def test_overflow_detection(self, dtype, tmin, tmax, bins, expected):
        assert stats._histc_overflows(dtype, tmin, tmax, bins) is expected

    @pytest.mark.parametrize("dtype", [torch.float32, torch.float64], ids=["float32", "float64"])
    def test_dtype_max_matches_torch(self, dtype):
        """常量表必须与 torch 的 dtype 上界一致，防止两处定义漂移"""
        assert stats._DTYPE_MAX[str(dtype)] == float(torch.finfo(dtype).max)


class TestBucketLookup:
    """隐式零的桶位按实际边界二分定位，与等宽公式无关"""

    @pytest.mark.parametrize(
        ("value", "expected"),
        [(-1.0, 0), (0.0, 1), (0.5, 1), (2.0, 2), (-5.0, 0), (9.0, 2)],
        ids=["min", "inner-edge", "inside", "max", "below", "above"],
    )
    def test_bucket_of(self, value, expected):
        assert stats._bucket_of([-1.0, 0.0, 1.0, 2.0], value) == expected

    def test_single_bucket(self):
        assert stats._bucket_of([0.0, 1.0], 0.5) == 0
