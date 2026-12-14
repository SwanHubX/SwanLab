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

from swanlab.sdk.internal.run.components.watch import stats, utils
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
        monkeypatch.setattr(utils, "ONCE_LOGGED_REASONS", set())
        t = torch.tensor([1 + 2j, 3 + 4j], dtype=dtype)
        with patch("swanlab.sdk.internal.run.components.watch.utils.console.debug") as debug:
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

    def test_csr_reads_values_without_densifying(self, monkeypatch):
        """CSR / CSC 直接读取存储值并回填隐式零，不调用 to_dense()"""
        with warnings.catch_warnings():
            # CSR 目前仍是 beta API，创建时会打一条 PyTorch 自己的 UserWarning
            warnings.simplefilter("ignore", UserWarning)
            csr = torch.sparse_csr_tensor(
                torch.tensor([0, 2, 3]),
                torch.tensor([0, 2, 1]),
                torch.tensor([1.0, 2.0, 3.0]),
                (2, 3),
            )
            dense_ref = _histogram(csr.to_dense(), bins=4)
            monkeypatch.setattr(
                torch.Tensor,
                "to_dense",
                lambda self, *args, **kwargs: (_ for _ in ()).throw(AssertionError("to_dense should not be called")),
            )
            h = _histogram(csr, bins=4)
        _assert_valid_histogram(h, total=6)
        assert h.values == dense_ref.values
        assert h.bins == dense_ref.bins

    def test_hybrid_and_uncoalesced_sparse_coo(self):
        """支持含重复索引与混合稠密维（如 Embedding 稀疏梯度）的 COO 张量"""
        # 含重复索引 [0] -> coalesce 后合并为 1 行非零、2 行隐式零
        indices = torch.tensor([[0, 0]])
        values = torch.tensor([[1.0, 2.0], [3.0, -1.0]])
        sparse = torch.sparse_coo_tensor(indices, values, (3, 2))
        h = _histogram(sparse, bins=4)
        dense_h = _histogram(sparse.to_dense(), bins=4)
        _assert_valid_histogram(h, total=6)
        assert h.values == dense_h.values

    def test_unsupported_sparse_layout_is_skipped_without_densifying(self, monkeypatch):
        """不支持免稠密化读取的稀疏布局（如 BSR）应跳过，绝不调用 to_dense()"""
        monkeypatch.setattr(utils, "ONCE_LOGGED_REASONS", set())
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            bsr = torch.sparse_bsr_tensor(
                torch.tensor([0, 1]),
                torch.tensor([0]),
                torch.tensor([[[1.0, 2.0], [3.0, 4.0]]]),
                (2, 2),
            )
        monkeypatch.setattr(
            torch.Tensor,
            "to_dense",
            lambda self, *args, **kwargs: (_ for _ in ()).throw(AssertionError("to_dense should not be called")),
        )
        assert tensor_to_histogram(bsr, bins=4) is None

    def test_sparse_coo_subsampling_scales_implicit_zeros(self):
        """稀疏 COO 非零元素超过 max_samples 时，隐式零按相同采样率缩放以保持零/非零比例"""
        # 200 个非零值 + 200 个隐式零，各占 50%（整数期望，精确落到 50）
        indices = torch.tensor([[0] * 200, list(range(200))])
        values = torch.full((200,), 5.0)
        sparse = torch.sparse_coo_tensor(indices, values, (1, 400))

        h = tensor_to_histogram(sparse, bins=2, max_samples=50)
        assert h is not None
        assert h.values == [50, 50]
        _assert_valid_histogram(h, total=100)

    def test_sparse_coo_rare_implicit_zero_not_inflated(self):
        """100 万存储值 + 1 个隐式零在 max_samples=1000 下期望 0.001，不应被强制放大为 1"""
        # 1) 直接验证无偏随机舍入：期望 0.001 跑 2000 次，均值应远小于 1（绝不是每次都返回 1）
        rare_draws = [utils.scale_implicit_zeros(torch, 1, 1_000, 1_000_000) for _ in range(2_000)]
        assert sum(rare_draws) < 20
        assert rare_draws.count(0) > 1_980

        # 2) 验证分数期望 0.5 无偏：均值接近 0.5
        half_draws = [utils.scale_implicit_zeros(torch, 5, 10, 100) for _ in range(400)]
        assert 0.35 <= sum(half_draws) / len(half_draws) <= 0.65

        # 3) 端到端 COO 张量：100 万个 5.0 + 1 个隐式零，采样 1000 点；绝大多数情况下隐式零缩为 0，
        #    不会把零强制塞进直方图或把区间下界拉到 0.0
        indices = torch.tensor([[0] * 1_000_000, list(range(1_000_000))])
        values = torch.full((1_000_000,), 5.0)
        sparse = torch.sparse_coo_tensor(indices, values, (1, 1_000_001))
        zero_bucket_hits = 0
        for _ in range(20):
            h = tensor_to_histogram(sparse, bins=2, max_samples=1_000)
            assert h is not None
            if sum(h.values) > 1_000:
                zero_bucket_hits += 1
            else:
                assert h.values == [1_000]
                assert h.bins == [4.5, 5.5]
        assert zero_bucket_hits <= 2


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
        monkeypatch.setattr(stats, "NO_HISTC_DEVICES", set())
        stub, calls = self._stub_torch(torch.histc, error)

        counts = stats.bincount(stub, torch.rand(16), 4, -1.0, 1.0, 16)
        assert sum(counts) == 16
        assert stats.NO_HISTC_DEVICES == {"cpu"}

        # 使用缓存后不再尝试原设备，只调用一次 histc
        calls.clear()
        stats.bincount(stub, torch.rand(8), 4, -1.0, 1.0, 8)
        assert calls == ["cpu"]

    def test_supported_device_called_once(self, monkeypatch):
        """设备正常时不走回退，也不污染缓存"""
        monkeypatch.setattr(stats, "NO_HISTC_DEVICES", set())
        calls = []

        def histc(input_tensor, bins, tmin, tmax):
            calls.append(input_tensor.device.type)
            return torch.histc(input_tensor, bins, tmin, tmax)

        counts = stats.bincount(SimpleNamespace(histc=histc), torch.rand(8), 4, -1.0, 1.0, 8)
        assert sum(counts) == 8
        assert calls == ["cpu"]
        assert stats.NO_HISTC_DEVICES == set()

    @pytest.mark.parametrize(
        "error",
        [RuntimeError("CUDA out of memory."), RuntimeError("transient device error")],
        ids=["oom", "transient-runtime-error"],
    )
    def test_transient_runtime_error_is_not_cached(self, error, monkeypatch):
        """显存不足等瞬时 RuntimeError 不应写入不支持缓存，直接向上抛出"""
        monkeypatch.setattr(stats, "NO_HISTC_DEVICES", set())
        stub, _ = self._stub_torch(torch.histc, error)

        with pytest.raises(RuntimeError):
            stats.bincount(stub, torch.rand(8), 4, -1.0, 1.0, 8)

        assert stats.NO_HISTC_DEVICES == set()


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
        real = stats.histc

        def spy(*args, **kwargs):
            calls.append(args)
            return real(*args, **kwargs)

        monkeypatch.setattr(stats, "histc", spy)
        _histogram(tensor, bins=4)
        assert calls == []

    def test_histc_still_used_for_normal_range(self, monkeypatch):
        """普通区间仍在原设备分桶"""
        calls = []
        real = stats.histc

        def spy(*args, **kwargs):
            calls.append(args)
            return real(*args, **kwargs)

        monkeypatch.setattr(stats, "histc", spy)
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
        assert stats.histc_overflows(dtype, tmin, tmax, bins) is expected

    @pytest.mark.parametrize("dtype", [torch.float32, torch.float64], ids=["float32", "float64"])
    def test_dtype_max_matches_torch(self, dtype):
        """常量表必须与 torch 的 dtype 上界一致，防止两处定义漂移"""
        assert stats.DTYPE_MAX[str(dtype)] == float(torch.finfo(dtype).max)


class TestBucketLookup:
    """隐式零的桶位按实际边界二分定位，与等宽公式无关"""

    @pytest.mark.parametrize(
        ("value", "expected"),
        [(-1.0, 0), (0.0, 1), (0.5, 1), (2.0, 2), (-5.0, 0), (9.0, 2)],
        ids=["min", "inner-edge", "inside", "max", "below", "above"],
    )
    def test_bucket_of(self, value, expected):
        assert utils.bucket_of([-1.0, 0.0, 1.0, 2.0], value) == expected

    def test_single_bucket(self):
        assert utils.bucket_of([0.0, 1.0], 0.5) == 0


class TestSubsampling:
    """超大张量在原布局、原 dtype 下无全量拷贝随机采样，不污染全局 RNG"""

    def test_contiguous_tensor_respects_max_samples(self, monkeypatch):
        seen_numels = []
        real_histc = stats.histc

        def spy_histc(torch_mod, values, bins, tmin, tmax):
            seen_numels.append(int(values.numel()))
            return real_histc(torch_mod, values, bins, tmin, tmax)

        monkeypatch.setattr(stats, "histc", spy_histc)
        t = torch.randn(5_000)
        h = tensor_to_histogram(t, bins=16, max_samples=512)
        assert h is not None
        _assert_valid_histogram(h, total=512)
        assert seen_numels == [512]

    def test_non_contiguous_sampling_does_not_copy_full_tensor(self, monkeypatch):
        """非连续多维张量直接按多维坐标采样，绝不触发全量 reshape / contiguous"""
        base = torch.arange(20_000, dtype=torch.bfloat16).view(200, 100)
        non_contig = base.T  # (100, 200), non-contiguous
        assert not non_contig.is_contiguous()

        monkeypatch.setattr(
            torch.Tensor,
            "reshape",
            lambda self, *args, **kwargs: (_ for _ in ()).throw(AssertionError("reshape must not be called")),
        )
        monkeypatch.setattr(
            torch.Tensor,
            "contiguous",
            lambda self, *args, **kwargs: (_ for _ in ()).throw(AssertionError("contiguous must not be called")),
        )

        h = tensor_to_histogram(non_contig, bins=8, max_samples=256)
        assert h is not None
        _assert_valid_histogram(h, total=256)

    def test_expanded_huge_view_samples_without_materializing(self):
        """零步长 expand 出的万亿级逻辑视图可直接采样，不会 OOM"""
        tiny = torch.tensor([-2.0, -1.0, 0.0, 1.0, 2.0], dtype=torch.bfloat16)
        huge_view = tiny.expand(100_000, 100_000, 5)  # 5e10 逻辑元素
        h = tensor_to_histogram(huge_view, bins=5, max_samples=1_024)
        assert h is not None
        _assert_valid_histogram(h, total=1_024)

    def test_sampling_does_not_mutate_global_rng(self):
        """采样必须使用私有 Generator，不能推进 PyTorch 全局默认 RNG 状态"""
        torch.manual_seed(12345)
        before = torch.random.get_rng_state().clone()
        t = torch.randn(4_000)
        state_after_init = torch.random.get_rng_state().clone()

        h = tensor_to_histogram(t, bins=16, max_samples=256)
        assert h is not None
        state_after_hist = torch.random.get_rng_state()
        assert torch.equal(state_after_init, state_after_hist)
        assert not torch.equal(before, state_after_init)

    @staticmethod
    def _hist_cdf_at(hist: Histogram, points: list) -> list:
        """在给定参考点上按桶内均匀插值计算直方图的经验 CDF。"""
        total = float(sum(hist.values))
        cum = [0.0]
        running = 0.0
        for count in hist.values:
            running += count
            cum.append(running / total)
        return np.asarray(np.interp(points, hist.bins, cum)).tolist()

    def test_sampling_distribution_accuracy_normal_sparse_heavy_tail_and_nan(self):
        """覆盖正态（CDF 最大偏差）、稀疏、重尾形状、极端单点权衡与含 NaN/Inf 五类场景"""
        gen = torch.Generator().manual_seed(2026)

        # 1. 正态分布：在固定参考网格上比较全量与采样的经验 CDF 最大偏差（KS 距离）
        normal = torch.randn(200_000, generator=gen)
        exact = tensor_to_histogram(normal, bins=32, max_samples=None)
        sampled = tensor_to_histogram(normal, bins=32, max_samples=20_000)
        assert exact is not None and sampled is not None
        ref_grid = np.linspace(-4.0, 4.0, 65).tolist()
        exact_cdf = self._hist_cdf_at(exact, ref_grid)
        sampled_cdf = self._hist_cdf_at(sampled, ref_grid)
        max_cdf_diff = max(abs(a - b) for a, b in zip(exact_cdf, sampled_cdf))
        assert max_cdf_diff < 0.03

        # 2. 90% 为 0 的稀疏状分布：零附近桶占比应接近 0.9
        mostly_zero = torch.zeros(100_000)
        mostly_zero[:10_000] = torch.linspace(1.0, 2.0, 10_000)
        h_sparse = tensor_to_histogram(mostly_zero, bins=10, max_samples=10_000)
        assert h_sparse is not None
        assert 0.85 <= h_sparse.values[0] / sum(h_sparse.values) <= 0.95

        # 3. 重尾分布（99% 标准正态 + 1% 位于 +50 的离群值）：验证主体占比、尾部占比与上界形态
        heavy = torch.randn(100_000, generator=gen)
        heavy[:1_000] = 50.0
        h_heavy = tensor_to_histogram(heavy, bins=20, max_samples=10_000)
        assert h_heavy is not None
        _assert_valid_histogram(h_heavy, total=10_000)
        assert h_heavy.bins[-1] == 50.0
        tail_ratio = h_heavy.values[-1] / 10_000
        bulk_ratio = sum(h_heavy.values[:4]) / 10_000
        assert 0.004 <= tail_ratio <= 0.02
        assert 0.97 <= bulk_ratio <= 0.999

        # 4. 极端单点离群值（10 万分之 1 的单点尖峰）：采样预期大概率漏掉，exact 模式确定捕获
        single_spike = torch.randn(100_000, generator=gen)
        single_spike[0] = 1e6
        h_exact_spike = tensor_to_histogram(single_spike, bins=16, max_samples=None)
        assert h_exact_spike is not None
        assert h_exact_spike.bins[-1] == pytest.approx(1e6)
        misses = 0
        for _ in range(20):
            h_sub = tensor_to_histogram(single_spike, bins=16, max_samples=1_000)
            assert h_sub is not None
            if h_sub.bins[-1] < 1e5:
                misses += 1
        assert misses >= 15

        # 5. 含 NaN / ±Inf：剔除非有限值后只统计有效样本
        dirty = torch.randn(10_000, generator=gen)
        dirty[:1_000] = float("nan")
        dirty[1_000:1_500] = float("inf")
        dirty[1_500:2_000] = float("-inf")
        h_dirty = tensor_to_histogram(dirty, bins=8, max_samples=2_000)
        assert h_dirty is not None
        assert 0 < sum(h_dirty.values) <= 2_000
        _assert_valid_histogram(h_dirty, total=sum(h_dirty.values))

    def test_max_samples_none_disables_sampling(self):
        t = torch.randn(2_000)
        h = tensor_to_histogram(t, bins=8, max_samples=None)
        assert h is not None
        _assert_valid_histogram(h, total=2_000)

    @pytest.mark.parametrize("bad", [0, -1, -100])
    def test_invalid_max_samples_value(self, bad):
        with pytest.raises(ValueError):
            tensor_to_histogram(torch.randn(8), max_samples=bad)

    @pytest.mark.parametrize("bad", [True, False, 1.5, "100"])
    def test_invalid_max_samples_type(self, bad):
        with pytest.raises(TypeError):
            tensor_to_histogram(torch.randn(8), max_samples=bad)


class TestLargeCountVsRangeOverflow:
    """区分 float32 计数精度上限（2**24）与区间算术溢出两个独立问题"""

    def test_chunked_histc_avoids_cpu_scaled_fallback_for_large_counts(self, monkeypatch):
        """显式关闭采样且元素数超限时，按块 histc 累加而不触发 _bincount_scaled"""
        monkeypatch.setattr(stats, "HISTC_FLOAT32_EXACT_LIMIT", 100)
        monkeypatch.setattr(stats, "HISTC_FLOAT32_CHUNK_SIZE", 40)
        scaled_calls = []
        monkeypatch.setattr(stats, "bincount_scaled", lambda *a, **kw: scaled_calls.append(a))

        # 连续与非连续大张量均应走分块路径且不触发全量拷贝
        t_contig = torch.linspace(-1.0, 1.0, 250)
        h_contig = tensor_to_histogram(t_contig, bins=5, max_samples=None)
        assert h_contig is not None
        _assert_valid_histogram(h_contig, total=250)
        assert h_contig.values == [50, 50, 50, 50, 50]

        t_non_contig = torch.linspace(-1.0, 1.0, 240).view(12, 20).T
        assert not t_non_contig.is_contiguous()
        h_non_contig = tensor_to_histogram(t_non_contig, bins=4, max_samples=None)
        assert h_non_contig is not None
        _assert_valid_histogram(h_non_contig, total=240)
        assert scaled_calls == []

    def test_real_over_2_pow_24_exact_and_sampled(self, monkeypatch):
        """实测 2**24 + 1 (16,777,217) 元素：默认采样控上限，exact 模式分块也不丢数不走 CPU 重算"""
        n = (1 << 24) + 1
        t = torch.zeros(n, dtype=torch.float32)
        t[0] = 1.0
        scaled_calls = []
        monkeypatch.setattr(stats, "bincount_scaled", lambda *a, **kw: scaled_calls.append(a))

        # 1. 默认采样模式：仅统计 <= DEFAULT_MAX_SAMPLES，绝不触发重算
        h_sampled = tensor_to_histogram(t, bins=4)
        assert h_sampled is not None
        _assert_valid_histogram(h_sampled, total=stats.DEFAULT_MAX_SAMPLES)
        assert scaled_calls == []

        # 2. 显式关闭采样：通过分块 histc 保留精确计数 16,777,217，且不触发 _bincount_scaled
        h_exact = tensor_to_histogram(t, bins=4, max_samples=None)
        assert h_exact is not None
        _assert_valid_histogram(h_exact, total=n)
        assert h_exact.values == [1 << 24, 0, 0, 1]
        assert scaled_calls == []


class TestAminmaxFastPath:
    """正常有限张量通过 aminmax 跳过 isfinite 掩码与副本分配，含 NaN/Inf 时回退过滤"""

    def test_finite_tensor_skips_isfinite_mask(self, monkeypatch):
        monkeypatch.setattr(
            torch.Tensor,
            "isfinite",
            lambda self: (_ for _ in ()).throw(AssertionError("isfinite should be skipped on finite tensors")),
        )
        t = torch.linspace(-2.0, 2.0, 64)
        h = _histogram(t, bins=4)
        _assert_valid_histogram(h, total=64)
        assert h.values == [16, 16, 16, 16]

    @pytest.mark.parametrize("bad_val", [float("nan"), float("inf"), float("-inf")], ids=["nan", "+inf", "-inf"])
    def test_non_finite_triggers_fallback_filtering(self, bad_val):
        t = torch.tensor([1.0, 2.0, bad_val, 3.0])
        h = _histogram(t, bins=2)
        _assert_valid_histogram(h, total=3)
        assert h.bins[0] == 1.0 and h.bins[-1] == 3.0


class TestDTensorLocalShard:
    """DTensor 在分桶前无通信提取本地分片（to_local），避免在 hook 内发起集合通信"""

    def test_dtensor_uses_to_local_without_touching_global_ops(self, monkeypatch):
        monkeypatch.setattr(utils, "ONCE_LOGGED_REASONS", set())
        local_shard = torch.tensor([-1.0, 0.0, 1.0, 2.0])
        to_local_calls = []

        class DTensor:
            __module__ = "torch.distributed.tensor"

            def detach(self):
                return self

            def numel(self):
                return 100

            def to_local(self):
                to_local_calls.append(True)
                return local_shard

            def aminmax(self):
                raise AssertionError("DTensor global aminmax must not be called")

        h = tensor_to_histogram(DTensor(), bins=4)
        assert to_local_calls == [True]
        assert h is not None
        _assert_valid_histogram(h, total=4)
        assert h.values == [1, 1, 1, 1]

    def test_real_dtensor_on_device_mesh_triggers_zero_collectives(self, monkeypatch):
        """在真实 2-rank DeviceMesh + DTensor 上验证只统计本地分片且零 c10d 集合通信"""
        dist = pytest.importorskip("torch.distributed")
        dtensor_mod = pytest.importorskip("torch.distributed.tensor")
        fake_pg = pytest.importorskip("torch.testing._internal.distributed.fake_pg")
        dispatch_mod = pytest.importorskip("torch.utils._python_dispatch")

        monkeypatch.setattr(utils, "ONCE_LOGGED_REASONS", set())
        dist.init_process_group("fake", store=fake_pg.FakeStore(), rank=0, world_size=2)
        try:
            mesh = dtensor_mod.init_device_mesh("cpu", (2,))
            local_shard = torch.tensor([[1.0, 2.0], [3.0, 4.0]])
            dt = dtensor_mod.DTensor.from_local(local_shard, mesh, [dtensor_mod.Shard(0)])
            assert tuple(dt.shape) == (4, 2)

            collectives = []

            class CatchCollective(dispatch_mod.TorchDispatchMode):
                def __torch_dispatch__(self, func, types, args=(), kwargs=None):
                    if "c10d" in str(func):
                        collectives.append(str(func))
                    return func(*args, **(kwargs or {}))

            # 先验证直接对 DTensor 执行全局归约确实会触发 c10d 通信（证明探针有效）
            with CatchCollective():
                _ = dt.min().full_tensor().item()
            assert any("all_reduce" in op for op in collectives), (
                f"expected direct DTensor reduction to issue c10d all_reduce, got {collectives}"
            )

            # 再验证 tensor_to_histogram 零通信且只统计当前 rank 的 4 个本地元素
            collectives.clear()
            with CatchCollective():
                h = tensor_to_histogram(dt, bins=4)
            assert collectives == []
            assert h is not None
            _assert_valid_histogram(h, total=4)
            assert h.values == [1, 1, 1, 1]
            assert h.bins == [1.0, 1.75, 2.5, 3.25, 4.0]
        finally:
            dist.destroy_process_group()
