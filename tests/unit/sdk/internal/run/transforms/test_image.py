"""
@description: Image 对 PyTorch Tensor 输入的单元测试
"""

import numpy as np
import PIL.Image
import pytest

from swanlab.sdk.internal.run.transforms.image import Image

torch = pytest.importorskip("torch")


def _pixels(image: Image) -> np.ndarray:
    return np.asarray(PIL.Image.open(image.buffer))


def test_uint8_tensor_keeps_pixel_values():
    pixels = np.random.default_rng(0).integers(10, 200, (6, 8, 3), dtype=np.uint8)
    tensor = torch.from_numpy(pixels).permute(2, 0, 1)
    np.testing.assert_array_equal(_pixels(Image(tensor)), pixels)


@pytest.mark.parametrize("dtype", [torch.bool, torch.int64])
def test_non_float_tensor(dtype):
    mask = torch.tensor([[0, 1], [1, 0]], dtype=dtype)
    np.testing.assert_array_equal(_pixels(Image(mask))[..., 0], [[0, 255], [255, 0]])


@pytest.mark.parametrize("mode", ["L", "RGB", "RGBA"])
@pytest.mark.parametrize("dtype", [torch.uint8, torch.float32])
def test_tensor_mode(mode, dtype):
    tensor = torch.arange(3 * 4 * 4).reshape(3, 4, 4).to(dtype)
    expected = PIL.Image.fromarray(_pixels(Image(tensor))).convert(mode)
    np.testing.assert_array_equal(_pixels(Image(tensor, mode=mode)), np.asarray(expected))
