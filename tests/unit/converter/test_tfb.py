from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest

from swanlab.converter.tfb import utils
from swanlab.converter.tfb.converter import TFBConverter


def _tensor(tag, data):
    return SimpleNamespace(tag=tag, tensor=np.asarray(data), HasField=lambda field: field == "tensor")


def _event(step, *values):
    return SimpleNamespace(step=step, wall_time=step, summary=SimpleNamespace(value=values))


@pytest.fixture(params=[0, 3])
def event_file(tmp_path, request):
    path = tmp_path / "events.out.tfevents.test"
    path.touch()
    events = [
        _event(1, _tensor("loss", 0.75), _tensor("histogram", [[1, 2, 3], [4, 5, 6]])),
        _event(2, _tensor("loss", [[0.5]]), _tensor("empty", [])),
        _event(request.param, _tensor("loss", [1, 2])),
    ]
    events.sort(key=lambda event: event.step)
    with mock.patch.object(utils, "vendor", np=np) as vendor:
        tb = vendor.tensorboard
        loader = tb.backend.event_processing.event_file_loader.EventFileLoader.return_value
        loader.Load.side_effect = lambda: iter(events)
        tb.util.tensor_util.make_ndarray.side_effect = lambda tensor: tensor
        yield path


def test_scalar_discovery(event_file):
    assert utils.get_tf_events_tags_type(str(event_file)) == {"loss": "scalar"}


def test_scalar_conversion(event_file):
    with mock.patch("swanlab.login"), mock.patch("swanlab.init") as init:
        TFBConverter(mode="offline", types="scalar").run(str(event_file.parent))
        assert init.return_value.log.call_args_list == [
            mock.call({"loss": 0.75}, step=1),
            mock.call({"loss": 0.5}, step=2),
        ]
