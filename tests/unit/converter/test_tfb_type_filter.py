from unittest.mock import Mock, call

import pytest

import swanlab
from swanlab.converter import TFBConverter
from swanlab.converter.tfb import converter


@pytest.mark.parametrize(
    ("types", "expected"),
    [
        ("scalar", {"loss": "scalar"}),
        ("text", {"phase": "text"}),
        ("scalar,text", {"loss": "scalar", "phase": "text"}),
        (None, {"loss": "scalar", "phase": "text"}),
        ("audio", {}),
    ],
)
def test_read_only_requested_tensorboard_types(monkeypatch, types, expected):
    tags = {"loss": "scalar", "phase": "text"}
    data = {"loss": [(1, 0.75, 100), (2, 0.5, 104)], "phase": [(1, "train", 90)]}
    read = Mock(side_effect=lambda path, selected: {name: data[name] for name in selected})
    monkeypatch.setattr(converter, "find_tfevents", lambda *a, **kw: {"train": ["events"]})
    monkeypatch.setattr(converter, "get_tf_events_tags_type", lambda path: tags)
    monkeypatch.setattr(converter, "get_tf_events_tags_data", read)
    monkeypatch.setattr(swanlab, "Text", str)
    login, init = Mock(), Mock()
    monkeypatch.setattr(swanlab, "login", login)
    monkeypatch.setattr(swanlab, "init", init)

    TFBConverter(mode="offline", types=types).run()

    if not expected:
        read.assert_not_called()
        login.assert_not_called()
        init.assert_not_called()
        return

    read.assert_called_once_with("events", expected)
    logged = [call({tag: value}, step=step) for tag in expected for step, value, _ in data[tag]]
    assert init.return_value.log.call_args_list == logged
    init.return_value.finish.assert_called_once_with()
