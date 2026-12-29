"""Tests for the MLflow converter."""

from unittest.mock import MagicMock

import swanlab
from swanlab import vendor
from swanlab.converter.mlf.converter import MLFlowConverter


class _Page(list):
    def __init__(self, items, token):
        super().__init__(items)
        self.token = token


def _make_run(index, experiment_id="exp"):
    run = MagicMock()
    run.info.run_id = f"run-{index}"
    run.info.experiment_id = experiment_id
    run.data.tags = {"mlflow.runName": f"run-{index}"}
    run.data.params = {}
    run.data.metrics = {}
    return run


def _patch_mlflow(monkeypatch, client):
    mlflow = MagicMock()
    mlflow.MlflowClient.return_value = client
    mlflow.exceptions.MlflowException = KeyError
    monkeypatch.setitem(vendor.__dict__, "mlflow", mlflow)
    init = MagicMock()
    monkeypatch.setattr(swanlab, "init", init)
    monkeypatch.setattr(swanlab, "login", MagicMock())
    return init


def test_converts_runs_from_every_page(monkeypatch):
    pages = {None: _Page([_make_run(0)], "next"), "next": _Page([_make_run(1)], None)}
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    client.search_runs.side_effect = lambda experiment_id, page_token=None: pages[page_token]
    init = _patch_mlflow(monkeypatch, client)

    MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp")

    assert [call.kwargs["name"] for call in init.call_args_list] == ["run-0", "run-1"]


def test_converts_only_requested_run_without_listing_pages(monkeypatch):
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    client.get_run.return_value = _make_run(7)
    init = _patch_mlflow(monkeypatch, client)

    MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp", run_id="run-7")

    assert [call.kwargs["name"] for call in init.call_args_list] == ["run-7"]
    client.get_run.assert_called_once_with("run-7")
    client.search_runs.assert_not_called()
