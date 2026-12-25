"""Tests for the MLflow converter."""

import sys
from unittest.mock import MagicMock

import swanlab
from swanlab import vendor
from swanlab.converter.mlf.converter import MLFlowConverter


class _Page(list):
    def __init__(self, items, token):
        super().__init__(items)
        self.token = token


def test_converts_runs_from_every_page(monkeypatch):
    def make_run(index):
        run = MagicMock()
        run.info.run_id = f"run-{index}"
        run.data.tags = {"mlflow.runName": f"run-{index}"}
        run.data.params = {}
        run.data.metrics = {}
        return run

    pages = {None: _Page([make_run(0)], "next"), "next": _Page([make_run(1)], None)}
    client = MagicMock()
    client.search_runs.side_effect = lambda experiment_id, page_token=None: pages[page_token]
    mlflow = MagicMock()
    mlflow.MlflowClient.return_value = client
    mlflow.exceptions.MlflowException = KeyError
    monkeypatch.setitem(sys.modules, "mlflow", mlflow)
    monkeypatch.setitem(sys.modules, "mlflow.exceptions", mlflow.exceptions)
    monkeypatch.setitem(vendor.__dict__, "mlflow", mlflow)
    init = MagicMock()
    monkeypatch.setattr(swanlab, "init", init)
    monkeypatch.setattr(swanlab, "login", MagicMock())

    MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp")

    assert [call.kwargs["name"] for call in init.call_args_list] == ["run-0", "run-1"]
