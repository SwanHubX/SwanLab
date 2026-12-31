"""Tests for the MLflow converter."""

import importlib
import types
from unittest.mock import MagicMock

import pytest

import swanlab
from swanlab import vendor
from swanlab.converter.mlf.converter import MLFlowConverter


class _Page(list):
    def __init__(self, items, token):
        super().__init__(items)
        self.token = token


class _MlflowException(Exception):
    def __init__(self, message="error", error_code=None):
        super().__init__(message)
        self.error_code = error_code


def _make_run(index, experiment_id="exp", lifecycle_stage="active"):
    run = MagicMock()
    run.info.run_id = f"run-{index}"
    run.info.experiment_id = experiment_id
    run.info.lifecycle_stage = lifecycle_stage
    run.data.tags = {"mlflow.runName": f"run-{index}"}
    run.data.params = {}
    run.data.metrics = {}
    return run


def _patch_mlflow(monkeypatch, client):
    mlflow = MagicMock()
    mlflow.MlflowClient.return_value = client
    mlflow.exceptions.MlflowException = _MlflowException
    monkeypatch.setitem(vendor.__dict__, "mlflow", mlflow)
    init = MagicMock()
    login = MagicMock()
    monkeypatch.setattr(swanlab, "init", init)
    monkeypatch.setattr(swanlab, "login", login)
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


@pytest.mark.parametrize(
    "error_code",
    ["RESOURCE_DOES_NOT_EXIST", "INVALID_PARAMETER_VALUE", "INVALID_STATE"],
)
def test_missing_requested_run_raises_value_error(monkeypatch, error_code):
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    client.get_run.side_effect = _MlflowException(error_code=error_code)
    _patch_mlflow(monkeypatch, client)

    with pytest.raises(ValueError, match='Could not find MLflow run with id "run-7"'):
        MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp", run_id="run-7")


def test_unexpected_mlflow_error_propagates(monkeypatch):
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    error = _MlflowException(error_code="PERMISSION_DENIED")
    client.get_run.side_effect = error
    _patch_mlflow(monkeypatch, client)

    with pytest.raises(_MlflowException) as exc_info:
        MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp", run_id="run-7")
    assert exc_info.value is error


def test_requested_run_from_other_experiment_raises_value_error(monkeypatch):
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    client.get_run.return_value = _make_run(7, experiment_id="other-exp")
    _patch_mlflow(monkeypatch, client)

    with pytest.raises(ValueError, match='Could not find MLflow run with id "run-7"'):
        MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp", run_id="run-7")


def test_deleted_requested_run_raises_value_error(monkeypatch):
    client = MagicMock()
    client.get_experiment.return_value.experiment_id = "exp"
    client.get_run.return_value = _make_run(7, lifecycle_stage="deleted")
    init = _patch_mlflow(monkeypatch, client)

    with pytest.raises(ValueError, match='Could not find MLflow run with id "run-7"'):
        MLFlowConverter(project="p").run(tracking_uri="uri", experiment="exp", run_id="run-7")

    swanlab.login.assert_not_called()
    init.assert_not_called()


def test_vendor_lazy_loads_mlflow_exceptions(monkeypatch):
    calls = []
    mlflow_module = types.ModuleType("mlflow")
    exceptions_module = types.ModuleType("mlflow.exceptions")
    setattr(exceptions_module, "MlflowException", _MlflowException)
    real_import_module = importlib.import_module

    def fake_import_module(name, package=None):
        calls.append(name)
        if name == "mlflow":
            return mlflow_module
        if name == "mlflow.exceptions":
            setattr(mlflow_module, "exceptions", exceptions_module)
            return exceptions_module
        return real_import_module(name, package)

    monkeypatch.setattr(vendor.importlib, "import_module", fake_import_module)
    had_mlflow = "mlflow" in vendor.__dict__
    original = vendor.__dict__.pop("mlflow", None)
    try:
        mlflow = vendor.mlflow
        assert mlflow is mlflow_module
        assert mlflow.exceptions.MlflowException is _MlflowException
        assert calls == ["mlflow", "mlflow.exceptions"]
    finally:
        vendor.__dict__.pop("mlflow", None)
        if had_mlflow:
            vendor.__dict__["mlflow"] = original
