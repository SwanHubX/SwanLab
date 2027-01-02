"""Shared evaluation sessions, training runs and console diagnostics."""

from __future__ import annotations

from types import SimpleNamespace
from unittest.mock import Mock

import pytest
import requests

from swanlab.sdk.internal import runtime_client as training
from swanlab.sdk.internal.eval import diagnostics
from swanlab.sdk.internal.pkg import console

from ._service import HOST, PROJECT, Service


@pytest.fixture
def service(monkeypatch):
    api = Service()

    def send(session, request, **kwargs):
        if session.trust_env:
            # The public Api uses the SDK session defaults and must only read after authentication.
            assert request.method == "GET" or request.url.endswith("/login/api_key")
        else:
            assert kwargs["allow_redirects"] is False
            assert kwargs["timeout"] <= 2.5
        return api.handle(request)

    monkeypatch.setattr(requests.Session, "send", send)
    return api


@pytest.fixture
def run(monkeypatch):
    sdk = SimpleNamespace(_base_url=HOST + "/api", api_key="test-key", request=Mock(side_effect=AssertionError))
    monkeypatch.setattr(training, "_default_client", sdk)
    return SimpleNamespace(**PROJECT, config={"lr": 1}, project_id="project", experiment_id="experiment")


@pytest.fixture
def eval_warnings(monkeypatch):
    diagnostics._warnings.cache_clear()
    messages = []
    skipped = []

    def capture(message):
        messages.append(message)
        skipped.append(console.capture_skipped())

    monkeypatch.setattr(console, "warning", capture)
    yield messages
    diagnostics._warnings.cache_clear()
    assert all(skipped)
    assert not console.capture_skipped()
