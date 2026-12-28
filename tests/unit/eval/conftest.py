"""Capture evaluation diagnostics at the SDK's normal console boundary."""

import pytest

from swanlab.sdk.internal.eval import diagnostics
from swanlab.sdk.internal.pkg import console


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
