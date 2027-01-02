"""Request retries, acknowledgements and session isolation across hosts."""

from __future__ import annotations

from unittest.mock import Mock

import pytest
import requests

import swanlab
from swanlab.sdk.internal import runtime_client as training

from ._service import CONNECTION, HOST, OPTIONS, PROJECT, START, response


def test_retries_identical_body_and_id(service):
    service.lose.update(["evals", "samples", "aggregate"])
    with swanlab.eval.init(**START) as ev:
        assert ev.log_sample({"ok": True}, sample_id="one")
    assert ev.finish() and not service.lose
    for endpoint in ("evals", "samples", "aggregate"):
        one, two = service.requests[endpoint]
        assert one.body == two.body and one.url == two.url
    assert len(service.rows) == 1 and service.bodies("status") == [{"status": "FINISHED"}]


@pytest.mark.parametrize(
    "field,wrong",
    [
        ("evalId", "wrong"),
        ("evalId", "a" * 32),
        ("slug", "unexpected"),
        ("runId", "wrong"),
        ("metrics", ["other"]),
        ("datasetName", "other"),
        ("scoringRuleRef", "other@v2"),
        ("status", "FINISHED"),
        ("step", True),
        ("checkpointId", "wrong"),
    ],
)
def test_wrong_create_ack_never_receives_writes(service, field, wrong):
    service.override[field] = wrong
    ev = swanlab.eval.init(**START)
    assert not ev.finish() and ev.error and ev.eval_id
    assert not service.requests["status"] and not service.requests["aggregate"]


@pytest.mark.parametrize("can_confirm", [False, True])
def test_unacknowledged_terminal_write_is_not_reversed(service, monkeypatch, can_confirm):
    ev = swanlab.eval.init(**START)
    assert ev.log_sample({"ok": True}, sample_id="one")
    original = service.handle

    def lose_response(request):
        if request.method == "PATCH":
            original(request)
            raise requests.Timeout()
        return original(request)

    monkeypatch.setattr(service, "handle", lose_response)
    if not can_confirm:
        service.offline.add(ev.eval_id)
    assert ev.finish() is can_confirm and ev.finish() is can_confirm
    assert service.bodies("status") == [{"status": "FINISHED"}] * 2
    assert service.rows[ev.eval_id]["status"] == "FINISHED"
    if not can_confirm:
        assert ev.status == "FAILED" and ev.error and "eval_id" in ev.error


def test_partial_ack_fails_one_evaluation(service):
    service.short = True
    ev = swanlab.eval.init(**START)
    assert not ev.log_sample({"ok": 0}, sample_id="sample", flush=True)
    assert not ev.finish() and ev.error
    assert service.bodies("status") == [{"status": "FAILED"}] and not service.requests["aggregate"]


def test_media_upload_has_its_own_session_and_one_reference_per_sample(service, tmp_path):
    image = tmp_path / "test.png"
    image.write_bytes(b"\x89PNG\r\n\x1a\nextra")
    with swanlab.eval.init(**dict(START, metrics=["ok", "loss"])) as ev:
        assert ev.log_sample(
            {"ok": False, "loss": swanlab.eval.Score(0.7, reason="low confidence")},
            sample_id="q",
            output="",
            media={"input": [image], "reason": []},
        )
        assert len(service.requests["samples"]) == 1
    assert ev.finish() and len(service.requests["store"]) == 1
    first, second = service.bodies("samples")[0]["samples"]
    assert first["media"] == second["media"] and first["media"]["reason"] == []
    assert second["reason"] == "low confidence" and first["output"] == ""


def test_credentials_never_cross_hosts(service, run, monkeypatch):
    model = swanlab.Checkpoint("a", 0)
    assert swanlab.link(run, outputs=[model])
    for settings in ({"api_key": "test-key"}, {"api_key": "test-key", "api_host": None}):
        assert not swanlab.eval.init(**dict(START, settings=settings)).finish()
    training.reset()
    monkeypatch.setenv("SWANLAB_API_HOST", "https://other.invalid")
    monkeypatch.setenv("SWANLAB_API_KEY", "other")
    for overrides in ({}, {"settings": {"api_key": "other"}}, {"settings": {"api_host": HOST}}):
        assert not swanlab.eval.init(checkpoint=model, **{**OPTIONS, **overrides}).finish()
    assert [req.url for req in service.requests["api_key"]] == [HOST + "/api/login/api_key"]
    with swanlab.eval.init(**OPTIONS, **CONNECTION, checkpoint=model) as ev:
        assert ev.log_sample({"ok": True}, sample_id="x")
    assert ev.finish()


def test_login_error_categories_are_sanitized_and_limited_separately(monkeypatch, caplog, eval_warnings):
    def denied(session, req, **kwargs):
        return response(req, {"message": "private"}, 401)

    for _ in range(2):
        monkeypatch.setattr(requests.Session, "send", denied)
        rejected = swanlab.eval.init(**START)
        monkeypatch.setattr(requests.Session, "send", Mock(side_effect=requests.Timeout("private")))
        offline = swanlab.eval.init(**START)
        assert rejected.error and "authentication" in rejected.error
        assert offline.error and "network" in offline.error
        assert "private" not in rejected.error + offline.error + caplog.text + "".join(eval_warnings)
        assert eval_warnings == [rejected.error, offline.error]


def test_environment_key_without_host_stays_on_default_origin(monkeypatch, service):
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    args = dict(START, settings={"api_host": HOST})
    rejected = swanlab.eval.init(**args)
    assert rejected.error and not rejected.finish()
    with pytest.raises(ValueError, match="environment key"):
        swanlab.eval.Client(**PROJECT, host=HOST)
    assert not service.requests["api_key"]

    with swanlab.eval.init(**dict(args, settings={"api_host": "https://api.swanlab.cn:443/api"})) as public:
        assert public.log_sample({"ok": True}, sample_id="a")
    assert public.finish()
    monkeypatch.setenv("SWANLAB_API_HOST", HOST + "/api/")
    with swanlab.eval.init(**args) as private:
        assert private.log_sample({"ok": True}, sample_id="a")
    assert private.finish()
    monkeypatch.delenv("SWANLAB_API_HOST")
    with swanlab.eval.init(**START) as explicit:
        assert explicit.log_sample({"ok": True}, sample_id="a")
    assert explicit.finish()
    assert [req.url for req in service.requests["api_key"]] == [
        "https://api.swanlab.cn/api/login/api_key",
        HOST + "/api/login/api_key",
        HOST + "/api/login/api_key",
    ]


def test_explicit_host_is_distinct_from_the_default_during_private_training(service, run):
    public = "https://api.swanlab.cn"
    swanlab.merge_settings({"eval": {"max_samples": 50}})
    for settings in ({"api_host": public}, swanlab.Settings(api_host=public)):
        ev = swanlab.eval.init(**PROJECT, **OPTIONS, settings=settings)
        assert ev.error and not ev.finish()
    assert not service.requests
    with swanlab.eval.init(**PROJECT, **OPTIONS) as private:
        assert private.log({"ok": True})
    with swanlab.eval.init(**PROJECT, **OPTIONS, settings={"api_host": public, "api_key": "test-key"}) as explicit:
        assert explicit.log({"ok": False})
    assert private.finish() and explicit.finish()
    assert [req.url for req in service.requests["api_key"]] == [
        HOST + "/api/login/api_key",
        public + "/api/login/api_key",
    ]


def test_environment_hosts_accept_the_same_defaults_as_settings(service, monkeypatch):
    monkeypatch.setenv("SWANLAB_API_HOST", "api.example.invalid:8888")
    monkeypatch.setenv("SWANLAB_WEB_HOST", "web.example.invalid")
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    with swanlab.eval.init(**PROJECT, **OPTIONS) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish() and ev.url and ev.url.startswith("https://web.example.invalid/")
    with swanlab.eval.Client(**PROJECT) as api:
        assert api.project_id == "project"
    assert [req.url for req in service.requests["api_key"]] == [HOST + ":8888/api/login/api_key"] * 2


def test_global_key_stays_with_the_original_default_when_environment_changes(service, monkeypatch):
    swanlab.merge_settings({"api_key": "test-key"})
    monkeypatch.setenv("SWANLAB_API_HOST", HOST)
    with swanlab.eval.init(**PROJECT, **OPTIONS) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish()
    assert [req.url for req in service.requests["api_key"]] == ["https://api.swanlab.cn/api/login/api_key"]


def test_merging_only_eval_options_keeps_the_api_and_web_hosts_together(service, monkeypatch):
    swanlab.merge_settings({"eval": {"max_samples": 1}})
    monkeypatch.setenv("SWANLAB_API_HOST", HOST)
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    with swanlab.eval.init(**PROJECT, **OPTIONS) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish() and ev.url and ev.url.startswith(HOST + "/")
