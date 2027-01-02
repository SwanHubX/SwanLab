"""Evaluation IDs, resuming a session and concurrent writers."""

from __future__ import annotations

from unittest.mock import Mock
from urllib.parse import quote

import pytest

import swanlab
from swanlab.sdk.internal import runtime_client as training

from ._service import ACCESS, CONFIG, CONNECTION, DATA, HOST, OPTIONS, PROJECT, START


def test_default_evaluation_id_is_independent_of_training_and_existing_positional_arguments(service, monkeypatch):
    monkeypatch.setenv("SWANLAB_RUN_ID", "training")
    with swanlab.eval.init("demo", "org", None, DATA, None, None, None, None, None, "online", CONFIG) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish() and ev.id == ev.eval_id and ev.slug is None
    assert "slug" not in service.bodies("evals")[0]


def test_lost_create_responses_only_expose_the_candidate_if_it_is_the_actual_lookup_key(service):
    service.offline.add("evals")
    failed = swanlab.eval.init(**START)
    custom = swanlab.eval.init(**START, id="shared")
    first, retry, second, retry_custom = service.bodies("evals")
    assert first == retry and second == retry_custom
    assert failed.error and failed.eval_id == first["evalId"] and failed.metrics == ("ok",)
    assert failed.url == f"{HOST}/@org/demo/evals/{failed.eval_id}"
    assert failed.lineage_url == f"{HOST}/@org/demo/lineage?focus=eval%3A{failed.eval_id}"
    assert custom.error and custom.eval_id is custom.url is custom.lineage_url is None
    assert not service.requests["status"]


@pytest.mark.parametrize(
    "slug",
    [
        "",
        " ",
        "\u0085\u3000",
        ".",
        "..",
        "🚀" * 513,
        123,
        b"value",
        *[f"private{c}" for c in '<>:"/\\|?*#%\x00\x1f\x7f'],
    ],
)
def test_invalid_slug_does_not_start_a_request_or_interrupt_training(service, run, slug, eval_warnings):
    with swanlab.eval.init(run=run, **OPTIONS, id=slug) as ev:
        assert not ev.log({"ok": True})
    assert ev.error and "private" not in ev.error + "".join(eval_warnings)
    assert not service.requests and run.config == {"lr": 1}
    with swanlab.eval.Client(**PROJECT) as api, pytest.raises(ValueError):
        api.evaluation(slug)
    request = training._get_client().request
    assert isinstance(request, Mock)
    request.assert_not_called()


def test_resume_uses_the_saved_id_for_metrics_samples_media_status_and_queries(service):
    slug = " 加法 + e\u0301 & 检查 "
    with swanlab.eval.init(**CONNECTION, id=slug, dataset=DATA) as first:
        assert first.log_sample({"ok": True, "loss": 1, "old": 2}, sample_id="a")
    uid = first.eval_id
    assert first.finish() and first.id == first.slug == slug
    assert uid and len(uid) == 32 and uid == f"{int(uid, 16):032x}"
    service.lose.add("evals")
    with swanlab.eval.init(**CONNECTION, id=slug, dataset=DATA) as ev:
        assert ev.status == "RUNNING" and ev.id == ev.slug == slug and ev.eval_id == uid
        assert ev.metrics == ("ok", "loss", "old")
        assert ev.url == f"{HOST}/@org/demo/evals/{uid}"
        assert ev.lineage_url == f"{HOST}/@org/demo/lineage?focus=eval%3A{uid}"
        assert ev.log_sample({"loss": 0.5, "ok": False}, sample_id="b", media={"input": b"\x89PNG\r\n\x1a\nbody"})
        assert ev.log({"new": 8, "ok": 0.5}, count=2)
        assert ev.metrics == ("ok", "loss", "old", "new")
    assert ev.finish()
    create, resume, retry = service.bodies("evals")
    assert create["slug"] == resume["slug"] == slug
    assert resume == retry and create["evalId"] == uid != resume["evalId"]
    assert service.bodies(uid)[-1] == {"metrics": ["new"]}
    assert list(ev.summary) == ["ok", "loss", "new"]
    assert ev.summary["ok"] == swanlab.eval.Aggregate(0.5, reported=2)
    assert ev.summary["loss"].value == 0.5 and ev.summary["loss"].reported == 1
    for endpoint in ("aggregate", "samples"):
        assert service.requests[endpoint][-1].url == f"{HOST}/api/house/eval/{uid}/{endpoint}"
    assert service.requests["presign"][-1].url.endswith(f"/evals/{uid}/media/presign")
    assert service.requests["status"][-1].url.endswith(f"/evals/{uid}/status")

    with swanlab.eval.Client(**ACCESS) as api:
        record = api.evaluation(slug)
        assert service.requests[quote(slug, safe="")][0].url.endswith("/evals/" + quote(slug, safe=""))
        assert record.eval_id == api.evaluation(uid).eval_id == uid
        assert record.slug == api.evaluations().items[0].slug == slug
        assert record.id == f"eval:{uid}" and record.url == ev.url and record.lineage_url == ev.lineage_url
        assert record.summary() == {**first.summary, **ev.summary}
        assert record.samples().items[0].sample_id == record.sample("b", metric="loss").sample_id == "b"
        for endpoint in ("summary", "samples", "sample"):
            assert f"/evals/{uid}/{endpoint}" in service.requests[endpoint][-1].url


@pytest.mark.parametrize("slug", ["a" * 32, "🚀" * 512, ".v1.", "x\x85y"])
def test_custom_id_is_project_scoped_and_preserved_verbatim(service, slug):
    with swanlab.eval.init(**START, id=slug) as first:
        assert first.log({"ok": 1})
    with swanlab.eval.init(**dict(START, workspace="other"), id=slug) as second:
        assert second.log({"ok": 0})
    assert first.finish() and second.finish() and first.eval_id != second.eval_id
    with swanlab.eval.Client(**ACCESS) as api:
        assert api.evaluation(slug).eval_id == first.eval_id
    with swanlab.eval.Client(**dict(ACCESS, workspace="other")) as api:
        assert api.evaluation(slug).eval_id == second.eval_id


def test_resume_explicit_metrics_allow_only_declared_subset_and_preserve_unreported_history(service):
    with swanlab.eval.init(**dict(START, metrics=["ok", "loss", "old", "f1"]), id="val") as first:
        assert first.log({"ok": 1, "loss": 2, "old": 3, "f1": 4})
    with swanlab.eval.init(**dict(START, metrics=["ok", "f1", "loss"]), id="val") as ev:
        assert ev.metrics == ("ok", "loss", "f1")
        assert not ev.log({"old": 0})
        assert ev.log({"loss": 1})
    assert ev.finish() and list(ev.summary) == ["loss"]
    with swanlab.eval.init(**START, id="val") as empty:
        assert empty.status == "RUNNING"
    assert empty.finish() and not empty.summary
    assert len(service.requests["aggregate"]) == 2
    with swanlab.eval.Client(**ACCESS) as api:
        assert api.evaluation("val").summary() == {**first.summary, **ev.summary}


@pytest.mark.parametrize(
    "override",
    [
        {"slug": None},
        {"slug": "other"},
        {"evalId": "invalid"},
        {"metrics": ["loss", "ok"]},
        {"metrics": ["ok", "ok"]},
        {"metrics": ["ok", ""]},
        {"name": "other"},
        {"step": 2},
        {"runId": "other"},
        {"datasetName": "other"},
        {"scoringRuleRef": "other@v1"},
        {"checkpointId": "other"},
    ],
)
def test_unconfirmed_slug_response_never_writes_or_marks_another_evaluation_failed(service, override):
    service.override = {"evalId": "a" * 32, **override}
    with swanlab.eval.init(**START, id="val") as ev:
        assert not ev.log({"ok": 0})
    assert not ev.finish() and ev.error and ev.eval_id is None
    assert not service.requests["status"] and not service.requests["aggregate"]


def test_slug_query_rejects_wrong_identity_and_invalid_internal_id(service):
    with swanlab.eval.init(**START, id="val") as ev:
        assert ev.log({"ok": 1})
    assert ev.finish()
    with swanlab.eval.Client(**ACCESS) as api:
        service.rows[ev.eval_id]["slug"] = "other"
        with pytest.raises(ValueError, match="mismatch"):
            api.evaluation("val")
        service.rows[ev.eval_id].update(slug="val", evalId="wrong")
        with pytest.raises(ValueError, match="Invalid evaluation ID"):
            api.evaluation("val")


def test_overlapping_writers_follow_the_registered_union_and_only_publish_their_own_metrics(service):
    first = swanlab.eval.init(**CONNECTION, id="shared", dataset=DATA)
    second = swanlab.eval.init(**CONNECTION, id="shared", dataset=DATA)
    assert first.eval_id == second.eval_id
    assert second.log_sample({"ok": True}, sample_id="one")
    assert first.log({"loss": 0.5})
    assert first.metrics == ("ok", "loss")
    assert second.log({"latency": 10})
    assert second.metrics == ("ok", "loss", "latency")
    assert first.finish() and second.finish()
    assert list(first.summary) == ["loss"] and list(second.summary) == ["ok", "latency"]
    with swanlab.eval.Client(**ACCESS) as api:
        assert api.evaluation("shared").summary() == {**first.summary, **second.summary}


def test_late_registration_can_publish_and_a_failed_writer_cannot_reverse_completion(service):
    first = swanlab.eval.init(**CONNECTION, id="shared", dataset=DATA)
    late = swanlab.eval.init(**CONNECTION, id="shared", dataset=DATA)
    interrupted = swanlab.eval.init(**CONNECTION, id="shared", dataset=DATA)
    assert first.log({"ok": 1}) and first.finish()
    assert late.log({"loss": 0.5}) and late.finish()
    assert list(late.summary) == ["loss"]
    with pytest.raises(RuntimeError), interrupted:
        raise RuntimeError()
    assert service.bodies("status")[-1] == {"status": "FAILED", "ifStatus": "RUNNING"}
    assert service.rows[first.eval_id]["status"] == "FINISHED"
    assert len(service.requests["aggregate"]) == 2


def test_resume_uses_checkpoint_identity_from_create_response_and_reads_server_metric_names(service):
    args = dict(START, id="check", checkpoint=swanlab.Checkpoint("model", 1))
    service.offline.add("w")
    with swanlab.eval.init(**args) as first:
        assert first.log({"ok": 1})
    service.rows[first.eval_id]["metrics"].extend([".accuracy", "loss/"])
    with swanlab.eval.init(**dict(args, metrics=None)) as ev:
        assert ev.checkpoint_id == "w" and ev.run_id == "experiment" and ev.step == 1
        assert ev.log({".accuracy": 0.7, "loss/": 0.1})
    assert ev.finish() and not service.requests["w"]
    with swanlab.eval.Client(**ACCESS) as api:
        assert api.evaluations().items[0].metrics == api.evaluation("check").metrics == ("ok", ".accuracy", "loss/")
    service.override["checkpointName"] = "other"
    assert not swanlab.eval.init(**args).finish()
    assert len(service.requests["status"]) == 2
