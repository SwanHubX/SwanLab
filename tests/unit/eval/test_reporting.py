"""Exercise the actual HTTP request preparation, including loss of a successful acknowledgement."""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from types import SimpleNamespace
from typing import Any
from unittest.mock import Mock
from urllib.parse import parse_qs, quote, unquote, urlsplit

import pytest
import requests

import swanlab
from swanlab.exceptions import ApiError
from swanlab.sdk.internal import runtime_client as training
from swanlab.sdk.internal.pkg import console, fork

HOST = "https://api.example.invalid"
PROJECT = dict(project="demo", workspace="org")
ACCESS: dict[str, Any] = dict(**PROJECT, api_key="test-key", host=HOST)
DATA = swanlab.Dataset("demo", path=["hf://datasets/demo", "./local"])
CONFIG = dict(api_host=HOST, api_key="test-key")
CONNECTION: dict[str, Any] = dict(**PROJECT, settings=CONFIG)
OPTIONS: dict[str, Any] = dict(dataset=DATA, metrics=["ok"], rule="check@v1")
START: dict[str, Any] = dict(**CONNECTION, **OPTIONS, run="experiment", step=1)


def response(request, row, status=200):
    result = requests.Response()
    result.status_code = status
    result.request, result.url = request, request.url
    result.headers["Content-Type"] = "application/json"
    result._content = json.dumps(row).encode()
    return result


class Service:
    def __init__(self):
        self.requests = defaultdict(list)
        self.rows = {}
        self.slugs = {}
        self.summaries = defaultdict(dict)
        self.weights = {}
        self.datasets = {}
        self.lose = set()
        self.offline = set()
        self.short = False
        self.override = {}
        self.run_override = {}

    def bodies(self, name):
        return [json.loads(req.body) for req in self.requests[name] if req.body is not None]

    def handle(self, req):
        url = urlsplit(req.url)
        parent, endpoint = url.path.rsplit("/", 1)
        self.requests[endpoint].append(req)
        if endpoint in self.offline:
            raise requests.Timeout("private")
        if endpoint == "api_key":
            assert req.headers["authorization"] == "test-key"
            return response(req, {"sid": f"independent-{len(self.requests[endpoint])}"})
        assert "authorization" not in req.headers
        if url.hostname == "media.example.invalid":
            assert "cookie" not in req.headers
            return response(req, {}, 204)
        assert req.headers["cookie"].startswith("sid=independent-")
        payload = json.loads(req.body) if req.body else {}
        code = 200
        if endpoint == "demo":
            row = {"cuid": "project"}
        elif parent.endswith("/runs") and req.method == "GET":
            row = {"cuid": "experiment", "slug": unquote(endpoint), **self.run_override}
        elif endpoint == "lineage" and req.method == "PATCH":
            assert url.path == "/api/projects/org/demo/runs/experiment/lineage"
            assert payload.pop("action") == "registerCheckpoint"
            self.weights["w"] = dict(payload, checkpointId="w", runId="experiment")
            row = dict(action="registerCheckpoint", runId="experiment", checkpointId="w")
        elif endpoint == "evals" and req.method == "POST":
            uid = payload["evalId"]
            if "slug" in payload:
                uid = self.slugs.setdefault((url.path, payload["slug"]), uid)
                if uid != payload["evalId"]:
                    self.rows[uid]["status"] = "RUNNING"
            if "checkpoint" in payload:
                self.weights["w"] = dict(payload.pop("checkpoint"), checkpointId="w", runId=payload["runId"])
                payload["checkpointId"] = "w"
                payload["checkpointName"] = self.weights["w"]["name"]
            elif "checkpointId" in payload:
                weight = self.weights[payload["checkpointId"]]
                payload.setdefault("runId", weight["runId"])
                payload.setdefault("step", weight["step"])
            payload.setdefault("runId", None)
            payload.setdefault("step", None)
            payload["runName"] = "training" if payload["runId"] else None
            payload.setdefault("checkpointId", None)
            code = 200 if uid in self.rows else 201
            payload.setdefault("scoringRuleRef", None)
            payload.setdefault("metrics", [])
            payload.setdefault("datasetCuid", "data")
            if "datasetName" in payload:
                dataset = self.datasets.setdefault(
                    payload["datasetCuid"],
                    dict(datasetCuid=payload["datasetCuid"], datasetName=payload["datasetName"], paths=[]),
                )
                if "datasetPaths" in payload:
                    dataset["paths"] = payload["datasetPaths"]
                if "targetSamples" in payload:
                    dataset["targetSamples"] = payload["targetSamples"]
            dataset = self.datasets[payload["datasetCuid"]]
            payload.update(datasetName=dataset["datasetName"], datasetPaths=dataset["paths"])
            self.rows.setdefault(uid, dict(payload, status="RUNNING"))
            row = dict(self.rows[uid], **self.override)
        elif endpoint == "evals":
            query = parse_qs(url.query)
            rows = list(self.rows.values())
            if query.get("standalone") == ["true"]:
                assert query["scope"] == ["project"] and "runId" not in query
                rows = [row for row in rows if row["runId"] is None]
            if "datasetCuid" in query:
                assert query["scope"] == ["dataset"]
                rows = [row for row in rows if row["datasetCuid"] == query["datasetCuid"][0]]
            if "runId" in query:
                rows = [row for row in rows if row["runId"] == query["runId"][0]]
            row = dict(list=rows, total=len(rows), size=20)
        elif endpoint == "status":
            row = self.rows[url.path.split("/")[-2]]
            if payload.get("ifStatus", row["status"]) == row["status"]:
                row["status"] = payload["status"]
        elif endpoint in ("samples", "aggregate") and req.method == "POST":
            assert payload["projectId"] == "project" and len(payload) == 2
            cells = payload["samples" if endpoint == "samples" else "metrics"]
            if endpoint == "aggregate":
                self.summaries[parent.split("/")[-1]].update((item["metric"], item) for item in cells)
            row = {"accepted": len(cells) - int(self.short)}
        elif endpoint == "presign":
            row = dict(url="https://media.example.invalid/store", key="media-key", fields={"policy": "test"})
        elif "/datasets/" in url.path:
            if endpoint not in self.datasets:
                return response(req, {}, 404)
            row = self.datasets[endpoint]
        elif endpoint == "summary":
            row = list(self.summaries[parent.split("/")[-1]].values())
        elif endpoint == "samples":
            row = dict(evalId=url.path.split("/")[-2], list=self.bodies("samples")[-1]["samples"], size=20, total=1)
        elif endpoint == "sample":
            row = dict(self.bodies("samples")[-1]["samples"][0], evalId=url.path.split("/")[-2])
        elif endpoint in self.weights:
            row = self.weights[endpoint]
        elif endpoint in self.rows:
            row = self.rows[endpoint]
            if req.method == "PATCH":
                row["metrics"] = list(dict.fromkeys(row["metrics"] + payload["metrics"]))
        elif (parent, unquote(endpoint)) in self.slugs:
            row = self.rows[self.slugs[parent, unquote(endpoint)]]
        else:
            return response(req, {}, 404)
        if endpoint in self.lose:
            self.lose.remove(endpoint)
            raise requests.ConnectionError("response lost")
        return response(req, row, code)


@pytest.fixture
def service(monkeypatch):
    api = Service()

    def send(session, request, **kwargs):
        assert not session.trust_env and kwargs["allow_redirects"] is False
        assert kwargs["timeout"] <= (10 if urlsplit(request.url).hostname == "media.example.invalid" else 2.5)
        return api.handle(request)

    monkeypatch.setattr(requests.Session, "send", send)
    return api


@pytest.fixture
def run(monkeypatch):
    sdk = SimpleNamespace(_base_url=HOST + "/api", api_key="test-key", request=Mock(side_effect=AssertionError))
    monkeypatch.setattr(training, "_default_client", sdk)
    return SimpleNamespace(**PROJECT, config={"lr": 1}, project_id="project", experiment_id="experiment")


def test_independent_evaluations_and_post_training_replay(service, run, tmp_path):
    train = swanlab.Checkpoint("model", 4, path="weights/model.bin")
    before = run.config.copy()
    assert swanlab.link(run, outputs=[train])
    assert train.id == "w" and train.run_id == "experiment"
    assert service.requests["lineage"][0].headers["cookie"] == "sid=independent-1"
    first = swanlab.eval.init(checkpoint=train, **OPTIONS)
    second = swanlab.eval.init(run=run, step=5, **OPTIONS)
    assert first.run_id == second.run_id == "experiment"
    assert first.step == 4 and first.checkpoint_id == "w" and second.checkpoint_id is None
    assert first.eval_id != second.eval_id and run.config == before
    body = service.bodies("evals")[0]
    assert body["checkpointId"] == "w" and "checkpoint" not in body
    training.reset()
    assert first.log_sample({"ok": True}, sample_id="q", output=7)
    assert second.log_sample({"ok": False}, sample_id="q") and second.finish()
    assert first.status == "RUNNING" and first.finish()
    assert {c.headers["cookie"] for c in service.requests["status"]} == {"sid=independent-2", "sid=independent-3"}
    with swanlab.eval.Client(**ACCESS) as reader:
        assert reader.project_id == "project" and reader.evaluations().total == 2
        assert first.eval_id
        with swanlab.eval.init(
            **CONNECTION,
            checkpoint=swanlab.Checkpoint(id="w"),
            dataset=reader.dataset("data").ref,
            metrics=["ok"],
            rule="check@v1",
        ) as replay:
            assert replay.step == 4 and replay.run_id == "experiment" and replay.eval_id != first.eval_id
            assert replay.log({"ok": 0.2})
        assert replay.finish() and replay.eval_id
        replay_body = service.bodies("evals")[-1]
        assert replay_body["checkpointId"] == "w" and "runId" not in replay_body and "step" not in replay_body
        assert not service.requests["w"]
        saved = reader.evaluation(replay.eval_id)
        assert saved.status == "FINISHED" and saved.summary()["ok"].value == 0.2
        assert [item.sample_id for item in reader.evaluation(first.eval_id).samples().items] == ["q"]
        assert reader.evaluation(first.eval_id).sample("q", metric="ok").output == "7"
        assert reader.checkpoint(swanlab.Checkpoint(id="w")).paths == ["weights/model.bin"]
    assert not training.exists() and not swanlab.has_run() and not list(tmp_path.iterdir())


def test_retries_identical_body_and_id(service):
    service.lose.update(["evals", "samples", "aggregate"])
    with swanlab.eval.init(**START) as ev:
        assert ev.log_sample({"ok": True}, sample_id="one")
    assert ev.finish() and not service.lose
    for endpoint in ("evals", "samples", "aggregate"):
        one, two = service.requests[endpoint]
        assert one.body == two.body and one.url == two.url
    assert len(service.rows) == 1 and service.bodies("status") == [{"status": "FINISHED"}]


def test_default_evaluation_id_is_independent_of_training_and_existing_positional_arguments(service, monkeypatch):
    monkeypatch.setenv("SWANLAB_RUN_ID", "training")
    with swanlab.eval.init("demo", "org", None, DATA, None, None, None, None, None, "online", CONFIG) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish() and ev.id == ev.eval_id and ev.slug is None
    assert "slug" not in service.bodies("evals")[0]


def path_run(path="/@org/demo/训练 + 1"):
    settings = swanlab.Settings.model_validate({**CONFIG, "project": {"workspace": "org", "name": "demo"}})
    return SimpleNamespace(
        mode="online", id="display", path=path, _ctx=SimpleNamespace(config=SimpleNamespace(settings=settings))
    )


@pytest.mark.parametrize("prefix", ["/@", "/", ""])
def test_path_only_training_resolves_custom_id_in_the_bound_project_and_host(service, prefix):
    run = path_run(prefix + "org/demo/训练 + 1")
    weight = swanlab.Checkpoint("model", 2)
    assert swanlab.link(run, outputs=[weight])
    assert weight.run_id == "experiment" and not training.exists()
    # A new run can take the same slug after deletion. Only the new instance may use its CUID.
    service.run_override["cuid"] = "replacement"
    run.alive = False
    with swanlab.eval.init(run=run, dataset=DATA, id="val") as ev:
        assert ev.log({"ok": True})
    assert ev.finish() and ev.run_id == service.bodies("evals")[0]["runId"] == "experiment"
    encoded = quote("训练 + 1", safe="")
    assert service.requests[encoded][0].url == f"{HOST}/api/project/org/demo/runs/{encoded}"
    assert not training.exists() and "test-key" not in repr(swanlab.eval.run_info(run))
    assert len(service.requests[encoded]) == 1
    assert swanlab.eval.run_info(path_run()).run_id == "replacement"


@pytest.mark.parametrize(
    "options", [{"mode": "offline"}, {"step": -1}, {"project": "other"}, {"settings": {"api_host": "elsewhere"}}]
)
def test_disabled_or_mismatched_path_lookup_does_not_contact_training(service, options):
    ev = swanlab.eval.init(run=path_run(), dataset=DATA, **options)
    assert ev.error and not ev.finish() and not service.requests


def test_path_only_training_must_be_bound_and_resolve_the_requested_identity(service):
    run = path_run()
    assert not swanlab.link(run, inputs=[swanlab.Checkpoint("unregistered", 1)]) and not service.requests
    run.mode = "offline"
    assert not swanlab.eval.init(run=run, dataset=DATA).finish() and not service.requests
    run.mode = "online"
    run.path = None
    assert not swanlab.eval.init(run=run, dataset=DATA).finish() and not service.requests
    service.run_override = {"slug": "other", "cuid": "training"}
    assert not swanlab.eval.init(run=path_run("/org/demo/training"), dataset=DATA).finish()
    assert not service.requests["evals"] and not service.requests["status"]


def test_path_only_training_pending_or_other_project_does_not_produce_a_binding(service):
    class Pending:
        mode = "online"

        @property
        def path(self):
            raise ValueError("sensitive details")

    with pytest.raises(ValueError, match="not bound") as error:
        swanlab.eval.run_info(Pending())
    assert "sensitive" not in str(error.value) and not service.requests
    service.run_override["projectId"] = "other"
    rejected = swanlab.eval.init(run=path_run(), dataset=DATA)
    assert rejected.error and not service.requests["evals"] and not service.requests["status"]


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


@pytest.mark.parametrize("explicit_flush", [False, True])
def test_log_overwrites_are_independent_of_batch_boundaries(service, explicit_flush):
    with swanlab.eval.init(**START) as ev:
        for pred in [0, 1]:
            assert ev.log_sample({"ok": pred}, sample_id=str(pred), flush=explicit_flush)
            assert ev.log({"ok": pred}, count=1_000_000)
        assert len(service.requests["samples"]) == (2 if explicit_flush else 0)
        assert not service.requests["aggregate"]
    assert ev.finish()
    assert [cell["value"] for p in service.bodies("samples") for cell in p["samples"]] == [0, 1]
    assert service.bodies("aggregate")[0]["metrics"] == [{"metric": "ok", "avgValue": 1.0, "reported": 1_000_000}]


@pytest.mark.parametrize("width", [1, 3, 100])
def test_bound_batches(service, width):
    scores = {f"m{i}": 1 for i in range(width)}
    with swanlab.eval.init(**dict(START, metrics=list(scores))) as ev:
        for i in range(201 // width + 1):
            assert ev.log_sample(scores, sample_id=str(i), output="字" * 1365)
    assert ev.finish()
    assert all(len(req.body) <= 512 * 1024 for req in service.requests["samples"])
    batches = [b["samples"] for b in service.bodies("samples")]
    assert all(1 <= len(b) <= 100 for b in batches)
    assert sum(map(len, batches)) == (201 // width + 1) * width


@pytest.mark.parametrize("exc", [ValueError("private"), KeyboardInterrupt(), SystemExit(2)])
def test_user_exceptions_survive_context_cleanup(service, exc):
    ev = swanlab.eval.init(**START)
    with pytest.raises(type(exc)) as caught:
        with ev:
            raise exc
    assert caught.value is exc
    assert ev.error and "private" not in ev.error and not ev.finish()
    assert service.bodies("status") == [{"status": "FAILED"}]


def test_partial_ack_fails_one_evaluation(service):
    service.short = True
    ev = swanlab.eval.init(**START)
    assert not ev.log_sample({"ok": 0}, sample_id="sample", flush=True)
    assert not ev.finish() and ev.error
    assert service.bodies("status") == [{"status": "FAILED"}] and not service.requests["aggregate"]


def test_dataset_upsert_and_project_queries(service):
    with swanlab.eval.Client(**ACCESS) as api:
        with pytest.raises(ApiError) as failure:
            api.dataset("data")
        assert failure.value.response.status_code == 404
        for paths in (DATA.paths, None, []):
            data = swanlab.Dataset("demo", paths, size=6)
            with swanlab.eval.init(**dict(START, dataset=data), name="independent") as ev:
                assert ev.log_sample({"ok": True}, sample_id="1")
            body = service.bodies("evals")[-1]
            assert body["datasetName"] == "demo" and body["targetSamples"] == 6
            assert ("datasetPaths" in body) == (paths is not None)
            assert ev.finish() and ev.dataset_cuid == "data"
            saved = api.dataset(ev.dataset_cuid)
            assert saved.paths == (DATA.paths if paths is None else paths)
            assert saved.target_samples == 6
            assert ev.eval_id and api.evaluation(ev.eval_id).name == "independent"
            assert api.evaluation(ev.eval_id).dataset_paths == saved.paths
        with swanlab.eval.init(**dict(START, dataset=swanlab.Dataset(id="data"))) as by_id:
            assert by_id.log({"ok": True})
        body = service.bodies("evals")[-1]
        assert body["datasetCuid"] == "data" and "datasetName" not in body and "datasetPaths" not in body
        assert api.dataset("data").evaluations().total == 4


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


def test_registered_checkpoint_detail_timeout_closes_only_the_created_evaluation(service):
    service.offline.add("w")
    ev = swanlab.eval.init(**START, checkpoint=swanlab.Checkpoint("model", 1))
    assert ev.eval_id and ev.error and not ev.finish() and not ev.finish()
    assert len(service.requests["w"]) == 2
    assert service.rows[ev.eval_id]["status"] == "FAILED"
    assert service.bodies("status") == [{"status": "FAILED"}]
    assert not service.requests["aggregate"] and not service.requests["samples"]


@pytest.mark.parametrize("checkpoint", [None, swanlab.Checkpoint("model", 1), swanlab.Checkpoint(id="w")])
def test_create_count_conflict_after_identity_match_marks_failed(service, checkpoint):
    service.weights["w"] = dict(checkpointId="w", runId="experiment", step=1)
    service.override["targetSamples"] = 5
    args = dict(START, dataset=swanlab.Dataset("demo", size=6))
    ev = swanlab.eval.init(**args, checkpoint=checkpoint)
    assert ev.error and "size" in ev.error and not ev.finish()
    assert service.rows[ev.eval_id]["status"] == "FAILED"
    assert service.bodies("status") == [{"status": "FAILED"}]


@pytest.mark.parametrize(
    "checkpoint, returned_id",
    [
        (None, "unrelated"),
        (swanlab.Checkpoint(id="w"), "unrelated"),
        (swanlab.Checkpoint(id="w"), None),
        (swanlab.Checkpoint("model", 1), None),
    ],
)
def test_size_conflict_never_overrides_checkpoint_identity_checks(service, checkpoint, returned_id):
    service.weights["w"] = dict(checkpointId="w", runId="experiment", step=1)
    service.override.update(checkpointId=returned_id, targetSamples=100)
    args = dict(START, dataset=swanlab.Dataset("demo", size=6))
    ev = swanlab.eval.init(**args, checkpoint=checkpoint)
    assert not ev.finish() and ev.error
    assert not service.requests["status"]


def test_checkpoint_metadata_for_another_experiment_cannot_be_confirmed(service):
    service.override.update(checkpointId="foreign")
    service.weights["foreign"] = dict(checkpointId="foreign", runId="another", name="model", step=1)
    ev = swanlab.eval.init(**START, checkpoint=swanlab.Checkpoint("model", 1))
    assert not ev.finish() and ev.error and not service.requests["status"]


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


def test_link_retries_the_same_registration_after_a_lost_ack(service, run):
    weight = swanlab.Checkpoint("model", step=0)
    service.lose.add("lineage")
    assert swanlab.link(run, outputs=[weight])
    first, retry = service.requests["lineage"]
    assert first.url == retry.url and first.body == retry.body
    assert json.loads(first.body) == {"action": "registerCheckpoint", "name": "model", "step": 0}
    assert weight.id == "w" and weight.run_id == "experiment" and len(service.weights) == 1


@pytest.mark.parametrize("status", [403, 404, 409, 503])
def test_rejected_link_never_falls_back_to_config_or_interrupts_evaluation(
    service, run, status, monkeypatch, caplog, eval_warnings
):
    handle = service.handle
    writes = []

    def reject_lineage(req):
        if req.url.endswith("/lineage"):
            writes.append(req)
            return response(req, {"message": "private"}, status)
        return handle(req)

    monkeypatch.setattr(service, "handle", reject_lineage)
    weight = swanlab.Checkpoint("model", 1)
    with swanlab.eval.init(run=run, step=1, **OPTIONS) as ev:
        assert not swanlab.link(run, outputs=[weight])
        assert weight.id is None and weight.run_id is None and run.config == {"lr": 1}
        assert ev.log_sample({"ok": True}, sample_id="q")
    assert len(writes) == (2 if status == 503 else 1)
    assert ev.finish() and len(eval_warnings) == 1 and "SwanLab link failed" in eval_warnings[0]
    assert "private" not in eval_warnings[0] + caplog.text


def test_standalone_evaluation_and_run_without_step_are_distinct(service, run):
    service.lose.add("evals")
    with swanlab.eval.init(**PROJECT, **OPTIONS) as standalone:
        assert standalone.log_sample({"ok": True}, sample_id="q", output="ok")
    assert standalone.finish() and standalone.eval_id
    assert standalone.run_id is standalone.run_name is standalone.checkpoint_id is standalone.step is None
    one, retry = service.bodies("evals")
    assert one == retry and not ({"runId", "step", "checkpointId", "checkpoint"} & one.keys())
    assert not service.requests["lineage"] and run.config == {"lr": 1}

    with swanlab.eval.init(run=run, **OPTIONS) as linked:
        assert linked.log_sample({"ok": False}, sample_id="q")
    assert linked.finish() and linked.run_id == "experiment" and linked.step is None
    assert "step" not in service.bodies("evals")[-1]

    with swanlab.eval.Client(**ACCESS) as api:
        assert api.evaluations().total == 2
        selected = api.evaluations(standalone=True)
        assert selected.total == 1 and selected.items[0].eval_id == standalone.eval_id
        saved = api.evaluation(standalone.eval_id)
        assert saved.status == "FINISHED" and saved.run_id is saved.run_name is saved.step is None
        by_run = api.evaluations(run_id="experiment")
        assert by_run.total == 1 and by_run.items[0].eval_id == linked.eval_id
        with pytest.raises(ValueError):
            api.evaluations(run_id="experiment", standalone=True)


@pytest.mark.parametrize("args", [dict(step=0), dict(checkpoint=swanlab.Checkpoint("new", step=0))])
def test_orphan_step_or_new_checkpoint_is_not_a_standalone_evaluation(service, args):
    with swanlab.eval.init(**CONNECTION, **OPTIONS, **args) as ev:
        assert not ev.log_sample({"ok": True}, sample_id="x")
    assert ev.error and not ev.finish() and not service.requests


@pytest.mark.parametrize("override", [dict(runId="unexpected"), dict(step=0), dict(checkpointId="unexpected")])
def test_standalone_ack_must_not_introduce_training_lineage(service, override):
    service.override = override
    ev = swanlab.eval.init(**CONNECTION, **OPTIONS)
    assert ev.error and not ev.finish()
    assert not service.requests["samples"] and not service.requests["status"]


def test_checkpoint_only_requires_resolved_source_and_step(service):
    service.weights["w"] = dict(checkpointId="w", runId="experiment", step=0)
    with swanlab.eval.init(**CONNECTION, **OPTIONS, checkpoint=swanlab.Checkpoint(id="w")) as ev:
        assert ev.run_id == "experiment" and ev.step == 0
        assert ev.log_sample({"ok": True}, sample_id="x")
    assert ev.finish() and not service.requests["w"]
    for missing in ("runId", "step"):
        service.override = {missing: None}
        ev = swanlab.eval.init(**CONNECTION, **OPTIONS, checkpoint=swanlab.Checkpoint(id="w"))
        assert ev.error and not ev.finish()
    assert len(service.requests["status"]) == 1


def test_dynamic_metrics_are_registered_once_in_order_before_publication(service):
    with swanlab.eval.init(**CONNECTION, name="Math · first", dataset=DATA) as ev:
        assert ev.eval_id and ev.dataset_cuid == "data"
        assert not ev.metrics and ev.name == "Math · first"
        assert not ev.log_sample({"bad": float("inf")}, sample_id="0")
        assert not ev.log({"bad": 1, "other": float("nan")})
        assert not service.requests[ev.eval_id]
        service.lose.add(ev.eval_id)
        assert ev.log_sample({"accuracy": True, "loss": 0.6}, sample_id="0", flush=True)
        assert ev.log_sample({"loss": 0.4}, sample_id="1")
        assert ev.log({"f1": 0.88, "accuracy": 0.91}, count=1_000_000)
        assert ev.log({"accuracy": 0.95}, count=1_000_000)
        assert ev.metrics == ("accuracy", "loss", "f1")
        assert not service.requests["aggregate"]
        assert not ev.log({"f1": 0, "new": 1}, count=-1)
        assert ev.log_sample({"accuracy": True}, sample_id="2")
    assert ev.finish() and ev.dropped == 3 and not service.lose
    assert list(ev.summary) == ["accuracy", "loss", "f1"]
    assert ev.summary["accuracy"] == swanlab.eval.Aggregate(0.95, reported=1_000_000)
    assert ev.summary["f1"] == swanlab.eval.Aggregate(0.88, reported=1_000_000)
    assert ev.summary["loss"].value == 0.5 and ev.summary["loss"].reported == 2
    create = service.bodies("evals")[0]
    assert create == dict(name=ev.name, evalId=ev.eval_id, datasetName=DATA.name, datasetPaths=DATA.paths)
    first, retry, second = service.requests[ev.eval_id]
    assert first.body == retry.body and first.url == retry.url
    assert json.loads(first.body) == dict(metrics=["accuracy", "loss"])
    assert json.loads(second.body) == dict(metrics=["f1"])
    assert len(service.requests["status"]) == 1
    with swanlab.eval.Client(**ACCESS) as api:
        record = api.evaluation(ev.eval_id)
        assert record.rule is None and record.metrics == ev.metrics
        assert record.summary() == ev.summary


@pytest.mark.parametrize("limit, expected", [("default", 1000), (0, 0), (2, 2), (None, 1005)])
def test_only_details_are_capped_and_excess_samples_are_streamed(service, limit, expected):
    config: dict[str, Any] = {} if limit == "default" else {"eval": {"max_samples": limit}}
    settings = swanlab.Settings(api_host=HOST, api_key="test-key", **config)
    with swanlab.eval.init(**dict(START, settings=settings, metrics=["ok", "loss"])) as ev:
        for index in range(1005):
            assert ev.log_sample({"ok": index < 3, "loss": index}, sample_id=str(index))
        assert len(ev._ids) == expected
        assert not ev.dropped
    assert ev.finish() and not ev._ids
    assert ev.summary["ok"].value == 3 / 1005
    assert ev.summary["ok"].reported == 1005
    assert ev.summary["loss"].value == 502
    details = [row for body in service.bodies("samples") for row in body["samples"]]
    assert len(details) == 2 * expected
    assert {row["sampleId"] for row in details} == {str(i) for i in range(expected)}


def test_log_by_itself_with_settings_and_global_defaults(service, monkeypatch):
    monkeypatch.setenv("SWANLAB_WORKSPACE", "org")
    monkeypatch.setenv("SWANLAB_API_HOST", HOST)
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    swanlab.merge_settings({"project": {"name": "demo"}, "eval": {"max_samples": 0}})
    with swanlab.eval.init(dataset=DATA) as ev:
        assert ev.log({"b": 0, "a": swanlab.eval.Aggregate(0.1, reported=10)})
        assert not ev.log({"a": 0, "b": float("nan")})
        assert ev.log({"a": 0.9}, count=0)
        assert ev.log_sample({"a": True}, sample_id="0", media={"input": "not-read.png"})
        assert not service.requests["aggregate"]
    assert ev.finish() and list(ev.summary) == ["b", "a"]
    assert ev.summary == {"a": swanlab.eval.Aggregate(0.9, reported=0), "b": swanlab.eval.Aggregate(0)}
    assert not service.requests["samples"] and not service.requests["presign"]
    assert not swanlab.has_run() and not training.exists()


def test_sample_rejections_are_recoverable_and_do_not_corrupt_streaming_means(service):
    with swanlab.eval.init(**dict(START, metrics=["ok", "large"])) as ev:
        values = {"ok": True, "large": sys.float_info.max}
        assert not ev.log_sample(values, sample_id="\0")
        assert not ev.log_sample(values, sample_id="测" * 22)
        assert not ev.log_sample({"undeclared": 1}, sample_id="a")
        assert not ev.log_sample(dict(values, large=float("inf")), sample_id="a")
        assert ev.log_sample(values, sample_id="a", flush=True)
        assert not ev.log_sample(values, sample_id="a")
        assert ev.log_sample(dict(values, ok=False), sample_id="b")
    assert ev.finish() and ev.dropped == 5 and ev.last_warning
    assert ev.summary["ok"].value == 0.5 and ev.summary["ok"].correct == ev.summary["ok"].incorrect == 1
    assert ev.summary["large"].value == sys.float_info.max and ev.summary["large"].unjudged == 2
    assert not ev.log_sample(values, sample_id="c")


def test_empty_or_missing_metric_fails_only_the_evaluation(service):
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as empty:
        assert not empty.log({})
    assert empty.error and not empty.finish()
    with swanlab.eval.init(**dict(START, metrics=["ok", "missing"])) as incomplete:
        assert incomplete.log({"ok": 1})
    assert incomplete.error and not incomplete.finish()
    assert not service.requests["aggregate"]
    assert service.bodies("status") == [dict(status="FAILED")] * 2


def test_metric_registration_failure_never_writes_unregistered_values(service):
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as ev:
        service.offline.add(ev.eval_id)
        assert not ev.log_sample({"ok": True}, sample_id="a", flush=True)
    assert not ev.finish() and ev.error and "private" not in ev.error
    assert not service.requests["samples"] and not service.requests["aggregate"]
    assert service.bodies("status") == [{"status": "FAILED"}]


def test_log_rejects_sample_id_without_overwriting_the_summary(service, eval_warnings):
    with swanlab.eval.init(**START) as evaluation:
        ev: Any = evaluation
        assert ev.log({"ok": 0.75}, count=100)
        assert not ev.log({"ok": False}, sample_id="private-id")
        assert ev.dropped == 1 and ev.last_warning == eval_warnings[-1]
        assert "log_sample()" in ev.last_warning and "private-id" not in ev.last_warning
        assert not service.requests["samples"] and not service.requests["aggregate"]
        assert ev.log_sample({"ok": True}, sample_id="private-id", flush=True)
        assert len(service.requests["samples"]) == 1
    assert ev.finish() and ev.summary == {"ok": swanlab.eval.Aggregate(0.75, reported=100)}


def test_binding_errors_on_running_eval_do_not_interrupt_reporting(service, monkeypatch, eval_warnings):
    failing_console = Mock(side_effect=RuntimeError)
    monkeypatch.setattr(console, "warning", failing_console)
    with swanlab.eval.init(**START) as evaluation:
        ev: Any = evaluation
        assert not ev.log_sample() and not ev.finish(force=True)
        assert ev.dropped == 1 and ev.last_warning
        assert not ev.log() and ev.dropped == 2
        assert ev.log_sample({"ok": True}, sample_id="x")
    assert ev.finish() and ev.dropped == 2
    assert failing_console.call_count == 3


def test_checkpoint_paths_and_step_identity(service):
    weight = swanlab.Checkpoint("model", 1, ["s3://weights/a", "s3://weights/b"])
    with swanlab.eval.init(**START, checkpoint=weight) as ev:
        assert ev.log({"ok": 1})
    assert ev.finish()
    assert service.bodies("evals")[0]["checkpoint"] == dict(name="model", step=1, paths=weight.paths)
    invalid = swanlab.eval.init(**dict(START, step=2), checkpoint=weight)
    assert invalid.error and len(service.requests["evals"]) == 1


@pytest.mark.parametrize("missing_rule", [None, ""])
def test_optional_rule_response(service, missing_rule):
    service.override["scoringRuleRef"] = missing_rule
    with swanlab.eval.init(**CONNECTION, dataset=DATA) as ev:
        assert ev.log({"loss": 1.0}, count=3)
    assert ev.finish() and "scoringRuleRef" not in service.bodies("evals")[0]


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


def test_concurrent_metric_discovery_logging_and_finish(service):
    ev = swanlab.eval.init(**CONNECTION, dataset=DATA)

    def log(index):
        return ev.log_sample({"ok": index % 2 == 0, "loss": index}, sample_id=str(index))

    with ThreadPoolExecutor(max_workers=8) as threads:
        assert all(threads.map(log, range(256)))
        assert all(threads.map(lambda _: ev.finish(), range(16)))
    assert ev.eval_id and service.bodies(ev.eval_id) == [{"metrics": ["ok", "loss"]}]
    assert ev.summary["ok"].value == 0.5 and ev.summary["loss"].value == 127.5
    assert len(service.requests["aggregate"]) == len(service.requests["status"]) == 1
    cells = [cell for body in service.bodies("samples") for cell in body["samples"]]
    assert len(cells) == len({(row["sampleId"], row["metric"]) for row in cells}) == 512


def test_forked_context_cannot_publish_or_finish_the_parent_evaluation(service, monkeypatch):
    ev = swanlab.eval.init(**START)
    with monkeypatch.context() as child:
        child.setattr(fork, "is_forked", lambda pid: True)
        with ev:
            assert not ev.log_sample({"ok": True}, sample_id="child")
            assert not ev.log({"ok": False}) and not ev.finish()
    assert not service.requests["status"] and not service.requests["samples"]
    assert ev.log_sample({"ok": True}, sample_id="parent") and ev.finish()
    assert ev.summary["ok"].reported == 1


def test_exact_mean_handles_cancellation_unequal_denominators_and_missing_scores(service):
    values = [sys.float_info.max, 1.0, 1e-300, 0.125, -sys.float_info.max, -0.125]
    with swanlab.eval.init(**START) as ev:
        for i, number in enumerate(values):
            assert ev.log_sample({"ok": number}, sample_id=str(i))
        assert ev.log_sample({"ok": swanlab.eval.Score(None, judged="failed")}, sample_id="missing")
    assert ev.finish()
    saved = ev.summary["ok"]
    assert saved.value == float(sum(map(Fraction, values)) / len(values))
    assert saved.failed == 1 and saved.reported == 7 and saved.valued == 6


def test_escaped_details_and_compact_scores_share_the_same_batch_limit(service):
    metric = "🌟" * 32
    with swanlab.eval.init(**dict(START, metrics=[metric])) as ev:
        for i in range(100):
            value = 1 if i % 2 else swanlab.eval.Score(1, reason="\x00" * 4096)
            assert ev.log_sample({metric: value}, sample_id="🙂" * 15 + str(i))
    assert ev.finish()
    assert len(service.requests["samples"]) > 1
    assert all(len(req.body) <= 512 * 1024 for req in service.requests["samples"])
    assert sum(len(b["samples"]) for b in service.bodies("samples")) == 100
