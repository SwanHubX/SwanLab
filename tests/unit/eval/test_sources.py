"""Standalone evaluations and their dataset, training and checkpoint associations."""

from __future__ import annotations

import json
from types import SimpleNamespace
from urllib.parse import quote

import pytest

import swanlab
from swanlab.exceptions import ApiError
from swanlab.sdk.internal import runtime_client as training

from ._service import ACCESS, CONFIG, CONNECTION, DATA, HOST, OPTIONS, PROJECT, START, response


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
