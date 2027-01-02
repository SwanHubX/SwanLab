"""Public read paths use one Api client and never change a reporting session."""

from __future__ import annotations

from urllib.parse import parse_qs, quote, urlsplit

import pytest

import swanlab
from swanlab.exceptions import ApiError

from ._service import ACCESS, DATA, HOST, START


def test_public_eval_and_project_queries_share_authenticated_session(service, monkeypatch):
    slug = " 数学 + validation "
    with swanlab.eval.init(**START, id=slug) as ev:
        assert ev.log_sample({"ok": True}, sample_id="q")
    assert ev.eval_id
    service.requests.clear()
    monkeypatch.setenv("SWANLAB_API_HOST", HOST)
    monkeypatch.setenv("SWANLAB_WEB_HOST", "https://web.example.invalid")
    monkeypatch.setenv("SWANLAB_API_KEY", "test-key")
    api = swanlab.Api()
    assert not hasattr(swanlab.eval, "Client")
    record = api.eval(f"org/demo/{slug}")
    project = api.project("org/demo")
    assert record._ctx is project._ctx is api._ctx
    assert list(service.requests) == ["api_key"]
    assert record.wrapper().ok and record.json()["slug"] == slug
    assert record.eval_id == project.eval(ev.eval_id).eval_id == ev.eval_id
    assert record.url == f"https://web.example.invalid/@org/demo/evals/{ev.eval_id}"
    assert record.summary()["ok"].value == 1
    assert record.sample("q", metric="ok").value == 1
    assert record.samples(metric="ok", size=1).items[0].sample_id == "q"
    assert project.dataset("data").paths == api.dataset("org/demo/data").paths == DATA.paths
    assert "demo" not in service.requests
    assert len(service.requests[quote(slug, safe="")]) == 1
    assert len(service.requests["api_key"]) == 1
    assert project.project_id == "project"
    for endpoint, requests in service.requests.items():
        if endpoint != "api_key":
            assert all(req.method == "GET" and req.headers["cookie"] == "sid=independent-1" for req in requests)


def test_list_loads_only_requested_pages_and_reuses_rows(service):
    with swanlab.eval.init(**START) as ev:
        assert ev.log({"ok": 1})
    row = service.rows[ev.eval_id]
    service.rows = {f"{i:032x}": dict(row, evalId=f"{i:032x}") for i in range(21)}
    service.requests.clear()
    api = swanlab.Api(**ACCESS)
    page = api.evals(
        "org/demo", run_id="experiment", status="FINISHED", rule="check@v1", q="代码", size=10, page=2, all=True
    )
    assert not service.requests["evals"]
    assert page.total == 21 and len(page.items) == 10 and page.next_page == 3
    assert [record.eval_id for record in page] == list(service.rows)[10:]
    assert set(service.requests) == {"api_key", "evals"}
    assert len(service.requests["evals"]) == 2
    for n, req in enumerate(service.requests["evals"], start=2):
        assert parse_qs(urlsplit(req.url).query) == dict(
            scope=["run"],
            runId=["experiment"],
            status=["FINISHED"],
            scoringRuleRef=["check@v1"],
            q=["代码"],
            size=["10"],
            page=[str(n)],
        )
    assert len(list(api.evals("org/demo", size=10))) == 10
    for fetch_all, count in [(False, 10), (True, 21)]:
        result = api.evals("org/demo", size=10, all=fetch_all)
        response = result.wrapper()
        assert response.ok and response.data is result
        requests = len(service.requests["evals"])
        assert [item.eval_id for item in response.data] == list(service.rows)[:count]
        assert len(response.json()["data"]["list"]) == count
        assert len(service.requests["evals"]) == requests


def test_public_checkpoint_and_graph_use_project_identity_and_references(service):
    with swanlab.eval.init(**dict(START, checkpoint=swanlab.Checkpoint("test", step=1))) as ev:
        assert ev.log({"ok": 1})
    service.requests.clear()
    api = swanlab.Api(host=HOST + ":443", api_key="test-key")
    project = api.project("org/demo")
    weight = api.checkpoint("org/demo/w")
    assert weight.run_id == "experiment" and weight.step == 1
    assert weight.ref.run_id == "experiment" and weight.ref.id == "w"
    assert len(service.requests["demo"]) == 1
    graph = api.lineage("org/demo", limit=1)
    assert graph.coverage.returned_evals == 1
    assert not graph.neighbors(ev).items and not graph.neighbors(weight.ref).items
    assert graph.entities("eval").items[0].eval_id == ev.eval_id
    assert len(service.requests["api_key"]) == 1
    with swanlab.eval.init(
        checkpoint=weight.ref, dataset=project.dataset("data").ref, settings=START["settings"]
    ) as replay:
        assert replay.checkpoint_id == "w" and replay.dataset_cuid == "data"
        assert replay.log({"ok": 0})
    assert replay.finish() and ev.id and project.eval(ev.id).status == "FINISHED"
    assert len(service.requests["api_key"]) == 2


@pytest.mark.parametrize(
    ("method", "path"),
    [
        ("eval", "org/project"),
        ("eval", "org/project/../bad"),
        ("eval", "org/demo/  "),
        ("eval", " org/demo/id"),
        ("eval", "org/demo/name%20"),
        ("evals", "org"),
        ("checkpoint", "org/demo/bad?"),
        ("dataset", "org/demo/"),
        ("lineage", "org//project"),
    ],
)
def test_invalid_paths_fail_before_resource_requests(service, method, path):
    api = swanlab.Api(**ACCESS)
    with pytest.raises(ValueError):
        getattr(api, method)(path)
    assert list(service.requests) == ["api_key"]


def test_public_eval_distinguishes_unreported_metrics_and_failed_requests(service):
    api = swanlab.Api(**ACCESS)
    missing = api.eval("org/demo/absent")
    response = missing.wrapper()
    assert not response.ok and "404" in response.errmsg
    with pytest.raises(ApiError):
        missing.summary()
    assert not service.requests["summary"]
    assert list(api.evals("org/demo")) == []
    with swanlab.eval.init(**START, id="open") as ev:
        assert api.eval("org/demo/open").summary() == {}
        assert ev.log({"ok": 1})
    assert ev.finish()
    assert api.eval("org/demo/open").summary() == ev.summary
