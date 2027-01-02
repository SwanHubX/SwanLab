"""Training resources are registered and paged independently of evaluations."""

from __future__ import annotations

from types import SimpleNamespace
from typing import get_type_hints
from unittest.mock import Mock

import pytest

import swanlab
from swanlab import sdk
from swanlab.sdk.internal.core_python import client as training


def edge(kind, source, target):
    return dict(id=f"{kind}:{source}->{target}", type=kind, source=source, target=target)


def run(uid):
    return SimpleNamespace(workspace="org", project="demo", experiment_id=uid, project_id="pid", config={"lr": 0.1})


class Directory:
    base_url = "https://example.invalid/api"

    def __init__(self):
        self.writes = []
        self.ack = {}
        self.graph = dict(projectId="pid", evalsTotal=0, returnedEvals=0, truncated=False, nodes=[], edges=[])
        self.source = dict(id="run:alpha", type="run", runId="alpha")
        self.child = dict(id="run:beta", type="run", runId="beta")
        self.weight = dict(id="checkpoint:c", type="checkpoint", checkpointId="c", runId="alpha", name="m", step=2)
        self.dataset = dict(
            id="dataset:d",
            type="dataset",
            datasetName="dataset",
            datasetCuid="d",
            paths=["hf://datasets/demo"],
            targetSamples=3,
        )
        self.produces = edge("run_checkpoint", "run:alpha", "checkpoint:c")
        self.pages = [
            (
                [self.source, self.weight, self.child],
                [edge("checkpoint_run", "checkpoint:c", "run:beta"), self.produces],
            ),
            ([self.source, self.weight], [self.produces]),
            (
                [self.source, self.dataset],
                [
                    edge("dataset_run", "dataset:d", "run:alpha"),
                ],
            ),
        ]
        self.page_override = {}

    def request(self, method, path, **options):
        assert not options["allow_redirects"] and not options["log_error"]
        if method == "PATCH":
            body = options["json"]
            uid = path.split("/")[-2]
            assert path == f"/projects/org/demo/runs/{uid}/lineage"
            self.writes.append((uid, body))
            ids = {"datasetCuid": "d"} if body["action"] == "linkDataset" else {"checkpointId": "c"}
            data = dict(action=body["action"], runId=uid, **ids)
            data.update(self.ack)
        elif method != "GET":
            raise AssertionError(method)
        elif path == "/project/org/demo":
            data = {"cuid": "pid"}
        elif path == "/projects/org/demo/lineage":
            data = self.graph
        elif path == "/projects/org/demo/lineage/training":
            page, size = options["params"]["page"], options["params"]["size"]
            nodes, edges, primary = [], [], []
            for n, e in self.pages[(page - 1) * size : page * size]:
                nodes.extend(n)
                edges.extend(e)
                primary.append(e[0]["id"])
            total = len(self.pages)
            data = dict(
                projectId="pid",
                runId=None,
                page=page,
                size=size,
                total=total,
                pages=(total + size - 1) // size,
                nodes=nodes,
                edges=edges,
                primaryEdgeIds=primary,
            )
            data.update(self.page_override)
        elif path == "/projects/org/demo/lineage/entities":
            data = dict(projectId="pid", type="dataset", list=[self.dataset], total=1, size=20)
        elif path == "/projects/org/demo/datasets/d":
            data = self.dataset
        else:
            raise AssertionError(path)
        return SimpleNamespace(data=data, raw=SimpleNamespace(status_code=200))


@pytest.fixture
def service(monkeypatch):
    service = Directory()
    monkeypatch.setattr(training, "_default_client", service)
    return service


def client():
    return swanlab.eval.Client(workspace="org", project="demo")


def test_training_without_evaluations_and_idempotent_repeat(service, tmp_path):
    first, second = run("alpha"), run("beta")
    data = swanlab.Dataset("dataset", "hf://datasets/demo", size=3)
    weight = swanlab.Checkpoint("m", step=2, path="weights/model.bin")
    for _ in range(2):
        assert swanlab.link(first, inputs=[data], outputs=[weight])
        assert weight.id == "c" and weight.run_id == "alpha"
        assert swanlab.link(second, inputs=[weight])
    assert (
        service.writes
        == [
            (
                "alpha",
                dict(
                    action="linkDataset",
                    dataset=dict(
                        datasetName="dataset",
                        paths=["hf://datasets/demo"],
                        targetSamples=3,
                    ),
                ),
            ),
            ("alpha", dict(action="registerCheckpoint", step=2, name="m", paths=["weights/model.bin"])),
            ("beta", dict(action="setInitialCheckpoint", checkpointId="c", expectedCheckpointId=None)),
        ]
        * 2
    )
    assert not swanlab.link(first, inputs=[weight])
    assert not swanlab.link(second, outputs=[weight])
    assert first.config == second.config == {"lr": 0.1} and not list(tmp_path.iterdir())

    with client() as api:
        graph = api.lineage()
        assert not graph.nodes and not graph.coverage.complete
        page = graph.load_training(size=1)
        assert page.total == 3 and page.loaded == 1 and page.next_page == 2
        assert graph.load_training(size=1) == page
        while page.next_page:
            page = graph.load_training(page=page.next_page, size=1)
        assert page.loaded == 3 and graph.coverage.complete and not graph.coverage.evals_total
        assert len(graph.edges) == 3 and len(graph.nodes) == 4
        assert graph.neighbors("run:beta", role="init").items[0].source.id == "checkpoint:c"
        assert not graph.neighbors("run:beta", role="produce").items
        assert graph.neighbors("run:alpha", role="produce").items[0].target.id == "checkpoint:c"
        assert graph.neighbors(api.dataset("d"), role="train").items[0].target.id == "run:alpha"
        assert graph.entities("dataset").items[0].id == "dataset:d"


def test_registered_inputs_use_server_ids(service):
    assert swanlab.link(run("beta"), inputs=[swanlab.Dataset(id="d"), swanlab.Checkpoint(id="c")])
    assert swanlab.link(run("beta"), inputs=[swanlab.Dataset("dataset", size=7)])
    assert service.writes == [
        ("beta", dict(action="linkDataset", datasetCuid="d")),
        ("beta", dict(action="setInitialCheckpoint", checkpointId="c", expectedCheckpointId=None)),
        ("beta", dict(action="linkDataset", dataset=dict(datasetName="dataset", targetSamples=7))),
    ]


@pytest.mark.parametrize("ack", [dict(action="wrong"), dict(runId="wrong"), dict(checkpointId=None)])
def test_bad_ack_does_not_bind_checkpoint(service, ack):
    weight = swanlab.Checkpoint("m", step=2)
    service.ack = ack
    assert not swanlab.link(run("alpha"), outputs=[weight])
    assert weight.id is None and weight.run_id is None
    service.ack = {}
    assert swanlab.link(run("alpha"), outputs=[weight]) and weight.id == "c"
    service.ack = dict(checkpointId="other")
    assert not swanlab.link(run("alpha"), outputs=[weight]) and weight.id == "c"


def test_training_and_evaluation_graph_share_checkpoint_and_producer(service):
    service.graph.update(
        evalsTotal=2,
        returnedEvals=1,
        truncated=True,
        nodes=[service.source, service.weight, dict(id="eval:e", type="eval")],
        edges=[service.produces, edge("checkpoint_eval", "checkpoint:c", "eval:e")],
    )
    with client() as api:
        graph = api.lineage()
        assert graph.load_training().loaded == 3 and len(graph.edges) == 4
        assert not graph.coverage.complete
        assert graph.neighbors("checkpoint:c", role="evaluate").items[0].target.id == "eval:e"
        assert graph.load_training(size=2).loaded == 2
        assert graph.load_training(page=2, size=2).loaded == 3
        service.pages.clear()
        assert graph.load_training().total == 0
        assert len(graph.edges) == 2 and not graph.neighbors("run:alpha", role="train").items


@pytest.mark.parametrize("override", [dict(projectId="other"), dict(runId="alpha"), dict(page=2), dict(nodes=[])])
def test_invalid_training_page_is_not_merged(service, override):
    service.page_override = override
    with client() as api:
        graph = api.lineage()
        with pytest.raises(ValueError):
            graph.load_training()
        assert not graph.edges and not graph.coverage.complete


def test_graph_matches_evaluation_by_internal_id_even_when_a_custom_id_is_present(service):
    ev = swanlab.eval.Evaluation()
    ev.eval_id, ev.slug = "a" * 32, "val"
    key = f"eval:{ev.eval_id}"
    service.graph.update(
        nodes=[service.dataset, dict(id=key, type="eval", slug=ev.slug)],
        edges=[edge("dataset_eval", "dataset:d", key)],
    )
    with client() as api:
        ev.url = f"{api.url}/evals/{ev.eval_id}"
        graph = api.lineage()
        assert graph.neighbors(ev).items[0].target.id == key
        ev.url = "https://other.invalid/"
        with pytest.raises(ValueError, match="Project mismatch"):
            graph.neighbors(ev)


def test_graph_distinguishes_standalone_and_run_only_evaluations(service):
    service.graph.update(
        evalsTotal=2,
        returnedEvals=2,
        nodes=[
            service.source,
            service.dataset,
            dict(id="eval:e", type="eval", runId=None, step=None),
            dict(id="eval:r", type="eval", runId="alpha", step=None),
        ],
        edges=[
            edge("dataset_eval", "dataset:d", "eval:e"),
            edge("dataset_eval", "dataset:d", "eval:r"),
            edge("run_eval", "run:alpha", "eval:r"),
        ],
    )
    with client() as api:
        graph = api.lineage()
        assert not graph.neighbors("eval:e", role="evaluate").items
        assert graph.neighbors("eval:e", role="test").items[0].source.id == "dataset:d"
        assert graph.neighbors("eval:r", role="evaluate").items[0].source.id == "run:alpha"


def test_page_total_change_returns_the_first_missing_page(service):
    with client() as api:
        graph = api.lineage()
        assert graph.load_training(size=1).next_page == 2
        service.pages.pop(0)
        changed = graph.load_training(page=2, size=1)
        assert changed.loaded == 1 and changed.next_page == 1 and not graph.coverage.complete
        last = graph.load_training(page=changed.next_page, size=1)
        assert last.next_page is None and last.loaded == 2 and graph.coverage.complete
        assert not graph.neighbors("run:beta").items


def test_same_total_cannot_hide_overlapping_primary_relationships(service):
    with client() as api:
        graph = api.lineage()
        graph.load_training(size=1)
        graph.load_training(page=2, size=1)
        service.pages[2] = service.pages[1]
        with pytest.raises(ValueError, match="overlap"):
            graph.load_training(page=3, size=1)
        assert graph.coverage.loaded_training == 0 and not graph.coverage.complete and not graph.edges


def test_reloaded_page_with_new_ids_invalidates_previous_pages(service):
    with client() as api:
        graph = api.lineage()
        assert graph.load_training(size=1).loaded == 1
        assert graph.load_training(page=2, size=1).loaded == 2
        service.pages.reverse()
        page = graph.load_training(page=1, size=1)
        assert page.loaded == 1 and page.next_page == 2 and not graph.coverage.complete


def test_changed_initial_checkpoint_cannot_mix_pages_with_the_same_total(service):
    newer = dict(service.weight, id="checkpoint:x", checkpointId="x", step=3)
    produced = edge("run_checkpoint", "run:alpha", "checkpoint:x")
    service.pages.insert(2, ([service.source, newer], [produced]))
    with client() as api:
        graph = api.lineage()
        assert graph.load_training(size=1).total == 4
        # The dataset moves to a newer run while beta switches to another initial checkpoint.
        gamma = dict(id="run:gamma", type="run", runId="gamma")
        service.pages.pop()
        service.pages[0] = (
            [service.source, newer, service.child],
            [edge("checkpoint_run", newer["id"], "run:beta"), produced],
        )
        service.pages.insert(
            0,
            (
                [gamma, service.dataset],
                [
                    edge("dataset_run", "dataset:d", "run:gamma"),
                ],
            ),
        )
        with pytest.raises(ValueError, match="initial checkpoint"):
            graph.load_training(page=2, size=1)
        assert graph.coverage.loaded_training == 0 and not graph.coverage.complete
        assert not graph.neighbors("run:beta", role="init").items
        for page in range(1, 5):
            graph.load_training(page=page, size=1)
        assert graph.coverage.complete
        assert [e.source.id for e in graph.neighbors("run:beta", role="init").items] == ["checkpoint:x"]


def test_neighbors_accepts_linked_checkpoint_and_registered_id(service):
    weight = swanlab.Checkpoint("m", step=2)
    assert swanlab.link(run("alpha"), outputs=[weight])
    with client() as api:
        graph = api.lineage()
        graph.load_training()
        assert graph.neighbors(weight).items == graph.neighbors("checkpoint:c").items
        assert graph.neighbors(weight, role="produce").items[0].source.id == "run:alpha"
        assert graph.neighbors(swanlab.Checkpoint(id="c"), role="init").items[0].target.id == "run:beta"
        with pytest.raises(ValueError, match="registered checkpoint"):
            graph.neighbors(swanlab.Checkpoint("unregistered", step=4))


def test_neighbors_checks_checkpoint_project_and_producer(service):
    weight = swanlab.Checkpoint("m", step=2)
    assert swanlab.link(run("alpha"), outputs=[weight])
    with client() as api:
        service.graph["projectId"] = "other"
        with pytest.raises(ValueError, match="Project mismatch"):
            api.lineage().neighbors(weight)
        service.graph["projectId"] = "pid"
        service.weight["runId"] = "other"
        graph = api.lineage()
        graph.load_training()
        with pytest.raises(ValueError, match="owner"):
            graph.neighbors(weight)
    service.base_url = "https://other.invalid/api"
    with client() as api, pytest.raises(ValueError, match="Project mismatch"):
        api.lineage().neighbors(weight)


def test_path_updates_distinguish_omitted_and_empty(service):
    owner = run("alpha")
    for paths in (["s3://bucket/model", "weights/copy"], None, []):
        data = swanlab.Dataset("train", path=paths)
        model = swanlab.Checkpoint("main", step=2, path=paths)
        assert swanlab.link(owner, inputs=[data], outputs=[model])
        expected = {} if paths is None else dict(paths=paths)
        assert model.id == "c"
        assert service.writes[-2][1]["dataset"] == dict(datasetName="train", **expected)
        assert service.writes[-1][1] == dict(action="registerCheckpoint", step=2, name="main", **expected)
    with client() as api:
        graph = api.lineage()
        graph.load_training()
        saved = api.dataset("d")
        assert saved.paths == ["hf://datasets/demo"]
        assert saved.ref.id == "d" and graph.neighbors(saved.ref).items == graph.neighbors(saved).items


def test_lineage_uses_the_same_public_link_and_runtime_annotations(service):
    assert sdk.lineage.link is sdk.link is swanlab.link
    with client() as api:
        assert get_type_hints(api.lineage)["return"] is type(api.lineage())


def test_neighbor_index_reuses_nodes_and_refreshes_resource_metadata(service, monkeypatch):
    with client() as api:
        graph = api.lineage()
        graph.load_training()
        focus = Mock(wraps=api._focus)
        monkeypatch.setattr(api, "_focus", focus)
        assert graph.neighbors("dataset:d").items
        first = focus.call_count
        graph.nodes.clear()
        graph.edges.clear()
        assert graph.neighbors("run:alpha", direction="in").items[0].source.id == "dataset:d"
        assert graph.neighbors("run:alpha", direction="out").items[0].target.id == "checkpoint:c"
        assert focus.call_count == first == len(graph.nodes)

        service.dataset = dict(service.dataset, paths=["hf://new"])
        assert graph.entities("dataset").items[0].data["paths"] == ["hf://new"]
        assert graph.nodes["dataset:d"].data["paths"] == ["hf://new"]
        assert graph.neighbors("dataset:d").items[0].source.data["paths"] == ["hf://new"]
        service.pages[-1][0][1] = dict(service.dataset, paths=[])
        graph.load_training()
        assert graph.nodes["dataset:d"].data["paths"] == []
        assert graph.neighbors("dataset:d").items[0].source.data["paths"] == []
