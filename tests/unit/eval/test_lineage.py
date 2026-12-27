"""A scoped run directory is the only source for batch config lookups."""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

import swanlab

KEY = "swanlab_lineage_v1"


def setup_data():
    def run(uid):
        return SimpleNamespace(workspace="org", project="demo", experiment_id=uid, project_id="pid", config={})

    first, second = run("alpha"), run("beta")
    model = swanlab.Checkpoint("m", step=2)
    data = swanlab.Dataset("dataset", "one", digest="0" * 64, size=3)
    assert swanlab.link(first, inputs=[data], outputs=[model])
    assert swanlab.link(second, inputs=[model])
    return {r.experiment_id: r.config for r in (first, second)}


class Directory:
    base_url = "https://example.invalid/api"

    def __init__(self):
        self.configs = setup_data()
        self.lookups = []
        self.run_rows = [dict(id=f"run:{k}", type="run", runId=k) for k in self.configs]
        self.weight = dict(id="checkpoint:c", type="checkpoint", checkpointId="c", runId="alpha", name="m", step=2)
        self.version = dict(
            id="dataset-version:v",
            type="dataset_version",
            datasetVersionCuid="v",
            datasetName="dataset",
            datasetCuid="d",
            datasetVersion="one",
            manifestDigest="0" * 64,
            targetSamples=3,
        )
        self.graph = dict(
            projectId="pid",
            evalsTotal=1,
            returnedEvals=1,
            truncated=False,
            nodes=[*self.run_rows, self.weight, dict(id="eval:1", type="eval")],
            edges=[
                dict(type="run_checkpoint", source="run:alpha", target="checkpoint:c"),
                dict(type="checkpoint_eval", source="checkpoint:c", target="eval:1"),
            ],
        )

    def request(self, method, path, **options):
        assert not options["allow_redirects"]
        if path.endswith("/lineage"):
            data = self.graph
        elif path.endswith("/entities"):
            kind = options["params"]["type"]
            rows = self.run_rows if kind == "run" else [self.version]
            data = dict(projectId="pid", type=kind, list=rows, total=len(rows), size=50)
        elif path.endswith("/config/values"):
            assert method == "POST" and options["json"]["keys"] == [KEY]
            self.lookups.append(options["json"]["cuids"])
            data = dict(configs=self.configs)
        elif path.endswith("/datasets/dataset/versions/one"):
            data = self.version
        else:
            raise AssertionError(path)
        return SimpleNamespace(data=data, raw=SimpleNamespace(status_code=200))


def client(service):
    return swanlab.eval.Client(workspace="org", project="demo", client=service)


def test_scan_merges_only_unambiguous_registered_weights():
    service = Directory()
    with client(service) as api:
        graph = api.lineage()
        assert not graph.coverage.complete
        batch = graph.scan_runs()
        assert service.lookups == [["alpha", "beta"]]
        assert batch.checked == 2 and batch.next_page is None and graph.coverage.complete
        assert len(graph.edges) == 4
        assert graph.nodes["checkpoint:c"].evidence == ("server", "sdk")
        assert graph.neighbors("checkpoint:c", role="produce").items[0].evidence == ("server", "sdk")
        assert graph.neighbors("checkpoint:c", role="init").items[0].target.id == "run:beta"
        assert graph.neighbors("checkpoint:c", role="evaluate").items[0].target.id == "eval:1"
        assert graph.neighbors(api.dataset("dataset", "one"), role="train").items[0].target.id == "run:alpha"
        assert not graph.entities("dataset_version").declared_matches


@pytest.mark.parametrize("different", [dict(name="M"), dict(step=1), dict(step=True), dict(runId="beta")])
def test_distinct_weights_are_not_collapsed(different):
    service = Directory()
    service.weight.update(different)
    with client(service) as api:
        graph = api.lineage()
        graph.scan_runs()
        assert not graph.neighbors("checkpoint:c", role="init").items
        assert len([n for n in graph.nodes.values() if n.kind == "checkpoint"]) == 2


def test_missing_and_conflicting_metadata_is_visible():
    service = Directory()
    service.graph["truncated"] = True
    service.version["targetSamples"] = 8
    service.configs["beta"][KEY] = json.dumps({"runId": "foreign"})
    with client(service) as api:
        graph = api.lineage()
        scan = graph.scan_runs()
        assert scan.failed == 1 and graph.states["beta"] == "invalid"
        relations = graph.neighbors(api.dataset("dataset", "one"), role="train")
        assert not relations.items and not relations.complete and graph.conflicts


def test_inconsistent_directory_stops_before_batch_request():
    service = Directory()
    service.run_rows[0]["runId"] = "foreign"
    with client(service) as api:
        graph = api.lineage()
        with pytest.raises(ValueError):
            graph.scan_runs()
    assert not service.lookups
