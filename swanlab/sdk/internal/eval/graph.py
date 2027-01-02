"""Project lineage from the evaluation graph and paged training relationships."""

from __future__ import annotations

from typing import TYPE_CHECKING

from swanlab.sdk.typings.eval import Coverage, Edge, Neighbors, Node, Page, TrainingPage

from .resources import Checkpoint, Dataset
from .validation import Invalid, check, identifier, integer, paging

if TYPE_CHECKING:
    from .client import Client

_EDGE_ROLES = dict(
    dataset_run="train",
    checkpoint_run="init",
    run_checkpoint="produce",
    run_run_step="produce",
    checkpoint_eval="evaluate",
    run_eval="evaluate",
    run_step_eval="evaluate",
    dataset_eval="test",
)


class _Index:
    """Build the adjacency list once per snapshot, including auxiliary producers only once."""

    def __init__(self, api: Client, catalog: dict, graph: dict, pages: dict[int, dict]):
        parts = (graph, *pages.values())
        rows = {row["id"]: row for part in parts for row in part["nodes"]}
        rows.update(catalog)
        self.nodes = {key: Node(key, row["type"], row, api._focus(key)) for key, row in rows.items()}
        self.edges: list[Edge] = []
        self.adjacent: dict[str, list[Edge]] = {}
        unique = {edge["id"]: edge for part in parts for edge in part["edges"]}
        for row in unique.values():
            edge = Edge(self.nodes[row["source"]], self.nodes[row["target"]], _EDGE_ROLES[row["type"]])
            self.edges.append(edge)
            self.adjacent.setdefault(edge.source.id, []).append(edge)
            if edge.target.id != edge.source.id:
                self.adjacent.setdefault(edge.target.id, []).append(edge)


class ProjectLineage:
    """A bounded evaluation graph. Fetch training relationships explicitly with load_training()."""

    def __init__(self, api: Client, limit: int):
        check(1 <= integer(limit) <= 500, "Lineage limit must be between 1 and 500.")
        self._api = api
        self._graph = api._get("lineage", limit=limit)
        self.project_id = identifier(self._graph["projectId"])
        self._catalog: dict[str, dict] = {}
        self._pages: dict[int, dict] = {}
        self._index: _Index | None = None
        self._size = 0
        self._total: int | None = None
        self._primary_ids: set[str] = set()
        self._initial_checkpoints: dict[str, str] = {}
        self._next_page = 1

    @property
    def coverage(self) -> Coverage:
        loaded = len(self._primary_ids)
        complete = loaded == self._total and not self._graph["truncated"]
        return Coverage(self._graph["returnedEvals"], self._graph["evalsTotal"], loaded, self._total, complete)

    @property
    def _view(self) -> _Index:
        if self._index is None:
            self._index = _Index(self._api, self._catalog, self._graph, self._pages)
        return self._index

    @property
    def nodes(self) -> dict[str, Node]:
        return self._view.nodes.copy()

    @property
    def edges(self) -> list[Edge]:
        return self._view.edges.copy()

    def entities(self, kind, q=None, *, page=1, size=20) -> Page:
        if kind == "eval":
            return self._api.evaluations(q=q, page=page, size=size)
        check(kind in ("run", "dataset", "checkpoint"), "Unknown lineage entity type.")
        data = self._api._get("lineage/entities", type=kind, q=q, **paging(page, size))
        check(data["projectId"] == self.project_id and data["type"] == kind, "Lineage directory mismatch.")
        check(all(item["type"] == kind for item in data["list"]), "Incorrect directory entry.")
        items = [Node(item["id"], kind, item, self._api._focus(item["id"])) for item in data["list"]]
        self._catalog.update((node.id, node.data) for node in items)
        self._index = None
        return Page(items, data["total"], page, data["size"])

    def _reset_training(self):
        self._index = None
        self._pages.clear()
        self._primary_ids.clear()
        self._initial_checkpoints.clear()
        self._next_page = 1

    def load_training(self, *, page=1, size=20) -> TrainingPage:
        """Fetch one page of training relationships. Auxiliary edges do not count towards coverage."""
        data = self._api._get("lineage/training", **paging(page, size, any_size=True))
        total = integer(data["total"])
        check(
            data["projectId"] == self.project_id
            and data["runId"] is None
            and data["page"] == page
            and data["size"] == size
            and data["pages"] == (total + size - 1) // size,
            "Training lineage page mismatch.",
        )
        count = min(size, max(0, total - (page - 1) * size))
        ids = {row["id"] for row in data["nodes"]}
        primary = set(data["primaryEdgeIds"])
        check(
            len(primary) == len(data["primaryEdgeIds"]) == count
            and primary
            <= {
                edge["id"]
                for edge in data["edges"]
                if edge["type"] in ("dataset_run", "checkpoint_run", "run_checkpoint")
            }
            and all(
                edge["id"] and edge["source"] in ids and edge["target"] in ids and edge["type"] in _EDGE_ROLES
                for edge in data["edges"]
            ),
            "Incomplete training lineage page.",
        )
        if self._size != size or self._total != total:
            self._reset_training()
            self._size, self._total = size, total
        if page in self._pages and primary != set(self._pages[page]["primaryEdgeIds"]):
            self._reset_training()
        if page not in self._pages and not self._primary_ids.isdisjoint(primary):
            # Relations may move between pages without changing the total.
            self._reset_training()
            raise Invalid("Training pages overlap. Reload training relationships from page 1.")
        for edge in data["edges"]:
            if edge["type"] == "checkpoint_run":
                source = self._initial_checkpoints.setdefault(edge["target"], edge["source"])
                if source != edge["source"]:
                    self._reset_training()
                    raise Invalid("Conflicting initial checkpoints. Reload training relationships from page 1.")
        # A refreshed page may carry newer metadata than the directory or
        # another page that also references this producer.
        self._pages.pop(page, None)
        self._pages[page] = data
        for row in data["nodes"]:
            if row["id"] in self._catalog:
                self._catalog[row["id"]] = row
        self._index = None
        self._primary_ids.update(primary)
        while self._next_page in self._pages:
            self._next_page += 1
        return TrainingPage(
            len(self._primary_ids), total, self._next_page if self._next_page <= data["pages"] else None
        )

    def neighbors(self, obj, *, direction="both", role=None) -> Neighbors:
        from .client import EvaluationRecord, ProjectCheckpoint, ProjectDataset
        from .evaluation import Evaluation

        check(direction in ("in", "out", "both"), "Invalid direction.")
        if isinstance(obj, (ProjectDataset, ProjectCheckpoint, EvaluationRecord)):
            check(obj._api.url == self._api.url and obj._api.ctx.host == self._api.ctx.host, "Project mismatch.")
        if isinstance(obj, Evaluation):
            check(obj.eval_id and obj.url == f"{self._api.url}/evals/{obj.eval_id}", "Project mismatch.")
            key = f"eval:{obj.eval_id}"
        elif isinstance(obj, Dataset):
            check(obj.id and not obj.error, "Provide a registered dataset ID.")
            key = f"dataset:{obj.id}"
        elif isinstance(obj, Checkpoint):
            check(obj.id and not obj.error, "Provide a registered checkpoint ID.")
            key = f"checkpoint:{obj.id}"
            owner = obj._owner
            if owner:
                check(
                    owner.host in (None, self._api.ctx.host)
                    and owner.project_id == self.project_id
                    and owner.workspace == self._api.workspace
                    and owner.project == self._api.project,
                    "Project mismatch.",
                )
                node = self._view.nodes.get(key)
                check(node is None or node.data.get("runId") == owner.run_id, "Checkpoint owner mismatch.")
        else:
            key = obj if isinstance(obj, str) else obj.id
        matches = [
            e
            for e in self._view.adjacent.get(key, ())
            if role in (None, e.role)
            and ((direction != "in" and e.source.id == key) or (direction != "out" and e.target.id == key))
        ]
        return Neighbors(matches, self.coverage)
