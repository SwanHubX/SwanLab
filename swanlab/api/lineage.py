"""Project lineage from the evaluation graph and paged training relationships."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, Protocol, overload, runtime_checkable

from swanlab.sdk.internal.eval.resources import Checkpoint, Dataset
from swanlab.sdk.internal.eval.validation import Invalid, check, identifier, integer, paging

from .evaluation import Evaluations, _ProjectEntity
from .typings.evaluation import Coverage, Edge, Neighbors, Node, Page, TrainingPage

if TYPE_CHECKING:
    from .project import Project


@runtime_checkable
class _ProjectReference(Protocol):
    def _lineage_key(self, project_url: str, api_host: str) -> str: ...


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

    def __init__(self, project: Project, catalog: dict, graph: dict, pages: dict[int, dict]):
        parts = (graph, *pages.values())
        rows = {row["id"]: row for part in parts for row in part["nodes"]}
        rows.update(catalog)
        self.nodes = {key: Node(key, row["type"], row, project._focus(key)) for key, row in rows.items()}
        self.edges: list[Edge] = []
        self.adjacent: dict[str, list[Edge]] = {}
        unique = {edge["id"]: edge for part in parts for edge in part["edges"]}
        for row in unique.values():
            edge = Edge(self.nodes[row["source"]], self.nodes[row["target"]], _EDGE_ROLES[row["type"]])
            self.edges.append(edge)
            self.adjacent.setdefault(edge.source.id, []).append(edge)
            if edge.target.id != edge.source.id:
                self.adjacent.setdefault(edge.target.id, []).append(edge)


class ProjectLineage(_ProjectEntity):
    """A bounded evaluation graph. Fetch training relationships explicitly with load_training()."""

    def __init__(self, project: Project, limit: int):
        check(1 <= integer(limit) <= 500, "Lineage limit must be between 1 and 500.")
        super().__init__(project, "lineage", params={"limit": limit})
        self._catalog: dict[str, dict] = {}
        self._pages: dict[int, dict] = {}
        self._index: _Index | None = None
        self._size = 0
        self._total: int | None = None
        self._primary_ids: set[str] = set()
        self._initial_checkpoints: dict[str, str] = {}
        self._next_page = 1

    def _validate(self, data: dict) -> None:
        identifier(data["projectId"])
        check(isinstance(data["nodes"], list) and isinstance(data["edges"], list), "Invalid lineage graph.")

    @property
    def project_id(self) -> str:
        return identifier(self._ensure_data()["projectId"])

    @property
    def coverage(self) -> Coverage:
        loaded = len(self._primary_ids)
        graph = self._ensure_data()
        complete = loaded == self._total and not graph["truncated"]
        return Coverage(graph["returnedEvals"], graph["evalsTotal"], loaded, self._total, complete)

    @property
    def _view(self) -> _Index:
        if self._index is None:
            self._index = _Index(self._project, self._catalog, self._ensure_data(), self._pages)
        return self._index

    @property
    def nodes(self) -> dict[str, Node]:
        return self._view.nodes.copy()

    @property
    def edges(self) -> list[Edge]:
        return self._view.edges.copy()

    @overload
    def entities(
        self, kind: Literal["eval"], q: str | None = None, *, page: int = 1, size: int = 20
    ) -> Evaluations: ...

    @overload
    def entities(
        self, kind: Literal["dataset", "checkpoint", "run"], q: str | None = None, *, page: int = 1, size: int = 20
    ) -> Page[Node]: ...

    def entities(self, kind: str, q: str | None = None, *, page: int = 1, size: int = 20) -> Page[Node] | Evaluations:
        if kind == "eval":
            return self._project.evals(q=q, page=page, size=size)
        check(kind in ("run", "dataset", "checkpoint"), "Unknown lineage entity type.")
        self._ensure_data()
        data = self._project._read_resource("lineage/entities", type=kind, q=q, **paging(page, size))
        check(data["projectId"] == self.project_id and data["type"] == kind, "Lineage directory mismatch.")
        check(all(item["type"] == kind for item in data["list"]), "Incorrect directory entry.")
        items = [Node(item["id"], kind, item, self._project._focus(item["id"])) for item in data["list"]]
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
        query = paging(page, size, any_size=True)
        self._ensure_data()
        data = self._project._read_resource("lineage/training", **query)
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
        check(direction in ("in", "out", "both"), "Invalid direction.")
        if isinstance(obj, Dataset):
            check(obj.id and not obj.error, "Provide a registered dataset ID.")
            key = f"dataset:{obj.id}"
        elif isinstance(obj, Checkpoint):
            check(obj.id and not obj.error, "Provide a registered checkpoint ID.")
            key = f"checkpoint:{obj.id}"
            owner = obj._owner
            if owner:
                check(
                    owner.host in (None, self._project._api_origin)
                    and owner.project_id == self.project_id
                    and f"{owner.workspace}/{owner.project}" == self._project._path,
                    "Project mismatch.",
                )
                node = self._view.nodes.get(key)
                check(node is None or node.data.get("runId") == owner.run_id, "Checkpoint owner mismatch.")
        elif isinstance(obj, _ProjectReference):
            key = obj._lineage_key(self._project._resource_url, self._project._api_origin)
        else:
            key = obj if isinstance(obj, str) else obj.id
        matches = [
            e
            for e in self._view.adjacent.get(key, ())
            if role in (None, e.role)
            and ((direction != "in" and e.source.id == key) or (direction != "out" and e.target.id == key))
        ]
        return Neighbors(matches, self.coverage)
