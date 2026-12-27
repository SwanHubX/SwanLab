"""Merge registered relationships with an explicitly paged scan of run configs."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field, replace

from requests import RequestException

from .._resources import check, identifier, integer
from ..eval._client import Client, DatasetVersion, Page, ProjectCheckpoint, paging
from . import LINEAGE_KEY, decode

_EDGE_ROLES = dict(
    run_checkpoint="produce",
    run_run_step="produce",
    checkpoint_eval="evaluate",
    run_step_eval="evaluate",
    dataset_version="version",
    dataset_version_eval="test",
)


@dataclass(frozen=True)
class Node:
    id: str
    kind: str
    data: dict = field(repr=False)
    lineage_url: str
    evidence: tuple[str, ...] = ("server",)

    @property
    def name(self):
        return self.data.get("name") or self.data.get("datasetName") or self.data.get("runName") or self.id


@dataclass(frozen=True)
class Edge:
    source: Node
    target: Node
    role: str
    evidence: tuple[str, ...]


@dataclass(frozen=True)
class Coverage:
    returned_evals: int
    evals_total: int
    checked: int
    total: int | None
    failed: int
    complete: bool


@dataclass(frozen=True)
class Scan:
    checked: int
    total: int
    failed: int
    next_page: int | None


@dataclass(frozen=True)
class Entities:
    registered_page: Page
    declared_matches: list[Node]


@dataclass(frozen=True)
class Neighbors:
    items: list[Edge]
    coverage: Coverage

    @property
    def complete(self):
        return self.coverage.complete


class ProjectLineage:
    """A bounded view. Fetch additional declaration pages explicitly with scan_runs()."""

    def __init__(self, api: Client, limit: int, include_declared: bool):
        check(1 <= integer(limit) <= 500, "Lineage limit must be between 1 and 500.")
        self._api = api
        self._include = include_declared
        self._graph = api._get("lineage", limit=limit)
        self.project_id = identifier(self._graph["projectId"])
        self._catalog = {row["id"]: row for row in self._graph["nodes"]}
        self._docs: dict[str, dict] = {}
        self.states: dict[str, str] = {}
        self._total: int | None = None
        self._merge()

    @property
    def coverage(self) -> Coverage:
        failed = sum(v not in ("declared", "undeclared") for v in self.states.values())
        complete = (not self._include or len(self.states) == self._total) and not (
            self.conflicts or failed or self._graph["truncated"]
        )
        return Coverage(
            self._graph["returnedEvals"], self._graph["evalsTotal"], len(self.states), self._total, failed, complete
        )

    def entities(self, kind, q=None, *, page=1, size=20) -> Entities:
        if kind == "eval":
            return Entities(self._api.evaluations(q=q, page=page, size=size), [])
        check(kind in ("run", "dataset", "dataset_version", "checkpoint"), "Unknown lineage entity type.")
        data = self._api._get("lineage/entities", type=kind, q=q, **paging(page, size))
        check(data["projectId"] == self.project_id and data["type"] == kind, "Lineage directory mismatch.")
        for item in data["list"]:
            check(item["type"] == kind, "Incorrect directory entry.")
            self._catalog[item["id"]] = item
        self._merge()
        entries = Page([self.nodes[item["id"]] for item in data["list"]], data["total"], page, data["size"])
        declared = [
            node
            for node in self.nodes.values()
            if node.evidence == ("sdk",)
            and (node.kind == kind or (kind == "dataset" and node.kind == "dataset_version"))
            and (not q or q.casefold() in node.name.casefold())
        ]
        return Entities(entries, declared)

    def scan_runs(self, *, page=1, size=50) -> Scan:
        check(self._include, "Enable include_declared before scanning run configs.")
        runs = self.entities("run", page=page, size=size).registered_page
        self._total = runs.total
        # Only request CUIDs returned by this project's directory.
        ids = []
        for item in runs.items:
            uid = identifier(item.data["runId"])
            check(item.id == "run:" + uid, "Run identity mismatch.")
            ids.append(uid)
        if ids:
            try:
                result = self._api.ctx.request(
                    "POST",
                    f"/project/{self._api.path}/runs/config/values",
                    payload={"cuids": ids, "keys": [LINEAGE_KEY]},
                )
            except RequestException:
                for uid in ids:
                    self._docs.pop(uid, None)
                    self.states[uid] = "unavailable"
                self._merge()
                raise
            for uid in ids:
                self._docs.pop(uid, None)
                config = result["configs"].get(uid)
                if not isinstance(config, dict):
                    self.states[uid] = "unavailable"
                elif LINEAGE_KEY not in config:
                    self.states[uid] = "undeclared"
                else:
                    try:
                        self._docs[uid] = decode(config[LINEAGE_KEY], self.project_id, uid)
                        self.states[uid] = "declared"
                    except (ValueError, KeyError, TypeError, RecursionError):
                        self.states[uid] = "invalid"
            self._merge()
        return Scan(len(self.states), runs.total, self.coverage.failed, runs.next_page)

    def _merge(self):
        self.nodes = {key: Node(key, row["type"], row, self._api._focus(key)) for key, row in self._catalog.items()}
        self.conflicts: set[str] = set()
        self._aliases: dict[str, str] = {}
        links: dict[tuple, tuple[str, ...]] = {}
        for edge in self._graph["edges"]:
            links[edge["source"], edge["target"], _EDGE_ROLES[edge["type"]]] = ("server",)
        self._outputs(links)
        self._datasets(links)
        parents = {}
        for uid, doc in self._docs.items():
            for item in doc["inputs"]:
                if item["kind"] != "checkpoint":
                    continue
                owner = item["ownerRunId"]
                key = f"decl:{owner}:{item['localId']}" if "localId" in item else f"checkpoint:{item['checkpointId']}"
                key = self._aliases.get(key, key)
                node = self.nodes.get(key)
                ancestor = owner
                while ancestor in parents:
                    ancestor = parents[ancestor]
                if (
                    ancestor == uid
                    or not node
                    or node.kind != "checkpoint"
                    or node.data["runId"] != owner
                    or ("checkpointId" in item and key != "checkpoint:" + item["checkpointId"])
                ):
                    self.conflicts.add(key)
                    continue
                parents[uid] = owner
                links[key, "run:" + uid, "init"] = ("sdk",)
        self.edges = [Edge(self.nodes[a], self.nodes[b], role, evidence) for (a, b, role), evidence in links.items()]

    def _outputs(self, links: dict):
        weights = defaultdict(list)
        for key, row in self._catalog.items():
            if row["type"] == "checkpoint" and type(row.get("step")) is int:
                weights[row["runId"], row["step"]].append(key)
        for uid, doc in self._docs.items():
            for item in doc["outputs"]:
                local = f"decl:{uid}:{item['localId']}"
                candidates = weights[uid, item["step"]]
                key = candidates[0] if len(candidates) == 1 else None
                if (
                    key
                    and self.nodes[key].name == item["name"]
                    and ("checkpointId" not in item or key == "checkpoint:" + item["checkpointId"])
                ):
                    self._aliases[local] = key
                    self.nodes[key] = replace(self.nodes[key], evidence=("server", "sdk"))
                else:
                    if "checkpointId" in item:
                        self.conflicts.add(local)
                    key = local
                    self.nodes[key] = Node(key, "checkpoint", dict(item, runId=uid), self._api._focus(key), ("sdk",))
                link = ("run:" + uid, key, "produce")
                links[link] = links.get(link, ()) + ("sdk",)

    def _datasets(self, links: dict):
        versions = {
            (r["datasetName"], r["datasetVersion"]): key
            for key, r in self._catalog.items()
            if r["type"] == "dataset_version"
        }
        groups = defaultdict(list)
        for uid, doc in self._docs.items():
            for item in doc["inputs"]:
                if item["kind"] == "dataset":
                    groups[item["name"], item["version"]].append((uid, item))
        for identity, declarations in groups.items():
            key = versions.get(identity)
            digests = {item["digest"] for _, item in declarations}
            sizes = {item.get("targetSamples") for _, item in declarations}
            if key:
                digests.add(self.nodes[key].data["manifestDigest"])
                sizes.add(self.nodes[key].data.get("targetSamples"))
            for uid, item in declarations:
                local = f"decl:{uid}:{item['localId']}"
                if (
                    len(digests) > 1
                    or len(sizes - {None}) > 1
                    or ("datasetVersionCuid" in item and key != "dataset-version:" + item["datasetVersionCuid"])
                ):
                    self.conflicts.add(local)
                    continue
                if not key:
                    key = local
                    self.nodes[key] = Node(key, "dataset_version", item, self._api._focus(key), ("sdk",))
                self._aliases[local] = key
                links[key, "run:" + uid, "train"] = ("sdk",)

    def neighbors(self, obj, *, direction="both", role=None) -> Neighbors:
        check(direction in ("in", "out", "both"), "Invalid direction.")
        if isinstance(obj, (DatasetVersion, ProjectCheckpoint)):
            check(obj._api.url == self._api.url and obj._api.ctx.host == self._api.ctx.host, "Project mismatch.")
            if obj.id not in self._catalog:
                if isinstance(obj, DatasetVersion):
                    row = dict(
                        type="dataset_version",
                        datasetName=obj.name,
                        datasetVersion=obj.version,
                        manifestDigest=obj.digest,
                        targetSamples=obj.target_samples,
                    )
                else:
                    row = dict(obj._row, type="checkpoint")
                self._catalog[obj.id] = row
                self._merge()
        key = obj if isinstance(obj, str) else obj.id
        key = self._aliases.get(key, key)
        matches = [
            e
            for e in self.edges
            if role in (None, e.role)
            and ((direction != "in" and e.source.id == key) or (direction != "out" and e.target.id == key))
        ]
        return Neighbors(matches, self.coverage)
