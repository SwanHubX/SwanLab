"""In-memory evaluation API for tests that prepare real HTTP requests."""

from __future__ import annotations

import json
from collections import defaultdict
from typing import Any
from urllib.parse import parse_qs, unquote, urlsplit

import requests

import swanlab

HOST = "https://api.example.invalid"
PROJECT = dict(project="demo", workspace="org")
ACCESS: dict[str, Any] = dict(api_key="test-key", host=HOST)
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
        self.samples = defaultdict(list)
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
            return response(
                req,
                {
                    "sid": f"independent-{len(self.requests[endpoint])}",
                    "expiredAt": "2099-01-01T00:00:00.000Z",
                    "userInfo": {"username": "org"},
                },
            )
        assert "authorization" not in req.headers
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
            page, size = int(query["page"][0]), int(query["size"][0])
            start = (page - 1) * size
            row = dict(list=rows[start : start + size], total=len(rows), size=size, page=page)
        elif endpoint == "lineage":
            row = dict(
                projectId="project",
                returnedEvals=len(self.rows),
                evalsTotal=len(self.rows),
                truncated=False,
                nodes=[],
                edges=[],
            )
        elif endpoint == "status":
            row = self.rows[url.path.split("/")[-2]]
            if payload.get("ifStatus", row["status"]) == row["status"]:
                row["status"] = payload["status"]
        elif endpoint in ("samples", "aggregate") and req.method == "POST":
            assert payload["projectId"] == "project" and len(payload) == 2
            cells = payload["samples" if endpoint == "samples" else "metrics"]
            if endpoint == "aggregate":
                self.summaries[parent.split("/")[-1]].update((item["metric"], item) for item in cells)
            else:
                self.samples[parent.split("/")[-1]].extend(cells)
            row = {"accepted": len(cells) - int(self.short)}
        elif "/datasets/" in url.path:
            if endpoint not in self.datasets:
                return response(req, {}, 404)
            row = self.datasets[endpoint]
        elif endpoint == "summary":
            row = list(self.summaries[parent.split("/")[-1]].values())
        elif endpoint == "samples":
            uid = parent.split("/")[-1]
            items = self.samples[uid]
            row = dict(evalId=uid, list=items, size=20, total=len(items))
        elif endpoint == "sample":
            uid = parent.split("/")[-1]
            query = parse_qs(url.query)
            cell = next(
                c
                for c in self.samples[uid]
                if c["sampleId"] == query["sampleId"][0] and c["metric"] == query["metric"][0]
            )
            row = dict(cell, evalId=uid)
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
