"""Private project connection for evaluation reporting and training links."""

from __future__ import annotations

from functools import cached_property
from typing import Any
from urllib.parse import urlencode

from .records import CheckpointInfo, EvaluationInfo
from .transport import Connection
from .validation import check, identifier, segment


class ReportingProject:
    """Own the connection used by one evaluation or training link operation."""

    def __init__(
        self,
        *,
        workspace: str,
        project: str,
        api_key: str | None = None,
        host: str | None = None,
        web_host: str | None = None,
        _expected_host: str | None = None,
    ):
        self.workspace, self.project = workspace, project
        self.path = f"{segment(workspace)}/{segment(project)}"
        self.ctx = Connection(api_key=api_key, host=host, web_host=web_host, expected_host=_expected_host)
        self.url = f"{self.ctx.web_host}/@{self.path}"
        self.base = f"/projects/{self.path}"

    def __enter__(self):
        return self

    def close(self):
        self.ctx.close()

    def __exit__(self, *args):
        self.close()

    @cached_property
    def project_id(self) -> str:
        return identifier(self.ctx.request("GET", f"/project/{self.path}")["cuid"])

    def _focus(self, node: str):
        return self.url + "/lineage?" + urlencode({"focus": node})

    def _link_resource(self, run_id: str, action: str, **fields: Any) -> str:
        row = self.ctx.request("PATCH", f"{self.base}/runs/{run_id}/lineage", payload=dict(action=action, **fields))
        key = "datasetCuid" if action == "linkDataset" else "checkpointId"
        uid = identifier(row[key])
        check(
            row["runId"] == run_id and row["action"] == action and fields.get(key, uid) == uid,
            "Training lineage acknowledgement mismatch.",
        )
        return uid

    def evaluation(self, eval_id: str) -> EvaluationInfo:
        """Confirm a terminal write whose acknowledgement may have been lost."""
        row = self.ctx.request("GET", f"{self.base}/evals/{identifier(eval_id)}")
        return EvaluationInfo(row, key=eval_id)

    def checkpoint(self, checkpoint_id: str) -> CheckpointInfo:
        """Confirm the provenance of a newly registered checkpoint."""
        row = self.ctx.request("GET", f"{self.base}/checkpoints/{identifier(checkpoint_id)}")
        return CheckpointInfo(row, key=checkpoint_id)
