"""Read a training identity without changing its runtime client or lifecycle."""

from __future__ import annotations

from urllib.parse import quote

from swanlab.sdk.internal import runtime_client
from swanlab.sdk.typings.eval import RunInfo

from .reporting import ReportingProject
from .transport import origin, training_host
from .validation import Invalid, check, eval_slug, identifier, label


class TrainingSource:
    """The bound path may contain a training slug. Only a confirmed CUID can be used for lineage."""

    def __init__(self, run):
        check(getattr(run, "mode", "online") == "online", "An online training run is required.")
        self._settings = getattr(getattr(getattr(run, "_ctx", None), "config", None), "settings", None)
        host = getattr(self._settings, "api_host", None) or training_host()
        web = getattr(self._settings, "web_host", None)
        self.host = origin(host) if host else None
        self.web_host = origin(web) if web else None
        self.known: RunInfo | None = None
        # Python Core already has immutable server IDs. Keep them even after the run ends.
        context = getattr(getattr(run, "_core", None), "_run_ctx", None)
        identity = context if context is not None else run
        project_id = getattr(identity, "project_id", None)
        run_id = getattr(identity, "experiment_id", None)
        if project_id and run_id:
            self.workspace = label(context.username if context is not None else run.workspace)
            self.project = label(identity.project)
            self.known = RunInfo(
                self.workspace, self.project, identifier(project_id), identifier(run_id), self.host, self.web_host
            )
            return

        try:
            path = run.path
        except (AttributeError, ValueError):
            raise Invalid("The training run is not bound to an online experiment.") from None
        check(isinstance(path, str) and self.host, "Missing training path or host.")
        parts = path.removeprefix("/").split("/")
        check(len(parts) == 3, "Invalid training path.")
        self.workspace, self.project = label(parts[0].removeprefix("@")), label(parts[1])
        self._ref = eval_slug(parts[2])
        project = getattr(self._settings, "project", None)
        check(
            getattr(project, "name", None) in (None, self.project)
            and getattr(project, "workspace", None) in (None, self.workspace),
            "Training project mismatch.",
        )
        # Slugs may be reassigned after deletion. Bind the first verified CUID to
        # this Run only, without retaining a client or credentials in the binding.
        state = vars(run)
        if not isinstance(state, dict):
            raise Invalid("Expected a training run instance.")
        self._state = state
        cached = self._state.get("_evaluation_run_info")
        if cached is not None:
            check(
                isinstance(cached, RunInfo)
                and (cached.workspace, cached.project, cached.host) == (self.workspace, self.project, self.host),
                "Training run binding mismatch.",
            )
            self.known = cached

    def connect(self, **options) -> ReportingProject:
        # A finished or background-attached run can have no active Python client.
        # Keep its key paired with the original host. RunInfo never holds credentials.
        if not runtime_client.exists() and not options.get("api_key") and self.host:
            if not options.get("host"):
                options.update(host=self.host, web_host=self.web_host)
            options["api_key"] = getattr(self._settings, "api_key", None)
        return ReportingProject(workspace=self.workspace, project=self.project, _expected_host=self.host, **options)

    def resolve(self, api: ReportingProject) -> RunInfo:
        if self.known:
            return self.known
        row = api.ctx.request("GET", f"/project/{api.path}/runs/{quote(self._ref, safe='')}")
        uid = identifier(row["cuid"])
        check((row.get("slug") or uid) == self._ref, "Training experiment identity mismatch.")
        check(row.get("projectId", api.project_id) == api.project_id, "Training project identity mismatch.")
        info = RunInfo(self.workspace, self.project, api.project_id, uid, self.host, self.web_host)
        check(self._state.setdefault("_evaluation_run_info", info) == info, "Training run binding changed.")
        return info


def run_info(run) -> RunInfo:
    """Read the bound experiment CUID, resolving the online run path if needed."""
    try:
        source = TrainingSource(run)
        if source.known:
            return source.known
        with source.connect(host=source.host) as api:
            return source.resolve(api)
    except Invalid:
        raise
    except Exception:
        raise Invalid("Unable to confirm the training experiment identity.") from None
