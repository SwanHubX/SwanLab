"""
@author: caddiesnew
@file: __init__.py
@time: 2026/4/20
@description: SwanLab public query API entry — OOP query interface for users
"""

import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional

from typing_extensions import deprecated

from swanlab.exceptions import AuthenticationError
from swanlab.sdk.internal.pkg import scope
from swanlab.sdk.internal.pkg.client import Client
from swanlab.sdk.internal.settings import create_settings, resolve_hosts
from swanlab.sdk.source.api import (
    fetch_source_version,
    parse_source_ref,
    post_source,
)
from swanlab.sdk.source.api import (
    list_sources as fetch_sources,
)
from swanlab.sdk.source.entity import Source, SourceVersion, validate_aliases, validate_source_type

from .base import ApiClientContext, BaseEntity
from .column import Column, Columns
from .experiment import Experiment, Experiments
from .helper import validate_api_path, validate_non_empty_string
from .project import Project, Projects
from .self_hosted import SelfHosted
from .series import Series
from .typings.common import (
    ApiColumnClassLiteral,
    ApiColumnDataTypeLiteral,
    ApiMetricKeyClassLiteral,
    ApiMetricKeyTypeLiteral,
    ApiVisibilityLiteral,
    PaginatedQuery,
)
from .user import User
from .workspace import Workspace, Workspaces


class Api(BaseEntity):
    """
    SwanLab public query API entry.

    Usage::

        from swanlab import Api

        api = Api()                              # auto-read credentials from .netrc
        api = Api(api_key="...", host="...")      # explicit credentials

        resp = api.project("username/project")
        if resp.ok:
            project = resp.data
            print(project.name)
    """

    _project: Optional[str] = None
    _workspace: Optional[str] = None

    def __init__(
        self,
        api_key: Optional[str] = None,
        host: Optional[str] = None,
        project: Optional[str] = None,
        workspace: Optional[str] = None,
    ) -> None:
        """
        Initialize an Api instance.

        Credential resolution order:
        1. Explicit parameters (``api_key`` / ``host``)
        2. In-process login state (available when ``swanlab.login`` has been called)
        3. Settings (including ``.netrc`` / environment variables)

        :param api_key: API key; if None, resolved per the order above
        :param host: API host address; if None, uses default configuration
        :param project: Default project for project-scoped reads such as ``get_source``;
            if None, uses Settings / the current directory name
        :param workspace: Default workspace for project-scoped reads; if None, uses
            Settings / the authenticated user
        :raises AuthenticationError: If no API key is available, or if the login request fails
            due to invalid credentials, a network error, or an invalid login response. The
            original exception is available via ``__cause__`` when one exists.
        """
        api_key, api_host, web_host = self._resolve_credentials(api_key, host)
        # Client 初始化时已完成严格鉴权，并把本次登录响应写入当前 Scope。
        # 只读取本次 Scope 的结果，避免在嵌套调用时复用外层的旧登录响应。
        with scope.Scope() as s:
            _client = Client(api_key=str(api_key), base_url=api_host)
            login_resp = s.get("login_resp")
        user_info = (login_resp or {}).get("userInfo", {})
        username = user_info.get("username", "")
        name = user_info.get("name", "") or ""
        ctx = ApiClientContext(client=_client, web_host=web_host, api_host=api_host, username=username, name=name)
        super().__init__(ctx)
        self._project = project
        self._workspace = workspace

    def json(self) -> dict:
        """Return an empty dict."""
        return {}

    @property
    def username(self) -> str:
        """The authenticated user's username."""
        return self._ctx.username

    @staticmethod
    def _resolve_credentials(
        api_key: Optional[str],
        host: Optional[str],
    ) -> tuple[str, str, str]:
        """
        Resolve credentials by priority: explicit params > in-process login state > Settings (.netrc / env vars).
        Returns (api_key, api_host, web_host).
        """
        current_settings = create_settings() if api_key is None or host is None else None
        if api_key is None:
            assert current_settings is not None
            api_key = current_settings.api_key
        if not isinstance(api_key, str) or not api_key.strip():
            raise AuthenticationError("No API key found. Please login with `swanlab login` or pass api_key parameter.")
        api_key = api_key.strip()

        if host is not None:
            api_host, web_host, _ = resolve_hosts(api_host=host)
            # 显式传入 host 时，必定能解析出 api_host，否则说明 host 格式不合法
            assert api_host is not None
            assert web_host is not None
        else:
            assert current_settings is not None
            api_host = current_settings.api_host
            web_host = current_settings.web_host

        return api_key, api_host, web_host

    # ------------------------------------------------------------------
    #  实体工厂方法
    #  - 单实体（workspace/project/run）：构造后调用 _fetch() 立即加载并返回 ok/not-ok
    #  - 列表迭代器（workspaces/projects/runs）：惰性构造，迭代时按需分页请求
    # ------------------------------------------------------------------

    def workspace(self, username: Optional[str] = None) -> Workspace:
        """
        Get workspace info, defaulting to the current logged-in user.

        :param username: Workspace username; None uses the current logged-in user
        """
        if username is None:
            username = self._ctx.username
        validate_api_path(username, segments=1, label="workspace")
        return Workspace(self._ctx, username=username)

    def workspaces(self, username: Optional[str] = None) -> Workspaces:
        """
        Get a workspace list iterator.

        :param username: Username; None uses the current logged-in user
        """
        if username is None:
            username = self._ctx.username
        validate_api_path(username, segments=1, label="workspace")
        return Workspaces(self._ctx, username=username)

    def project(self, path: str) -> Project:
        """
        Get project info.

        :param path: Project path, format: ``'username/project-name'``
        """
        validate_api_path(path, segments=2, label="project")
        return Project(self._ctx, path=path)

    def projects(
        self,
        path: str,
        sort: Optional[str] = None,
        search: Optional[str] = None,
        detail: Optional[bool] = True,
        page: int = 1,
        size: int = 100,
        all: bool = False,
    ) -> Projects:
        """
        Get a project list iterator under a workspace.

        :param path: Workspace name, e.g. ``'username'``
        :param sort: Sort field
        :param search: Search keyword
        :param detail: Whether to return detailed info
        :param page: Page number, default 1
        :param size: Page size, default 100
        :param all: If True, fetch all pages, default False
        """
        validate_api_path(path, segments=1, label="workspace")
        query = PaginatedQuery(page=page, size=size, search=search, sort=sort, all=all)
        return Projects(self._ctx, path=path, query=query, detail=detail)

    def create_project(
        self,
        username: Optional[str] = None,
        name: str = "",
        *,
        visibility: ApiVisibilityLiteral = "PRIVATE",
        description: Optional[str] = None,
    ) -> Optional[Project]:
        """
        Create a project under the specified workspace.

        :param username: Workspace username; None uses the current logged-in user
        :param name: Project name (1-100 chars, only 0-9a-zA-Z-_.+ supported)
        :param visibility: Visibility, ``PUBLIC`` or ``PRIVATE``, default ``PRIVATE``
        :param description: Project description
        """
        if username is None:
            username = self._ctx.username
        validate_api_path(username, segments=1, label="workspace")
        ws = Workspace(self._ctx, username=username)
        return ws.create_project(name, visibility=visibility, description=description)

    def run(self, path: str) -> Experiment:
        """
        Get a single experiment.

        :param path: Experiment path, format: ``'username/project/run_id'``
        """
        validate_api_path(path, segments=3, label="run")
        return Experiment(self._ctx, path=path)

    def runs(
        self,
        path: str,
        filters: Optional[List[Dict[str, Any]]] = None,
    ) -> Experiments:
        """
        Get a filtered experiment list under a project.

        :param path: Project path, format: ``'username/project'``
        :param filters: Filter rules list, each item is ``{key, type, op, value}``
        """
        validate_api_path(path, segments=2, label="project")
        if not isinstance(filters, list):
            if filters is not None:
                warnings.warn("filters must be a list, got %s — ignoring." % type(filters).__name__, stacklevel=2)
            filters = None
        return Experiments(self._ctx, path=path, filters=filters, mode="post")

    def runs_get(
        self,
        path: str,
        page: int = 1,
        size: int = 100,
        all: bool = False,
    ) -> Experiments:
        """
        Get a paginated experiment list under a project.

        :param path: Project path, format: ``'username/project'``
        :param page: Page number, default 1
        :param size: Page size, default 100
        :param all: If True, fetch all pages, default False
        """
        validate_api_path(path, segments=2, label="project")
        query = PaginatedQuery(page=page, size=size, all=all)
        return Experiments(self._ctx, path=path, query=query, mode="get")

    def user(self) -> User:
        return User(self._ctx)

    @deprecated("`columns()` is deprecated and will be removed in v0.11, use `series()` instead.")
    def columns(
        self,
        path: str,
        page: int = 1,
        size: int = 100,
        search: Optional[str] = None,
        column_class: ApiColumnClassLiteral = "CUSTOM",
        column_type: Optional[ApiColumnDataTypeLiteral] = None,
        all: bool = False,
    ) -> Columns:
        """
        List columns under an experiment (paginated, with optional fuzzy search).

        :param path: Experiment path, format: ``'username/project/run_id'``
        :param page: Page number, default 1
        :param size: Page size, default 100
        :param search: Fuzzy search keyword
        :param column_class: Column class, ``CUSTOM`` or ``SYSTEM``, default ``CUSTOM``
        :param column_type: Column data type, e.g. ``FLOAT``, ``STRING``, ``IMAGE``
        :param all: If True, fetch all pages, default False
        """
        validate_api_path(path, segments=3, label="run")
        query = PaginatedQuery(page=page, size=size, search=search, all=all)
        exp = Experiment(self._ctx, path=path)
        return Columns(
            self._ctx,
            path=path,
            query=query,
            column_type=column_type,
            column_class=column_class,
            exp_created_at=exp.created_at_ts,
        )

    @deprecated("`column()` is deprecated and will be removed in v0.11, use `series()` instead.")
    def column(
        self,
        path: str,
        key: str,
        column_class: Optional[ApiColumnClassLiteral] = "CUSTOM",
        column_type: Optional[ApiColumnDataTypeLiteral] = None,
    ) -> Column:
        """
        Get a single column by key (fuzzy search, first match).

        :param path: Experiment path, format: ``'username/project/run_id'``
        :param key: Column key to search, e.g. ``"loss"``, ``"acc"``
        :param column_class: Column class, ``CUSTOM`` or ``SYSTEM``, default ``CUSTOM``
        :param column_type: Column data type, e.g. ``FLOAT``, ``STRING``, ``IMAGE``
        """
        validate_api_path(path, segments=3, label="run")
        validate_non_empty_string(key, label="column key")
        exp = Experiment(self._ctx, path=path)
        return Column(
            self._ctx,
            path=path,
            key=key,
            column_class=column_class,
            column_type=column_type,
            exp_created_at=exp.created_at_ts,
        )

    def series(
        self,
        path: str,
        metric_type: ApiMetricKeyTypeLiteral = "SCALAR",
        metric_class: ApiMetricKeyClassLiteral = "CUSTOM",
        search: str = "",
    ) -> Series:
        """
        List all metric keys for the given experiment.

        :param path: Experiment path, format: ``'username/project/run_id'``
        :param metric_type: ``"SCALAR"`` (default), ``"MEDIA"`` or ``"HISTOGRAM"``
        :param metric_class: ``"CUSTOM"`` (default) or ``"SYSTEM"`` — filter keys by class.
        :param search: Fuzzy search filter — case-insensitive substring match on key names.
        :returns: :class:`Series`
        """
        validate_api_path(path, segments=3, label="run")
        exp = Experiment(self._ctx, path=path)
        return exp.series(metric_type=metric_type, metric_class=metric_class, search=search)

    def _resolve_source_scope(self) -> tuple[str, str]:
        """解析 Source 读写使用的 workspace 与项目名。"""
        settings = create_settings()
        project = self._project or settings.project.name or Path.cwd().name
        workspace = self._workspace or settings.project.workspace or self._ctx.username
        return str(workspace), str(project)

    def log_source(self, source: Source, aliases: Optional[List[str]] = None) -> SourceVersion:
        """Register a source under the configured project without requiring a run.

        This is the explicit-project counterpart used by ``swanlab source log``.
        Regular training code should use ``swanlab.log_source`` / ``run.log_source``.

        :param source: Source created with ``swanlab.Source``.
        :param aliases: Aliases that should point at the returned version.
        """
        if not isinstance(source, Source):
            raise TypeError(f"source must be a swanlab.Source, but got {type(source).__name__}.")
        this_aliases = validate_aliases(aliases)
        workspace, project = self._resolve_source_scope()
        return post_source(self._ctx.client, workspace, project, source, aliases=this_aliases)

    def list_sources(
        self,
        *,
        type: Optional[str] = None,
        search: Optional[str] = None,
        page: int = 1,
        size: int = 20,
    ) -> Dict[str, Any]:
        """List sources under the configured project."""
        workspace, project = self._resolve_source_scope()
        return dict(fetch_sources(self._ctx.client, workspace, project, type=type, search=search, page=page, size=size))

    def get_source(self, ref: str, type: Optional[str] = None) -> SourceVersion:
        """Get a source version by ``name:alias`` / ``name:vN`` / ``name:number``.

        The project/workspace are taken from the ``project`` / ``workspace`` passed to
        the constructor when provided, otherwise from Settings (``project.name``,
        falling back to the current directory name) and the authenticated workspace.
        No active run is required.

        :param ref: Source reference, e.g. ``"imagenet:latest"``.
        :param type: Optional expected source type; a mismatch raises ``ValueError``.
        :raises ApiError: If the source or version cannot be fetched.
        """
        name, version = parse_source_ref(ref)
        workspace, project = self._resolve_source_scope()
        source = fetch_source_version(self._ctx.client, workspace, project, name, version)
        if type is not None:
            expected = validate_source_type(type)
            if source.type and source.type != expected:
                raise ValueError(f"Source {name!r} has type {source.type!r}, but type={expected!r} was requested.")
        return source

    # -------
    # 私有化相关接口
    # --------
    def self_hosted(self) -> SelfHosted:
        return SelfHosted(self._ctx)


__all__ = ["Api", "Series"]
