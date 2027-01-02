"""
@author: caddiesnew
@file: project.py
@time: 2026/4/20
@description: Project 实体类 — 单个项目的查询与操作
"""

from functools import cached_property
from typing import Any, Dict, Iterator, List, Optional, Union, cast
from urllib.parse import urlencode

from swanlab.api.base import ApiClientContext, BaseEntity
from swanlab.api.evaluation import EvaluationRecord, Evaluations, ProjectCheckpoint, ProjectDataset
from swanlab.api.helper import get_properties, validate_api_path
from swanlab.api.lineage import ProjectLineage
from swanlab.api.typings.common import PaginatedQuery
from swanlab.api.typings.project import ApiProjectCountType, ApiProjectLabelType, ApiProjectType
from swanlab.sdk.internal.eval.resources import Checkpoint, Dataset
from swanlab.sdk.internal.eval.transport import origin
from swanlab.sdk.internal.eval.validation import check, identifier, segment
from swanlab.sdk.internal.pkg import console


class Project(BaseEntity):
    """
    表示一个 SwanLab 项目。

    支持双模式：构造时传入 data（列表迭代注入），或 data=None（按需懒加载）。
    """

    def __init__(
        self,
        ctx: ApiClientContext,
        *,
        path: str,
        data: Optional[ApiProjectType] = None,
    ) -> None:
        super().__init__(ctx)
        self._path = path
        self._data = data

    def _ensure_data(self) -> ApiProjectType:
        if self._data is None:
            resp = self._get(f"/project/{self._path}")
            self._data = resp.data if resp.ok and resp.data else cast(ApiProjectType, {})
        return self._data

    @property
    def project_id(self) -> str:
        return self._ensure_data().get("cuid", "")

    @property
    def name(self) -> str:
        return self._ensure_data().get("name", "")

    @property
    def path(self) -> str:
        return self._ensure_data().get("path", "")

    @property
    def url(self) -> str:
        return self._build_web_url(f"@{self.path}")

    @property
    def description(self) -> str:
        return self._ensure_data().get("description", "")

    @property
    def visibility(self) -> str:
        return self._ensure_data().get("visibility", "PRIVATE")

    @property
    def created_at(self) -> str:
        return self._ensure_data().get("createdAt", "")

    @property
    def updated_at(self) -> str:
        return self._ensure_data().get("updatedAt", "")

    @property
    def labels(self) -> List[ApiProjectLabelType]:
        return [label for label in self._ensure_data().get("projectLabels", [])]

    @property
    def count(self) -> ApiProjectCountType:
        return cast(ApiProjectCountType, self._ensure_data().get("_count", {}))

    @cached_property
    def _resource_path(self) -> str:
        validate_api_path(self._path, segments=2, label="project")
        return "/".join(segment(name) for name in self._path.split("/"))

    @cached_property
    def _resource_url(self) -> str:
        return f"{origin(self._ctx.web_host)}/@{self._resource_path}"

    @cached_property
    def _api_origin(self) -> str:
        return origin(self._ctx.api_host)

    def _focus(self, node: str) -> str:
        return self._resource_url + "/lineage?" + urlencode({"focus": node})

    def _read_resource(self, suffix: str, **query) -> Any:
        params = {k: v for k, v in query.items() if v is not None}
        return self._ctx.client.get(
            f"/projects/{self._resource_path}/{suffix}", params=params or None, log_error=False
        ).data

    def eval(self, eval_id: str) -> EvaluationRecord:
        """Find an evaluation by its internal ID or project-scoped slug."""
        return EvaluationRecord(self, eval_id)

    def evals(
        self,
        *,
        run_id: Optional[str] = None,
        standalone: bool = False,
        dataset_cuid: Optional[str] = None,
        status: Optional[str] = None,
        rule: Optional[str] = None,
        q: Optional[str] = None,
        page: int = 1,
        size: int = 20,
        all: bool = False,
    ) -> Evaluations:
        """Select a page or iterate all matching evaluations in this project."""
        check(
            isinstance(standalone, bool) and sum((standalone, run_id is not None, dataset_cuid is not None)) <= 1,
            "Choose one of run_id, standalone or dataset_cuid.",
        )
        check(isinstance(all, bool), "all must be a boolean.")
        filters = {
            "scope": "run" if run_id is not None else "dataset" if dataset_cuid is not None else "project",
            "datasetCuid": identifier(dataset_cuid) if dataset_cuid is not None else None,
            "runId": identifier(run_id) if run_id is not None else None,
            "standalone": "true" if standalone else None,
            "status": status,
            "scoringRuleRef": rule,
            "q": q,
        }
        return Evaluations(
            self, page=page, size=size, all=all, filters={k: v for k, v in filters.items() if v is not None}
        )

    def dataset(self, dataset_cuid: Union[str, Dataset]) -> ProjectDataset:
        """Get a dataset by CUID or an ID-bearing dataset declaration."""
        key = dataset_cuid.id if isinstance(dataset_cuid, Dataset) else dataset_cuid
        if not key:
            raise ValueError("Provide a registered dataset ID.")
        return ProjectDataset(self, key)

    def checkpoint(self, checkpoint_id: Union[str, Checkpoint]) -> ProjectCheckpoint:
        """Get a checkpoint by ID or an ID-bearing checkpoint declaration."""
        key = checkpoint_id.id if isinstance(checkpoint_id, Checkpoint) else checkpoint_id
        if not key:
            raise ValueError("Provide a registered checkpoint ID.")
        return ProjectCheckpoint(self, key)

    def lineage(self, *, limit: int = 200) -> ProjectLineage:
        """Read recent evaluations. Use load_training() to add training relationships."""
        return ProjectLineage(self, limit)

    def runs(
        self,
        filters: Optional[List[Dict[str, Any]]] = None,
        groups: Optional[List[Dict[str, Any]]] = None,
        sorts: Optional[List[Dict[str, Any]]] = None,
    ):
        """
        获取项目下的实验列表（POST 模式，支持复杂过滤）。

        :param filters: 过滤规则列表，每项为 {key, type, op, value}
        :param groups: 分组规则列表，每项为 {key, type}
        :param sorts: 排序规则列表，每项为 {key, type, order}
        """
        from swanlab.api.experiment import Experiments

        return Experiments(self._ctx, path=self.path, filters=filters, groups=groups, sorts=sorts, mode="post")

    def runs_get(
        self,
        page: int = 1,
        size: int = 100,
        all: bool = False,
    ):
        """
        获取项目下的实验列表（GET 模式，标准分页，返回精简信息）。

        :param page: 起始页码，默认 1
        :param size: 每页数量，默认 100
        :param all: 是否获取全部数据，默认 False
        """
        from swanlab.api.experiment import Experiments

        query = PaginatedQuery(page=page, size=size, all=all)
        return Experiments(self._ctx, path=self.path, query=query, mode="get")

    def delete(self, commit: bool = False) -> bool:
        """删除此项目。commit=False 时打印待删除信息，commit=True 时执行删除。"""
        if not commit:
            name = self.name
            if self._errors:
                return False
            console.warning(f"Project to be deleted: project_id: {self.project_id} , name: {name}")
            return True
        resp = self._delete(f"/project/{self.path}")
        return resp.ok

    def delete_runs(self, run_ids: List[str], commit: bool = False) -> bool:
        """批量删除实验。commit=False 时打印待删除实验信息，commit=True 时执行删除。"""
        requests = [(self._get, f"/project/{self.path}/runs/{run_id}", {}) for run_id in run_ids]
        responses = self._concurrent_request(requests)

        exps = []
        for run_id, resp in zip(run_ids, responses):
            data = resp.data if resp.ok and resp.data else {}
            exps.append({"run_slug": run_id, "cuid": data.get("cuid", run_id), "name": data.get("name", run_id)})

        if not commit:
            lines = "\n".join([f"- run_id: {item['run_slug']}, name: {item['name']}" for item in exps])
            console.warning(f"Experiments to be deleted:\n{lines}")
            return True
        data = {"cuids": [item.get("cuid") for item in exps]}
        resp = self._post(f"/project/{self.path}/runs/del", data=data)
        return resp.ok

    def json(self) -> Dict[str, Any]:
        return get_properties(self)


class Projects(BaseEntity):
    """
    工作空间下项目集合的分页迭代器。

    用法::

        for project in api.projects("username"):
            print(project.name)
    """

    def __init__(
        self,
        ctx: ApiClientContext,
        *,
        path: str,
        query: Optional[PaginatedQuery] = None,
        detail: Optional[bool] = True,
    ) -> None:
        super().__init__(ctx)
        self._path = path
        self._query = query or PaginatedQuery()
        self._detail = detail
        self._page_info: Dict[str, Any] = {
            "page": self._query.page,
            "size": self._query.size,
            "total": 0,
            "pages": 0,
            "list": [],
        }

    def __iter__(self) -> Iterator[Project]:
        for item in self._paginate(
            f"/project/{self._path}",
            self._query,
            page_info=self._page_info,
            extra={"detail": self._detail},
        ):
            yield Project(
                self._ctx,
                path=str(item.get("path", "")),
                data=cast(ApiProjectType, item),
            )

    def json(self) -> Dict[str, Any]:
        self._page_info["list"] = [p.json() for p in self]
        return self._page_info
