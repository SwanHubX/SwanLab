"""
@author: cunyue
@file: utils.py
@time: 2026/5/19 15:55
@description: 在线实验启动与路径解析
"""

from dataclasses import dataclass
from typing import Optional

from swanlab.exceptions import ApiError
from swanlab.proto.swanlab.run.v1.run_pb2 import StartRecord
from swanlab.sdk.internal.core_python.api.experiment import (
    create_or_resume_experiment as api_create_or_resume_experiment,
)
from swanlab.sdk.internal.core_python.api.project import get_or_create_project
from swanlab.sdk.internal.core_python.pkg.stream import ProgressFileWrapper as ProgressFileWrapper
from swanlab.sdk.internal.core_python.pkg.stream import get_buffer_size as get_buffer_size
from swanlab.sdk.internal.pkg import adapter
from swanlab.sdk.typings.core_python.api.experiment import InitExperimentType
from swanlab.sdk.typings.core_python.api.project import ProjectType
from swanlab.utils.experiment import generate_color, generate_name


@dataclass(frozen=True)
class PrepareExperimentStartResult:
    username: str
    project: str
    project_data: ProjectType
    experiment: InitExperimentType
    new_experiment: bool
    name: str
    color: str


def prepare_experiment_start(record: StartRecord, *, retries: Optional[int] = None) -> PrepareExperimentStartResult:
    """
    创建或恢复运行对应的项目和实验

    :param retries: 覆盖项目/实验请求的会话默认重试次数；None 使用会话默认值
    """
    project_data = get_or_create_project(
        username=record.workspace,
        name=record.project,
        public=record.public,
        retries=retries,
    )
    username, project = project_data["group"]["username"], project_data["name"]
    history_experiment_count = project_data["_count"]["experiments"]
    name = record.name or generate_name(history_experiment_count)
    color = record.color or generate_color(history_experiment_count)
    resume = adapter.resume[record.resume]

    experiment, new_experiment = api_create_or_resume_experiment(
        username,
        project,
        name=name,
        resume=resume,
        run_id=record.id,
        color=color,
        description=record.description,
        job_type=record.job_type,
        group=record.group,
        tags=list(record.tags),
        created_at=record.started_at,
        retries=retries,
    )
    if not experiment.get("name"):
        raise ApiError(
            None,
            method="POST",
            code="invalid_experiment",
            message="SwanLab online service returned an experiment without a name.",
            retryable=False,
        )

    return PrepareExperimentStartResult(
        username=username,
        project=project,
        project_data=project_data,
        experiment=experiment,
        new_experiment=new_experiment,
        name=name,
        color=color,
    )


def generate_run_online_path(result: PrepareExperimentStartResult):
    # 获取path，/:username/:project_name/:run_id
    run_id = result.experiment.get("slug", "") or result.experiment["cuid"]
    # /:username/:project_name
    project_path = result.project_data["path"]
    return f"{project_path}/{run_id}"
