"""
@author: mx
@file: types.py
@time: 2026/12/7 11:35
@description: swanlab verify 的检查结果与各检查步骤共享的上下文
"""

from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING, Any, Dict, List, Literal, Optional

if TYPE_CHECKING:
    from swanlab.sdk.internal.pkg.client import Client


class CheckStatus(str, Enum):
    PASS = "pass"
    WARN = "warn"
    FAIL = "fail"
    SKIP = "skip"


class CheckSeverity(str, Enum):
    FATAL = "fatal"
    REQUIRED = "required"
    ADVISORY = "advisory"


@dataclass
class CheckResult:
    id: str
    name: str
    status: CheckStatus
    severity: CheckSeverity
    latency_ms: Optional[int] = None
    detail: str = ""
    hint: str = ""


@dataclass
class VerifyContext:
    """各检查步骤共用的连接信息，以及探针实验写入后逐步补全的实验信息。"""

    client: Optional["Client"] = None
    api_host: str = ""
    web_host: str = ""
    username: str = ""
    is_cloud: bool = False
    # 鉴权时记下的登录命令：带 --local 时凭证在当前目录的 .swanlab 下，命令也要带 --local，否则凭证写进用户目录
    login_command: str = "swanlab login"
    # 探针实验的唯一标识与写入内容
    token: str = ""
    config: Dict[str, Any] = field(default_factory=dict)
    histogram_values: Optional[List[int]] = None
    # 以下字段在探针实验写入成功之后才可用
    project: str = ""
    experiment_name: str = ""
    run_path: str = ""
    experiment_url: str = ""
    finish_time: float = 0.0
    # 以下字段在实验元数据回读成功之后才可用
    project_id: str = ""
    run_id: str = ""
    created_at: int = 0
    download_urls: List[str] = field(default_factory=list)


@dataclass
class VerifyReport:
    api_host: str
    web_host: str
    username: str = ""
    mode: Literal["auth", "full"] = "auth"
    experiment_url: str = ""
    checks: List[CheckResult] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not any(
            c.status == CheckStatus.FAIL and c.severity in (CheckSeverity.FATAL, CheckSeverity.REQUIRED)
            for c in self.checks
        )
