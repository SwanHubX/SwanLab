"""后端选择的公共标识。配置工具与协议层共用，保持单向依赖。"""

from enum import Enum


class CoreEnum(str, Enum):
    CORE_PYTHON = "CorePython"
    CORE = "Core"


class ProbeEnum(str, Enum):
    PROBE_PYTHON = "ProbePython"
    PROBE = "Probe"
