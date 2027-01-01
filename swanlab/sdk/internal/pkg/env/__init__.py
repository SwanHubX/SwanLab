"""供基础模块直接读取的进程级环境开关。"""

import os

# 在 SDK 导入时读取，独立于单次运行的 settings。
DEBUG = os.getenv("SWANLAB_DEBUG", "false").lower() in ("true", "1", "yes", "on")
