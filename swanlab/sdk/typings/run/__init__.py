"""
@author: cunyue
@file: __init__.py
@time: 2026/3/11 12:54
@description: SwanLab 运行时类型
"""

from typing import Literal

ResumeType = Literal["must", "allow", "never"]
"""
Run 恢复策略
"""

ParallelType = Literal["none", "shared"]
"""
Run 并行策略
"""

ModeType = Literal["disabled", "online", "local", "offline"]
"""
Run 运行策略
"""

OnlineErrorPolicy = Literal["disabled", "offline", "raise"]
"""
在线模式连接失败策略

启动时的服务端错误、无效响应、连接和认证失败按策略处理。本地配置错误直接抛出。

* `disabled`: 服务不可用时降级为 disabled，训练继续但不记录数据。
* `offline`: 继续本地记录，Go Core 在满足恢复条件时尝试后台接入。
* `raise`: 保持严格失败，连接异常时直接抛错。
"""

FinishType = Literal["success", "crashed", "aborted"]
"""
Run 结束策略
"""


AsyncLogType = Literal["asyncio", "threading", "spawn", "fork"]
"""
异步日志上报类型
"""

SaveType = Literal["live", "now", "end"]
"""
文件保存策略
"""
