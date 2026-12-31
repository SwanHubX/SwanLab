"""
@author: cunyue
@file: __init__.py
@time: 2026/3/11 12:54
@description: SwanLab 运行时类型
"""

from typing import TYPE_CHECKING, Literal, Mapping, Sequence, Union

if TYPE_CHECKING:
    from swanlab import vendor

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

仅连接类 / 服务端瞬时错误参与降级；认证与配置错误始终抛错。

* `disabled`: 服务不可用时降级为 disabled，训练继续但不记录数据。
* `offline`: 服务不可用时降级为 offline，继续本地记录。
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

WatchLogType = Literal["gradients", "parameters", "all"]
"""
`watch()` 的采集内容

* `gradients`: 采集梯度直方图，指标名为 `gradients/<模型前缀><参数名>`
* `parameters`: 采集权重直方图，指标名为 `parameters/<模型前缀><参数名>`
* `all`: 两者都采集

传 `None` 可完全不挂直方图 hook（兼容 wandb 的同名参数）。
"""

WatchModelsType = Union[
    "vendor.torch.nn.Module",
    Sequence["vendor.torch.nn.Module"],
    Mapping[str, "vendor.torch.nn.Module"],
]
"""
`watch()` 接受的模型入参：单个模型、模型序列或 `{名字: 模型}` 映射
"""

WatchPatternsType = Union[str, Sequence[str]]
"""
`watch()` 的参数名过滤模式：单个 glob 字符串或其序列，按原始参数名匹配
"""
