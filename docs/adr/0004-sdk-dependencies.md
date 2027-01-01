# ADR 0004 · 在工厂选择后端，用协议和数据隔离 SDK 各层

状态　提议中，随 [#1934](https://github.com/SwanHubX/SwanLab/pull/1934) 审阅。

## 背景

训练、同步和数据转换都需要读取运行文件。命令层若从 Python Core 获取读写工具，使用 Go 时也会加载 Python 后端。视频转换器若通过全局 Run 获取临时目录，又会让底层转换逻辑依赖创建它的上层对象。这两种耦合都会让初始化顺序影响模块能否独立使用。

## 决策

| 责任 | 依赖方向 |
| --- | --- |
| 对外命令 | `cmd` 调用 Run 的公开方法或工厂。命令不访问 Run 内部组件，内部模块不回调命令层。 |
| 后端选择 | [运行工厂](../../swanlab/sdk/internal/context/components/core/__init__.py) 与[同步工厂](../../swanlab/sdk/internal/impl.py) 按需导入具体 Core。两个后端各自实现[协议](../../swanlab/sdk/protocol/core.py)，互不导入。 |
| 共享能力 | [运行时客户端](../../swanlab/sdk/internal/runtime_client/__init__.py) 管理会话，[运行文件存储](../../swanlab/sdk/internal/store/__init__.py) 负责记录读写。[后端枚举](../../swanlab/sdk/typings/backend.py) 可由配置工具和协议直接引用。 |
| 事件与媒体 | 事件总线传递数据，运行时不导入 Run 或上下文。Run 通过[媒体目录接口](../../swanlab/sdk/internal/context/media.py) 提供可写路径，结束、回滚或 fork 后解除绑定。转换器无需读取 Run 的私有字段。 |
| Python Core | API 层直接使用[上传流工具](../../swanlab/sdk/internal/core_python/pkg/stream.py)和共享约束，避免导入调用 API 的实验启动逻辑或指标处理模块。 |

旧客户端、存储和回调类型路径保留兼容导出。历史项目和发送逻辑由 Python Core 持有，`swanlab.deprecated` 只为这些旧入口转发调用。新增调用应使用实际定义所在的模块，避免同一进程出现两份客户端状态。

## 取舍

工厂的延迟导入把部分依赖错误推迟到选用该后端时才暴露，因此两个后端都需要启动测试。兼容导出也会增加查找实现的成本，但可以保留已有的导入路径和对象身份。

## 验证

运行 `python -m pytest -q tests/unit/sdk/test_module_boundaries.py`。[依赖检查](../../tests/unit/sdk/test_module_boundaries.py) 解析 SDK 的显式导入，包括相对导入和函数内导入，排除仅供类型检查的引用。它检查上述方向与模块环路，并在独立解释器确认 `import swanlab` 不加载任一 Core 实现。动态导入和实际回调的等待关系仍需结合[生命周期测试](0002-run-lifecycle.md)与[后端测试](0001-default-core.md)核对。
