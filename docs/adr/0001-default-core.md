# ADR 0001 · 默认使用 Go Core，保留 Python 后端

状态　提议中，随 [#1934](https://github.com/SwanHubX/SwanLab/pull/1934) 审阅。

## 背景

Go Core 能在独立进程中处理记录落盘、上传和断网恢复。训练环境的操作系统、处理器架构和可执行权限各不相同。切换默认实现后，用户仍应能在没有 Go 工具链或没有匹配二进制的环境中安装 SDK 并记录实验。

## 决策

[构建钩子](../../hatch_build.py) 按平台标签将对应的 `swanlab-core` 编入 wheel。发布覆盖 Linux 的 glibc 和 musl 环境、Windows、macOS，各提供 x86-64 与 ARM64 两种架构。安装工具按兼容标签选包。通用 wheel 与源码发行包均不携带二进制。

训练和同步默认选择 Go Core，Probe 仍默认使用 Python。用户可在导入前设置 `SWANLAB_REQUIRE=core_python`，或在初始化前调用 [`swanlab.require("core_python")`](../../swanlab/sdk/cmd/require.py)。使用 `"core"` 可切回 Go。选择对当前进程生效。

[后端工厂](../../swanlab/sdk/internal/context/components/core/__init__.py) 优先使用 `SWANLAB_CORE_BINARY` 指定的路径，未指定时检查包内文件。文件缺失或不可执行时回退到 Python，同一进程只告警一次。`disabled` 模式跳过二进制定位和进程启动。已选定 Go 后发生的进程启动或通信错误不触发这项回退。

## 取舍

平台包体积更大，发布时需要维护多种构建产物。[本地通信](../../swanlab/sdk/internal/core_go/rpc/channel.py) 通过标准库 HTTP/1.1 传输 Protobuf，运行时无需安装 `grpcio`。回退到 Python 后仍可记录实验，但无法共享 Go 进程或使用其后台接入能力。

## 验证

[切换测试](../../tests/unit/sdk/cmd/test_require.py) 和[工厂测试](../../tests/unit/sdk/internal/context/components/core/test_create_core.py) 覆盖默认选择、显式切换及缺失执行权限。[通道测试](../../tests/unit/sdk/internal/core_go/rpc/test_channel.py) 在独立解释器中检查导入时未加载 gRPC。对已有发布产物运行 [`bash scripts/build_release.sh --verify-only`](../../scripts/build_release.sh)，检查版本、标签、二进制和执行位，并核对源码重建后的 Python 文件清单。
