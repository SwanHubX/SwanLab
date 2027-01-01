# ADR 0005 · SDK 控制台输出适配当前流的编码

状态　提议中，随 [#1934](https://github.com/SwanHubX/SwanLab/pull/1934) 审阅。

## 背景

在 Windows 上，Python 将标准输出接到管道或重定向到文件时，可能使用 CP1252 等编码。若输出流严格检查编码，SDK 打印保存提示中的表情符号或中文路径就可能触发 `UnicodeEncodeError`，中断训练脚本。

## 决策

[SDK 控制台](../../swanlab/sdk/internal/pkg/console/__init__.py) 在 Rich 渲染时读取当前输出流的编码。UTF-8 直接输出原文。其他编码下，SDK 在写入前逐段替换无法编码的字符，保留可表示的文字、样式和控制信息。

这项处理仅作用于 SDK 的 Rich 输出。SDK 不为此重配 `sys.stdout`，用户自己的 `print()` 和 `write()` 仍遵循原有的编码和错误处理方式。[诊断日志](../../swanlab/sdk/internal/pkg/console/log/__init__.py) 独立以 UTF-8 写入原文。

## 取舍

单字符替换能避免较长的转义序列挤占行末空间，但重定向得到的路径可能丢失字符。例如，CP1252 下的 `café/数据` 会显示为 `café/??`。需要核对完整路径时，可使用 UTF-8 输出流或查看已启用的调试日志。

## 验证

[控制台编码测试](../../tests/unit/sdk/internal/pkg/console/test_console_encoding.py) 模拟严格模式下的 CP1252 和 UTF-8 重定向，核对 SDK 提示、原始 Rich 文本和 `debug.log`，并确认用户直接向 CP1252 流写入表情符号仍会抛出编码错误。
