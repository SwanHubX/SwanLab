# SwanLab 项目技能

在仓库根目录运行 `make skills`。需要 Make、Git、Node.js 22.20.0 或更高版本，以及 `npx`。
首次恢复需要访问 npm 和 GitHub。
技能入口为 `.agents/skills/<名称>/SKILL.md`，仅在当前检出中安装。

## 按任务选择

审查 Python SDK 时使用 [pr-review-lab](pr-review-lab/SKILL.md)，审查 Go Core 时使用
[pr-review-core](pr-review-core/SKILL.md)。跨语言改动应同时核对两侧契约。
这两项技能随仓库提供，可单独运行 `make link-skills` 在本地创建符号链接。

| 社区技能与固定来源 | 在 SwanLab 中的用法 | 许可 |
| --- | --- | --- |
| [systematic-debugging](https://github.com/obra/superpowers/tree/522986dabe61efd8bee711a6ffe30df679cf6195/skills/systematic-debugging) | 沿 SDK、进程通信和 Core 追踪故障，先复现再修复，用回归测试验证 | obra · MIT |
| [go-concurrency-patterns](https://github.com/wshobson/agents/tree/6bd882757248cbe78282d8625b61fec169bf3045/plugins/systems-programming/skills/go-concurrency-patterns) | 检查任务取消、goroutine 退出和锁竞争，用 `make core-test` 运行竞态检测 | wshobson · MIT |
| [python-testing-patterns](https://github.com/wshobson/agents/tree/6bd882757248cbe78282d8625b61fec169bf3045/plugins/python-development/skills/python-testing-patterns) | 用 pytest 参数化覆盖双后端，复用 [Mock Cloud](../../tests/unit/sdk/conftest.py) 模拟故障 | wshobson · MIT |
| [python-performance-optimization](https://github.com/wshobson/agents/tree/6bd882757248cbe78282d8625b61fec169bf3045/plugins/python-development/skills/python-performance-optimization) | 定位日志写入和序列化开销，按[基准测试指南](../../tests/benchmark/README.md)复测 | wshobson · MIT |
| [improve-codebase-architecture](https://github.com/mattpocock/skills/tree/7afa86d3a5dd96edde06ffa014e16c64e733681e/skills/engineering/improve-codebase-architecture) | 分析模块依赖、接口和可测试性，评估重构对公共 API 的影响 | mattpocock · MIT |

双后端联调前运行 `make core-bin`，再用 `uv run pytest -rs` 检查跳过原因。缺少可执行文件时，
`require_core_binary` 会跳过相关用例。排障时用仓库的 pytest 和 Go 测试流程，无需安装整套 Superpowers。

架构技能固定在自带设计术语和接口示例的版本，可单独分析代码。需要记录术语或架构决策时，
可查阅上游的[可选模板](https://github.com/mattpocock/skills/tree/7afa86d3a5dd96edde06ffa014e16c64e733681e/skills/engineering/grill-with-docs)。
上游示例仅供参考，按任务范围决定是否修改文档、访问外部服务或运行脚本。

## 恢复和更新

[Makefile](../../Makefile) 使用固定版本的 Skills CLI，按[锁文件](../../skills-lock.json)中的提交和内容摘要恢复社区技能。
本地副本由 Git 忽略。再次运行 `make skills` 会跳过匹配的副本，覆盖与锁文件不符的副本。

更新时先核对上游提交、许可、引用文件和操作范围。用 Makefile 中相同版本的 CLI 指定完整提交号生成锁记录，
保留 `--project --agent codex --copy`，同步更新上表。不要手改摘要或移除 `--frozen-lockfile`。
在干净检出中连续运行两次 `make skills`，检查七个入口均可读取、自有技能链接正确，且 Git 状态保持不变。
