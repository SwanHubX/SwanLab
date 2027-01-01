# ADR 0003 · 在线启动失败时保留本地记录并保护续跑历史

状态　提议中，随 [#1934](https://github.com/SwanHubX/SwanLab/pull/1934) 审阅。

## 背景

在线实验可能在登录、获取项目或读取历史摘要时遇到服务故障。训练可以先写本地，但断网期间新增的步数无法证明本地已包含云端历史。直接补传可能把记录写入错误的工作区，或与同一指标的历史步数重叠。

## 决策

[初始化流程](../../swanlab/sdk/cmd/init.py) 对 401 和 403 单独标记认证失败，网络异常、其他 HTTP 错误及无效响应也属于云端故障。本地参数、地址配置和文件错误直接抛出。云端故障按 `on_online_error` 处理，`raise` 抛错，`disabled` 停止记录，默认的 `offline` 保留本地数据。首次认证失败或登录响应格式错误时不启动后台恢复。

默认策略下，只有实际使用 Go Core 且提供了 API Key 的运行才能在故障时保持 `online`。若 `resume` 不为 `"never"`，还须在启动前已有非空本地运行文件。满足恢复条件时，SDK 关闭 `skip_store`，Go Core 先落盘，再[后台接入](../../core/internal/manager/attach.go)。否则转离线。后台对临时故障退避重试，连续三次认证失败即停止。

续跑时，Go Core [核对首条启动记录](../../core/internal/manager/resume/resume.go) 的运行 ID、项目和工作区。离线或恢复启动时省略工作区会沿用历史值，显式指定冲突的工作区会拒绝启动。后台取得云端项目后，在创建或续接实验前复核归属，允许补齐旧记录的空工作区。

后台续接已有实验时，[逐列比较](../../core/internal/metrics/resume.go) 云端摘要与断网续跑前的本地记录。云端日志行号或指标步数领先、云端列缺少本地历史、列类型冲突或断网期间补写的步数与云端历史重叠，都会阻止自动上传。校验全部通过后才更新写入下界。

## 取舍

后台发现归属或历史冲突时将云端状态标记为 `CLOUD_STATE_FAILED`，训练仍可继续写本地。`finish()` 会停止尚未完成的接入。用户可在核对归属和历史后用 `swanlab sync` 补传。

## 验证

[启动策略测试](../../tests/unit/sdk/cmd/init/test_init_e2e.py) 验证错误分类与降级。[端到端测试](../../tests/unit/sdk/internal/core_go/test_init_recover_e2e.py) 覆盖断网恢复和结束时取消重试。[Go 续跑测试](../../core/internal/manager/start_recover_test.go) 验证工作区冲突、异常摘要和稀疏步数重叠时的保护。
