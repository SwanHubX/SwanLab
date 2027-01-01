# ADR 0003 · 在线故障处理与续跑历史保护

## 背景

在线训练需要在服务中断时保留记录，也要避免恢复后把记录写进错误的实验。断网期间本地步数继续增长，单看最新步数无法判断断网前是否已与云端对齐。

## 决策

Python Core 提供进程内的基础实现。Go Core 是默认的增强实现，增加了后台接入、运行文件续写、跨重启历史校验和断点补传。两者独立实现 [CoreProtocol](../../swanlab/sdk/protocol/core.py)，由[后端工厂](../../swanlab/sdk/internal/context/components/core/__init__.py)选择。共同协议约定了操作和返回结果，重试与恢复能力由实现决定。

例如，使用 API Key 启动新实验，登录持续返回 HTTP 502。默认策略下，Python Core 转为 `offline`，训练结束后可手动同步。Go Core 保持 `online`，先写本地，服务在训练结束前恢复时可以自动补传。若因二进制不可用而[回退到 Python](0001-core-backend-selection.md)，本次运行按 Python Core 的规则处理。

### 两端共用的启动规则

[`on_online_error`](../../swanlab/sdk/cmd/init.py) 只控制 `swanlab.init(mode="online")` 遇到云端故障时的行为。显式调用 [`swanlab.login()`](../../swanlab/sdk/cmd/login.py)、已接入后的上传和退出各有独立的错误处理规则。

| 策略 | Python Core | Go Core |
| --- | --- | --- |
| `"offline"`（默认） | 转为离线，后续只记录到本地 | 符合恢复条件时保持在线并尝试后台接入，否则转为离线 |
| `"disabled"` | 禁用记录，没有可供补传的新数据 | 同左，不启动后台接入 |
| `"raise"` | 抛出异常，`init()` 不返回 Run | 同左，不启动后台接入 |

进入离线模式或后台恢复时，SDK 关闭 `core.skip_store`，确保本次运行有本地存储。若切换模式后仍无法启动，SDK 抛出异常并清理启动资源。

| 首次启动遇到的错误 | 两端的处理原则 |
| --- | --- |
| 缺少凭据且无法交互登录、地址配置无效、强制续跑缺少 ID、目录不可写或本地文件身份不符 | 直接抛错。先检查参数、文件权限和实验归属 |
| 登录或启动最终确认 401、403 | 按策略降级或抛出 `AuthenticationError`，首次认证失败不进入后台恢复。检查 API Key、工作区和项目权限 |
| SDK 首次登录返回 2xx，但正文无法解析，或 `sid`、`expiredAt`、`userInfo.username` 无效 | 按策略降级或抛错，不启动后台接入。检查服务地址和网关响应。登录异常可能包装了网络或解析错误，[分类时检查底层原因](../../swanlab/sdk/internal/pkg/client/__init__.py) |
| 连接中断、超时、未处理的非认证 HTTP 错误、项目或实验响应缺少必需字段、摘要格式错误 | 交给启动策略。采用默认策略时，按下文各后端的恢复规则执行 |

相同的状态码在不同请求中含义不同。[Python 实验接口](../../swanlab/sdk/internal/core_python/api/experiment.py)和 [Go 实验接口](../../core/internal/api/api.go)都要保护已有实验。

- **项目查询返回 404** 时尝试创建项目并重新查询。新建项目的接口返回 404 时，可以尝试兼容接口。
- **`resume="must"` 查询实验返回 404 或无效内容** 时，本次尝试不提交创建请求。HTML、数组、空对象都不能证明实验存在。按启动策略处理，转为离线后不能认为已续接云端实验。
- **强制续跑预检查通过，提交却返回 201** 时，服务端可能已经创建了空实验。同步启动直接抛错，后台接入则标记失败。两种情况均停止自动重试和上传，SDK 不自行删除该实验。
- **允许新建时返回 201** 可使用上报的创建时间。已有实验返回 200 却缺少创建时间时，重新向服务端查询，避免用当前时间替代历史时间。摘要中重复的指标名、越界步数或错误对象不能作为有效历史。

## Python Core

[Python Core](../../swanlab/sdk/internal/core_python/core.py) 在训练进程中运行。它使用进程内的上传线程，不需要独立的可执行文件。写入 Core 时发生异常，协议层记录错误。已交付给上传线程的记录由线程单独处理网络重试。

### 启动与续跑

- 首次登录、项目和实验初始化对可重试请求采用[有限重试](../../swanlab/sdk/internal/pkg/client/session.py)，每个请求最多重试两次。请求结束后按[启动错误分类](../../swanlab/sdk/internal/core_python/pkg/errors/__init__.py)返回结果。例如 400、408、422、429 和 5xx 都可触发启动降级。
- 转为 `offline` 后，`run.mode` 保持 `"offline"`，网络恢复也不会在该 Run 中重新接入。保存运行目录，待连接恢复后手动同步。
- 可以在新日志目录中按 ID 续接已有云端实验。SDK 读取云端摘要，恢复指标步数和终端日志行号。显式指定的目录已有 `run-*.swanlab` 时，Python Core 无法追加写入，启动会报错。此时可换新目录续接云端实验，原目录中的未上传记录仍需单独核对。

### 运行期上传与退出

[上传线程](../../swanlab/sdk/internal/core_python/transport/worker/__init__.py)只处理已经接入的实验。以下规则针对[普通指标和日志上传](../../swanlab/sdk/internal/core_python/api/upload.py)。

| 结果 | 处理 |
| --- | --- |
| 网络异常、超时或 5xx | 保留待上传记录并退避重试，默认从 1 秒开始，带随机抖动，单次最多等待 10 秒 |
| 4xx，包括 401、403、408 和 429 | 按[确定性失败](../../swanlab/exceptions.py)处理，对应记录不再重投，后续批次继续 |
| 指标服务返回 202 | 通用 HTTP 客户端按成功处理。若服务端用 202 表示会话失效、数据未写入，Python Core 无法识别这次拒收 |

`finish()` 通知上传线程排空积压。提交结束记录失败时仍进入确认阶段以回收资源。正常排空后，SDK 上报实验终态。终态上报失败时，本地有完整记录才能据此恢复。开启 `skip_store` 且没有落盘时，云端终态可能未确认，也没有本地副本可供补传。

## Go Core

[Go Core](../../swanlab/sdk/internal/core_go/core.py) 在独立进程中运行。多个训练进程可以共享同一个 Core 进程。SDK 通过本地通信提交批次，可携带幂等键。写入失败时，[消费者](../../swanlab/sdk/internal/run/components/consumer/__init__.py)依据结构化错误决定重试、拆批或终止该批。批次幂等键用于 SDK 与 Core 之间的重投，无法保证云端已逐条入库。

### 启动与后台接入

Go Core 启动前已选定后端。进程拉起或本地通道初始化失败时直接报错。[运行启动请求](../../swanlab/sdk/internal/core_go/config/errors.py)收到 `UNAUTHENTICATED` 时按认证失败处理，收到 `UNAVAILABLE` 或 `DEADLINE_EXCEEDED` 时交给启动策略。

[鉴权探测](../../core/internal/client/auth.go)返回 401、403、404，或 200 但用户信息无效时，Go Core 会尝试兼容的 Cookie 登录。若登录成功，仍可继续在线运行。认证失败次数按完整接入尝试计算，单次探测返回 401 不会直接消耗一次失败额度。

进入[后台接入](../../core/internal/manager/attach.go)需要同时满足以下条件。

1. 实际使用 Go Core，已配置 API Key，使用默认的 `on_online_error="offline"`。
2. 新实验使用 `resume="never"`。其他续跑策略需要在首次启动 Core 之前就有非空且可复用的本地运行文件。首次尝试生成的文件不能作为续跑依据。
3. 失败来自可交给后台处理的云端请求。首次认证失败、SDK 登录响应无效或交互式登录引导失败时，直接按策略降级或抛错。

等待接入时，训练继续写本地。`run.mode` 仍为 `"online"`，但 `run.path` 和 `run.url` 在接入成功前会抛出 `ValueError`。

| 后台接入结果 | 下一步 |
| --- | --- |
| 主服务健康检查失败 | 等待服务恢复，随机错开重连时间。仅指标服务不可用时仍可绑定实验 |
| 网络中断、请求超时、429、5xx | 默认从 0.5 秒开始指数退避，单次最多等待 30 秒。较长的 `Retry-After` 可延长等待，仍受上限约束 |
| 最终认证失败 401 或 403 | 连续三次后停止。中间出现其他可重试错误会重置认证失败计数 |
| 其他 4xx、协议错误、归属或历史冲突 | 停止自动接入，标记 `CLOUD_STATE_FAILED`，保留本地记录。例如 HTTP 408 在此阶段停止重试，本机请求超时则继续重试 |

### 断网续跑和跨重启保护

Go Core 可以通过 `run.dir` 复用未完成的运行目录。先[核对首条启动记录](../../core/internal/manager/resume/resume.go)中的运行 ID、项目和工作区。离线或恢复启动时省略工作区会沿用历史值。后台取得云端项目后，在创建或续接实验前复核归属，允许补齐旧记录中的空工作区。

正常联网续跑可以按云端摘要推进步数。断网时若已接受新记录，SDK 必须先[逐列核对](../../core/internal/metrics/resume.go)断网前的历史和断网期间的新写入。云端存在本地原先没有的列、列类型冲突、云端日志行号或某列步数领先、补写的步数与云端历史重叠，都会阻止自动补传。

- 本地 `loss` 写到第 3 步，云端已到第 4 步。即使断网期间又写入第 5、6 步，也不能据此证明第 4 步的历史一致。
- 本地只有第 1、3 步，云端已到第 3 步。断网补写第 2 步会落在云端已有范围内，比较最大步数会漏掉这次冲突。

Go Core 在断网续跑接受新记录前，将[原始文件边界](../../core/internal/manager/resume/recovery.go)原子写入 `run-*.swanlab.recovery.json`。该文件标记断网前的历史，上传断点标记上传器已处理完的连续记录。重启时在同一次文件扫描中校验序号和偏移，使用最后一个有效边界还原各列步数和日志行号。边界损坏且上传断点无效时，从文件头核验。普通联网重启和再次断网重启都要复查，校验通过后才解除保护。没有恢复标记的旧文件无法追溯过去的断网边界。

### 运行期上传与退出

已接入后的[上传重试](../../core/internal/uploader/dispatch.go)独立于后台接入。连续三次认证失败的上限只适用于后台接入。普通指标和日志按以下规则处理。

| 结果 | 处理 |
| --- | --- |
| 网络异常、请求超时、429、5xx | 保留记录并退避重试，默认从 1 秒开始，带随机抖动，单次最多等待 10 秒 |
| 鉴权兼容处理后仍返回 401、403，或返回其他非 429 的 4xx | 告警并停止重投对应记录，后续批次继续 |
| 指标服务返回 202 | 指标写入只接受 HTTP 200。202 视为服务端未写入，记录 `session_rejected` 并停止重投对应记录。排查时检查 Core 诊断日志 |
| 站点健康检查发现服务不可用 | 有可靠本地副本时暂停上传，恢复后补传。仅出现写入失败告警时仍继续重试。开启 `skip_store` 或本地存储出错时，不依赖本地副本暂停上传 |

[`finish()`](../../core/internal/manager/finish.go)先提交结束记录并完成本地收尾。接入仍在等待时，停止后台接入并保留本地记录。已经接入时，等待积压补传和上传排空，再上报终态。若提交结束记录最终失败，SDK 跳过确认阶段并关闭 Core。

## 取舍与恢复

- 需要在训练开始前确认原实验存在时，提供实验 ID，同时指定 `resume="must"` 和 `on_online_error="raise"`。
- 两端已接入后的上传排空都没有默认总超时，持续断网可能使 `finish()` 一直等待。SDK 对提交结束记录和确认完成[分别最多调用三次](../../swanlab/sdk/internal/run/finish_retry.py)，仅在本次调用产生新的可重试错误时重试，间隔 1 秒。此限制不约束上传轮数和整个退出耗时。
- 上传进度和断点可能包含已经停止重试的记录。指标服务返回 202 后，两端仍可能显示 `Upload complete`，实验也可能进入 `FINISHED`。这两项分别表示上传队列已处理完、实验终态已更新。需要验证数据完整性时，按实验 ID 读回关键指标的步数、值和日志。
- 接入失败或终态未确认时，保留整个运行目录。检查凭据、工作区、实验 ID 和云端历史，确认本地副本完整且没有冲突后，再执行 `swanlab sync <运行目录>`。若没有落盘或本地文件写入失败，无法保证补回缺失记录。

## 验证

| 范围 | 测试 |
| --- | --- |
| 共用启动策略和退出重试 | [SDK 初始化](../../tests/unit/sdk/cmd/init/test_init_e2e.py)、[SDK 收尾](../../tests/unit/sdk/internal/run/test_finish_retry.py) |
| Python Core 的实验校验、启动失败和终态上报 | [实验接口](../../tests/unit/sdk/internal/core_python/api/test_experiment.py)、[运行生命周期](../../tests/unit/sdk/internal/core_python/test_core_python.py) |
| Go Core 的兼容登录、状态分类及强制续跑 | [鉴权协商](../../core/internal/client/auth_legacy_cookie_test.go)、[重试分类](../../core/internal/client/errors_test.go)、[实验接口](../../core/internal/api/api_test.go) |
| Go Core 的后台接入、运行期暂停与退出 | [后台接入](../../core/internal/manager/attach_test.go)、[站点健康](../../core/internal/manager/health_test.go)、[Go 收尾](../../core/internal/manager/finish_test.go) |
| Go Core 的跨重启冲突保护与历史更正后的恢复 | [SDK 端到端](../../tests/unit/sdk/internal/core_go/test_init_recover_e2e.py)、[Go 续跑](../../core/internal/manager/start_recover_test.go)、[边界校验](../../core/internal/manager/resume/recovery_test.go) |
