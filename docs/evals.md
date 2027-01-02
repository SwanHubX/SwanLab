# 用 Python 记录评估和训练关系

`swanlab.eval.init()` 在已有项目中创建一次在线评估。训练、推理、数据加载和评分由你的代码完成。请先确认服务支持评估和训练血缘，并配置有项目写入权限的账号。以下示例从 `SWANLAB_WORKSPACE`、`SWANLAB_PROJ_NAME`、`SWANLAB_API_KEY` 读取配置，私有部署还需设置 `SWANLAB_API_HOST`，网页地址不同可设 `SWANLAB_WEB_HOST`。

## 独立评估

评估通过独立的 HTTP 接口上报，无需启动训练，也不经过 Python 或 Go 训练后端。只有显式关联训练时，SDK 才会解析对应的训练身份。

用 `ev.log(data, count=None)` 记录已经算好的汇总指标，用 `ev.log_sample(data, *, sample_id, output=None, flush=False)` 记录一条样本。两者可以单独使用，也可以一起使用。

下面记录两题，一题答对，准确率是 0.5。即使当前进程在训练，省略 `run` 和 `checkpoint` 时，这次评估只关联项目和数据集。

```python
import swanlab

test = swanlab.Dataset("addition-test", path="hf://datasets/demo/addition", size=2)
with swanlab.eval.init(name="加法测试", dataset=test) as ev:
    ev.log_sample({"accuracy": True}, sample_id="q1", output=4)
    ev.log_sample({"accuracy": False}, sample_id="q2", output=8, flush=True)

if ev.status == "FINISHED":
    print(ev.eval_id, ev.summary["accuracy"].value, ev.url)
else:
    print(ev.status, ev.error, ev.last_warning)
```

正常退出 `with swanlab.eval.init(...) as ev:` 时，SDK 自动调用 `ev.finish()` 提交汇总。不使用 `with` 时，请在记录完成后显式调用 `ev.finish()`。对于没有用 `ev.log()` 指定汇总值的指标，`finish()` 只对本次评估中通过 `ev.log_sample()` 记录的有效分数求平均，跳过缺失的分数。

可在 `init` 中显式指定 `project` 和 `workspace`，或传入 `settings=swanlab.Settings(...)`。评估仅支持 `online`，使用独立会话，不启动或结束实验，也没有离线队列。私有服务的地址和密钥应配套提供。SDK 会校验所选服务与关联实验的地址，避免将训练凭据发送到其他服务。

## 用自定义 ID 续跑评估

省略 `id` 时，每次 `init` 都会创建新评估，不会沿用训练 ID。要继续同一项目中的评估，指定相同的 `id`。例如，第一次记录第一题和耗时，第二次补充第二题，并用 `log` 写入两题的全量准确率。

```python
import swanlab

test = swanlab.Dataset("addition-test")
with swanlab.eval.init(id="addition-val", dataset=test) as first:
    first.log_sample({"accuracy": True}, sample_id="q1")
    first.log({"latency_ms": 20})

if first.status == "FINISHED":
    with swanlab.eval.init(id="addition-val", dataset=test) as ev:
        ev.log_sample({"accuracy": False}, sample_id="q2")
        ev.log({"accuracy": 0.5}, count=2)
    if ev.status == "FINISHED":
        print(ev.id, ev.eval_id, ev.summary["accuracy"].value)
```

- `ev.id` 是自定义 ID，未指定时等于内部 ID `ev.eval_id`。`ev.slug` 仅表示自定义 ID，未指定时为 `None`。不同项目可使用相同的自定义 ID。
- 自定义 ID 区分大小写，保留原始空格，长度为 1 至 512 个 Unicode 字符。不能只含空白，不能为 `.` 或 `..`，不能包含 `<>:"/\|?*#%`、U+0000 至 U+001F 或 U+007F。
- 续跑会恢复 `RUNNING`，保留历史明细和已登记的指标顺序。请沿用相同的名称、训练来源、数据集和评分规则。省略 `metrics` 可追加指标，显式声明时须保持主指标不变，其余指标须已登记。定义冲突时初始化失败。
- 续跑时，自动均值不计入历史样本，`ev.summary` 只包含本次提交的汇总。上例中，第二次调用 `log` 显式覆盖自动均值，未上报的 `latency_ms` 保留原值。续跑时请给新样本分配新的 `sample_id`。

## 按 ID 查询评估和汇总

查询使用和实验相同的 `swanlab.Api()`。把工作空间、项目与自定义 ID 或内部 ID 拼成路径，传给 `api.eval()`。同一项目内查询多次时可以先取 `project`，再调用 `project.eval(id)`。两种写法共用登录会话，读取结果无需启动训练或评估。查询和命令行都沿用 `swanlab.Api` 的认证配置。切换私有服务时，请同时设置匹配的 `SWANLAB_API_HOST` 和 `SWANLAB_API_KEY`，也可以成对传入 `Api(host=..., api_key=...)` 或命令行的 `--host` 与 `--api-key`。

```python
import os
import swanlab

api = swanlab.Api()
path = f"{os.environ['SWANLAB_WORKSPACE']}/{os.environ['SWANLAB_PROJ_NAME']}"
saved = api.eval(f"{path}/addition-val")
print(saved.status, saved.slug, saved.eval_id)
for metric, result in saved.summary().items():
    print(metric, result.value, result.reported)
print(saved.samples(metric="accuracy").total)
print(saved.sample("q1", metric="accuracy").output)

project = api.project(path)
for item in project.evals(status="FINISHED", size=20):
    print(item.eval_id, item.name)
```

查询优先匹配内部 ID。自定义 ID 原样传入，不用自行编码。详情链接和逐题查询使用内部 ID。`saved.id` 是血缘节点键 `eval:<内部 ID>`，可传给 `project.lineage().neighbors(saved.id)`。

`api.evals(path)` 和 `project.evals()` 默认读取第一页，每页 20 项。可设置 `page` 和 `size`，通过 `.total` 和 `.next_page` 查看总数和下一页，或用 `all=True` 从指定页开始迭代所有后续页。可以按 `status`、`rule`、`q` 筛选，再从 `standalone=True`、`run_id` 和 `dataset_cuid` 中选择至多一种范围。

查询对象按需加载。要显式检查请求是否成功，可调用 `saved.wrapper()` 查看 `.ok` 和 `.errmsg`。`saved.summary()` 只读取服务端已有的汇总，尚未上报时返回空字典 `{}`。服务端异步写入时，评估结束后汇总或明细可能稍有延迟，稍后再查询即可。

## 一百万个结果，只上传五十条明细

```python
import swanlab

settings = swanlab.Settings(eval={"max_samples": 50})
with swanlab.eval.init(
    dataset=swanlab.Dataset("binary-test", size=1_000_000),
    settings=settings,
) as ev:
    for i in range(50):
        ev.log_sample({"accuracy": True}, sample_id=str(i))
    ev.log({"accuracy": 0.95}, count=1_000_000)

if ev.status == "FINISHED":
    print(ev.summary["accuracy"].value, ev.summary["accuracy"].reported)
```

这里假设已经在外部算出全量准确率 0.95。只需要汇总时可直接调用 `ev.log`，省去上面的循环。如果逐题调用一百万次 `ev.log_sample`，SDK 也会在明细达到上限后继续累计各指标的均值，无需自行计算平均数。

- 明细默认保留最先收到的 1000 个样本。设置 `max_samples=0` 只发汇总，`None` 不限条数。也可用环境变量 `SWANLAB_EVAL_MAX_SAMPLES` 指定非负整数。上限按样本数计算，与指标数无关。限额无效时，评估初始化返回失败并给出提示，训练仍可正常运行。
- 每次 `ev.log_sample` 使用唯一的字符串 `sample_id`，最多 64 个 UTF-8 字节。跨评估复用相同 ID 可对齐结果。SDK 只保存已接收明细的 ID 以防重复计数。达到上限后，后续纯统计样本的 ID 不再保存，重复提交这些样本会再次计数。无限制时，保存 ID 的内存随样本数增长。
- 省略 `metrics` 时，按指标在 `ev.log` 和 `ev.log_sample` 中首次出现的顺序登记，首项为主指标，最多 100 项。也可传 `metrics=["accuracy", "loss"]` 限定指标和顺序。每次可提交其中一部分。可选的 `rule="exact@v1"` 用于标识评分规则，未指定时仅并排查看结果。
- 数值用于求均值，布尔值还记录答对或答错。可用 `swanlab.eval.Score(0.8, reason="部分命中")` 加入说明，或用 `swanlab.eval.Score(None, judged="failed")` 标记评分失败。每个指标至少需一个有效数值或显式汇总。
- `ev.log` 逐指标覆盖自动均值，重复调用保留最后一次有效值。可选的 `count` 表示实际评估数量，省略时不猜测。也可用 `swanlab.eval.Aggregate(0.95, reported=1_000_000)` 为不同指标分别指定计数。
- 每项汇总可包含已评估数 `reported`、有分数的样本数 `valued`、正确数 `correct`、错误数 `incorrect`、评分失败数 `failed` 和未判定数 `unjudged`。`count` 和上述计数都必须是 0 至 `2**53 - 1` 之间的整数（含两端）。数据集大小由 `Dataset` 的 `size` 参数声明，`saved.samples(metric="accuracy").total` 只统计该指标已上传的明细条数。
- 同一样本的各个指标共享输出文本 `output`，每个指标可单独填写评分理由 `Score.reason`。两项文本各自最多 4096 个 UTF-8 字节。
- `ev.log_sample` 每次接收一条样本，SDK 自动分批发送，每批最多 100 个样本与指标组合，约 512 KiB。`flush=True` 立即发送待发明细。
- 正常退出 `with` 或调用 `finish()` 时，SDK 发送剩余明细和最终汇总，然后确认完成状态。重复调用只返回原来的结果。

## 训练期间登记资源

```python
import os
import swanlab

train = swanlab.Dataset("addition-train", path=["data/train.jsonl", "s3://demo/train/"])
test = swanlab.Dataset("addition-test")
with swanlab.init(project=os.environ["SWANLAB_PROJ_NAME"], mode="online") as run:
    swanlab.link(run, inputs=[train])
    for step, loss in [(10, 0.8), (20, 0.3)]:
        run.log({"train/loss": loss}, step=step)
        main = swanlab.Checkpoint("model", step, path=f"weights/{step}.bin")
        ema = swanlab.Checkpoint("ema", step, path=f"weights/{step}-ema.bin")
        if swanlab.link(run, outputs=[main, ema]):
            print(main.id, main.run_id, ema.id)
            with swanlab.eval.init(checkpoint=main, dataset=test, rule="exact@v1") as ev:
                ev.log_sample({"accuracy": True}, sample_id="q1")
                ev.log_sample({"accuracy": step == 20}, sample_id="q2")
            print(ev.status, ev.dataset_cuid, ev.checkpoint_id)
```

`Dataset` 和 `Checkpoint` 仅声明元数据，SDK 不打开资源文件，不上传权重。路径可指向本地文件、对象存储、Hugging Face 等，项目成员可见，请勿包含凭据或签名参数。SDK 会拒绝包含登录信息、查询参数或明显密钥赋值（如 `secret_key=...`）的路径。训练关联或创建评估时才登记资源。

- 同一项目按名称复用数据集。同一实验按步数和名称复用权重，同一步可登记多份不同名称的权重。新建评估或调用 `swanlab.link` 时，显式提供的路径和数据集大小会覆盖已有值，省略则保留，`path=[]` 清空路径。按自定义 ID 续跑时只复用已有数据集和权重，不更新路径、大小等元数据。历史关联展示最新元数据。
- `swanlab.link` 可分次调用，保留 `run.config`。后续实验可用 `inputs=[swanlab.Checkpoint(id=已有权重ID)]` 登记来自同一项目其他实验的初始权重。一次关联多个资源时，部分资源可能已成功，失败后可用相同参数重试。
- 只关联实验时传 `run=run`，有明确步数时再传 `step`。也可传 `run="实验CUID"` 引用已结束实验。Go Core 和 Python Core 在线绑定后，可用 `swanlab.eval.run_info(run).run_id` 获取服务端 CUID。显示用的 `run.id` 可能与它不同。只提供实验路径的后端需要首次联网查询，SDK 会为这次 Run 保留已确认的 CUID。后台接入尚未完成时，请等 `run.path` 可用后再关联。
- 新权重需要产出实验和步数。引用已登记权重时可省略实验和步数，服务端会补齐来源，显式传入的来源必须一致。

## 按 ID 复评并回查

将前一步打印的数据集和权重 ID 放入环境变量。此例可以在另一个进程运行。

```python
import os
import swanlab

data = swanlab.Dataset(id=os.environ["DATASET_CUID"])
weight = swanlab.Checkpoint(id=os.environ["CHECKPOINT_ID"])
with swanlab.eval.init(dataset=data, checkpoint=weight) as ev:
    ev.log({"accuracy": 1.0}, count=2)

api = swanlab.Api()
path = f"{os.environ['SWANLAB_WORKSPACE']}/{os.environ['SWANLAB_PROJ_NAME']}"
project = api.project(path)
if ev.eval_id:
    saved = project.eval(ev.eval_id)
    print(saved.status, saved.summary(), saved.samples(metric="accuracy").total)
print(project.dataset(data).paths, project.checkpoint(weight).paths)
print(project.evals(dataset_cuid=data.id).total)
graph = project.lineage(limit=200)
batch = graph.load_training()
while batch.next_page is not None:
    batch = graph.load_training(page=batch.next_page)
print(graph.coverage)
for edge in graph.neighbors(weight, role="produce").items:
    print(edge.source.name, edge.target.name)
```

也可直接使用 `api.dataset(f"{path}/{dataset_cuid}")`、`api.checkpoint(f"{path}/{checkpoint_id}")` 和 `api.lineage(path)`。数据集和权重详情的 `.evals()` 分别返回关联评估分页和权重详情中的评估预览。`graph.entities("dataset", q="addition")`、`graph.entities("checkpoint")` 返回血缘节点。要在评估中引用资源，请使用 `project.dataset(dataset_cuid).ref` 或 `project.checkpoint(checkpoint_id).ref`。

`project.lineage()` 先读取近期评估，`load_training` 每页加载 1 至 100 条训练关系，包括训练集到实验、初始权重到实验和实验到产出权重。翻页保持相同的 `size`。遇到关系重叠或初始权重冲突时，SDK 清空已加载的训练关系并抛出异常，请从第一页重新读取。`graph.coverage.complete` 表示评估列表未截断且已读取服务端报告的全部训练关系。跨页请求期间仍可能有其他人修改关系。

## 使用命令行查询

以下命令使用与 `swanlab api run` 相同的登录和 JSON 输出格式。将工作空间、项目和资源 ID 换成自己的值。各命令支持 `--host`、`--api-key` 和 `--save`，建议通过环境变量提供密钥。

```bash
swanlab api eval info team/demo/addition-val
swanlab api eval list team/demo --standalone --status FINISHED -n 1 -s 20
swanlab api eval summary team/demo/addition-val --save scores.json
swanlab api eval samples team/demo/addition-val --metric accuracy --judged incorrect
swanlab api eval sample team/demo/addition-val --sample-id q1 --metric accuracy
swanlab api dataset info team/demo/DATASET_CUID
swanlab api checkpoint info team/demo/CHECKPOINT_ID
swanlab api project lineage team/demo --limit 200
```

## 处理失败

主动查询失败会抛出异常，便于区分读取失败和空结果。上报操作同步执行，调用方会等待响应或超时。参数错误、认证和网络故障会产生脱敏提示，训练和推理可继续。资源声明或评估初始化失败时可查看 `.error`，初始化失败仍可进入 `with`。`ev.log` 和 `ev.log_sample` 返回 `True` 表示 SDK 已接收数据。评估运行期间传入无效参数时，方法返回 `False` 并增加 `ev.dropped`，具体提示见 `ev.last_warning`。业务代码在 `with` 内抛出的异常和中断原样传出。

同一请求的自动重试复用 ID 和数据。完成请求回执丢失时，SDK 会回查状态。若回查也失败，本地可能显示 `FAILED`，远端已是 `FINISHED`。此时请保留 `ev.eval_id` 回查，SDK 不会发送相反的状态。
