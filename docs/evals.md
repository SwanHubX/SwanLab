# 用 Python 记录评测和训练关系

`swanlab.eval.init()` 可以直接在项目中记录评测，无需调用 `swanlab.init()` 启动训练实验。也可以在训练期间评测，分别结束训练和评测。训练、推理、保存模型和计算分数由你的代码完成。

旧版 SDK 可能没有 `swanlab.eval`、`swanlab.link` 和血缘查询接口。在线示例还需要服务端支持独立评测和训练血缘。旧版服务可能只接受关联训练实验和步数的评测。请先确认 SDK 和服务端都支持所需功能。

## 先在本地试一次

下面的示例只用内存，无需账号。两题中答对一题，输出的准确率是 `0.5`。

```python
import swanlab

rows = [
    {"id": "q1", "input": "2 + 2", "target": 4},
    {"id": "q2", "input": "3 + 4", "target": 7},
]
test = swanlab.Dataset("addition-test", "v1", rows=rows)

with swanlab.eval.init(
    mode="local", dataset=test, rule="exact@v1", metrics=["accuracy"]
) as ev:
    for row, answer in zip(rows, [4, 8]):
        ev.log(row["id"], scores={"accuracy": answer == row["target"]}, output=answer)

if ev.finish():
    print(ev.summary["accuracy"].value)
print(ev.status, ev.dropped, ev.error or ev.last_warning)
```

正常退出 `with` 会自动结束评测。再次调用 `finish()` 只返回原来的结果。使用 `mode="local"` 时，SDK 不登录、不发送评测数据，也不创建本地评测文件。

## 在已有项目中独立评测

在支持独立评测的服务上选择一个有写入权限的项目。下面直接记录两道题的结果。请先设置工作空间、项目名、服务地址和密钥的环境变量。

```python
import os
import swanlab

connection = dict(
    workspace=os.environ["DEMO_WORKSPACE"],
    project=os.environ["DEMO_PROJECT"],
    host=os.environ["SWANLAB_API_HOST"],
    api_key=os.environ["SWANLAB_API_KEY"],
)
test = swanlab.Dataset("addition-test", "v1", rows=[
    {"id": "q1", "input": "2 + 2", "target": 4},
    {"id": "q2", "input": "3 + 4", "target": 7},
])
with swanlab.eval.init(
    **connection, dataset=test, rule="exact@v1", metrics=["accuracy"]
) as ev:
    ev.log("q1", scores={"accuracy": True}, output=4)
    ev.log("q2", scores={"accuracy": False}, output=8)

print(ev.eval_id, ev.status, ev.error)
if ev.finish():
    with swanlab.eval.Client(**connection) as api:
        saved = api.evaluation(ev.eval_id)
        print(saved.summary()["accuracy"].value)
        print(api.evaluations(standalone=True).total)
```

在线评测需要数据集版本、评分规则和指标。省略实验、权重和步数时，即使当前进程正在训练，评测也只关联项目和数据集。此时 `run_id`、`run_name`、`step` 和 `checkpoint_id` 均为 `None`。项目查询 `api.evaluations()` 包括全部评测，传 `standalone=True` 只查独立评测，传 `run_id` 则只查对应实验，两种筛选条件互斥。

`Dataset` 和 `Checkpoint` 的构造函数只在内存中描述资源。服务端在训练上报或创建评测时登记相关资源。新权重须指定产出它的实验，单独的 `step` 也需要实验或已登记权重。

## 训练期间评测

在线评测需要服务端支持评测接口。先配置训练所需的账号和服务地址。下面沿用本地示例中的 `rows` 和 `test`，在测试项目中创建一个训练实验并比较两个步数。示例值可以替换成模型实际输出。

```python
train = swanlab.Dataset("addition-train", "v1", rows=[
    {"id": "t1", "input": "1 + 1", "target": 2},
])
with swanlab.init(project="addition-demo", config={"lr": 0.01}) as run:
    swanlab.link(run, inputs=[train])
    for step, loss, answers in [(10, 0.8, [4, 8]), (20, 0.3, [4, 7])]:
        run.log({"train/loss": loss}, step=step)
        weight = swanlab.Checkpoint("adder", step=step, path=f"weights/{step}.bin")
        if swanlab.link(run, outputs=[weight]):
            print("已登记权重", weight.id)
            target = {"checkpoint": weight}
        else:
            target = {"run": run, "step": step}

        with swanlab.eval.init(
            **target, dataset=test, rule="exact@v1", metrics=["accuracy"]
        ) as ev:
            for row, answer in zip(rows, answers):
                ev.log(row["id"], scores={"accuracy": answer == row["target"]}, output=answer)
        print(ev.status, ev.run_id, ev.checkpoint_id, ev.url, ev.error)
```

仅记录训练关系时，调用 `swanlab.link` 即可，无需启动评测。使用在线训练实验的创建者账号，并确保有项目写入权限。SDK 将训练集版本、初始权重和产出权重逐项上报给服务端，保留原有的 `run.config`。

- 一个实验可以使用多个训练集版本、一个初始权重，产出多个不同步数的权重。给后续实验指定初始权重时，可用 `swanlab.link(child, inputs=[swanlab.Checkpoint(id=weight.id)])`。权重必须来自同一项目的其他实验。
- 登记权重成功后即可读取 `weight.id` 和 `weight.run_id`。路径是项目成员可见的元数据，SDK 不读取或上传权重文件。请勿在路径中包含凭据或签名参数。
- 同一资源可以重复上报。服务端复用已有关系，拒绝冲突的版本摘要、同一步数的不同权重或对已有初始权重的覆盖。一次调用中的部分资源可能已经登记成功。网络中断后可用相同参数重试，遇到冲突请先查询已有关系。
- 服务端不支持训练血缘接口、权限不足或上报失败时，`link` 返回 `False` 并给出提示。示例在登记权重失败后仍按实验和步数评测，已登记的权重也可以直接用于评测。

只关联实验时，传 `run=run` 即可。需要指出训练步数时再传 `step=20`。也可传 `run_id` 指定已结束的实验。这里需要服务端实验 CUID。内置 Python Core 完成在线绑定后，可用 `swanlab.eval.run_info(run).run_id` 取得它。`run.id` 是显示用 ID。其他 Core 若未暴露服务端身份，请用已有的实验 CUID 或已登记的权重 ID。

## 在另一个进程中复评

复用前一步登记的权重和数据集版本，无需创建训练实验。把示例项目所属的工作空间、权重 ID、服务地址和密钥放进环境变量。此处用已算好的准确率演示只上报汇总的情况。

```python
import os
import swanlab

connection = dict(
    workspace=os.environ["DEMO_WORKSPACE"],
    project="addition-demo",
    host=os.environ["SWANLAB_API_HOST"],
    web_host=os.getenv("SWANLAB_WEB_HOST"),
    api_key=os.environ["SWANLAB_API_KEY"],
)
weight = swanlab.Checkpoint(id=os.environ["CHECKPOINT_ID"])
with swanlab.eval.init(
    **connection,
    checkpoint=weight,
    dataset=swanlab.Dataset("addition-test", "v1"),
    metrics=["accuracy"],
    rule="exact@v1",
    aggregation="manual",
    record="summary",
) as ev:
    ev.report({"accuracy": 1.0})

print(ev.eval_id, ev.status, ev.error)
```

`host` 接受 HTTP(S) 服务地址，允许带末尾的 `/api`。网页地址不同时请另设 `web_host`。独立密钥在没有指定服务、环境地址或私有训练上下文时默认使用 SwanLab 公共云。私有化环境请显式提供地址。

`client` 和 `api_key` 二选一。两者都省略时优先使用当前训练客户端，再尝试环境变量。`SWANLAB_API_KEY` 只能用于 `SWANLAB_API_HOST` 指定的服务，未设置服务地址时仅用于默认公共云。需要连接其他服务时，请同时显式传入 `host` 和 `api_key`。使用训练客户端的密钥时，SDK 在相同地址创建独立内存会话，训练先结束也能继续上报。权重所属服务、选用的客户端和凭据目标地址发生冲突时，SDK 会停止上报。

仅传已登记的权重 ID 时，服务端会补全来源实验和权重步数。若同时提供 `run_id` 或 `step`，须与权重的来源实验或步数一致。

## 选择记录方式

| 参数 | 行为 |
| --- | --- |
| `metrics`、`rule` | 按顺序声明 1 至 100 个唯一指标，首项为主指标。评分规则写成 `名称@版本`。每次 `log` 提交该题所有指标。 |
| `aggregation="mean"` | 默认按指标求均值。每题只接受首次有效上报，保留已接收的样本 ID 和累计值。布尔值同时表示答对或答错，数字只表示得分。 |
| `aggregation="manual"` | 通过 `report` 分次提交外部计算的汇总值，同一指标保留结束前最后一次有效值。可用 `swanlab.eval.Aggregate(0.75, reported=4)` 提供计数。逐题更正按样本和指标覆盖。 |
| `record="outputs"` | 默认记录逐题分数和明确传入的输出。使用 `media={"output": ["example.png"]}` 发送附件，可用 `input`、`output`、`reason` 三个位置分别指定图片、音频或视频。SDK 不自动上传数据集原始输入和目标。 |
| `record="scores"` | 只记录逐题分数和判定，省略输出和媒体。 |
| `record="summary"` | 只发布汇总。均值模式仍逐题 `log`，手动模式只调用 `report`。 |

`Dataset` 的每行包含 `id`、`input` 和可选的 `target`。样本 ID 是不含控制字符的非空字符串，最多 64 个 UTF-8 字节。跨评测使用相同 ID 可以对齐逐题结果。传入 `rows` 后，SDK 保存内存快照，按 ID 排序，对规范 JSONL 清单计算 SHA-256。

大数据集可使用 `swanlab.Dataset(name, version, size=count, digest=manifest_sha256)`，由应用流式读取数据。摘要是清单的 64 位小写十六进制 SHA-256。省略摘要和行数据时，只能在本地计算或引用项目内已登记的版本。

## 判断上报结果

`log()` 返回 `True` 表示已接收，部分记录可能仍在内存。逐题数据每批最多 100 个样本与指标组合，约 512 KiB。包含媒体的记录立即发送。`flush()` 仅发送逐题数据。`finish()` 确认逐题和全部指标汇总写入后才请求完成。

`link`、评测初始化、批量发送和结束时的网络操作均同步执行，调用方会等待响应或超时。上报遇到常规参数错误或网络故障时，SDK 给出脱敏提示，不向调用方抛出这些异常，训练和推理代码可以继续执行。资源声明或评测初始化失败可查看对象的 `.error`。初始化失败仍可进入 `with`，后续写入返回 `False`。无效的 `log` 或 `report` 调用会增加 `ev.dropped`，具体提示见 `ev.last_warning`。同一类提示每 60 秒最多打印一次。用户在 `with` 内抛出的业务异常和中断原样传出。

每次新的在线 `init` 生成新的评测 ID。同一请求的自动重试沿用原 ID 和数据。创建回包确认了本次评测的身份后，若权重详情请求超时或服务端已有的数据集大小与声明不符，SDK 会尝试将该评测标记为 `FAILED`。身份不符时不会改写状态。若完成请求的回执丢失，SDK 会回查状态。回查也失败时，本地显示 `FAILED`，远端可能已经是 `FINISHED`。SDK 不再向服务端发送相反的状态。请保留 `ev.eval_id`，按下面的方式回查，以服务端结果为准。评测没有本地持久化队列，退出进程后无法自动续传。

## 查询项目与血缘

沿用独立复评示例中的 `connection`、`weight` 和 `ev`。主动查询失败会抛出异常，可据此区分读取失败和空结果。单独的查询客户端可在没有训练实验的进程里使用。

```python
with swanlab.eval.Client(**connection) as api:
    if ev.eval_id:
        saved = api.evaluation(ev.eval_id)
        print(saved.status, saved.summary())
        samples = saved.samples(metric="accuracy", page=1, size=20)
        if samples.items:
            print(saved.sample(samples.items[0].sample_id, metric="accuracy").output)
    print(api.checkpoint(weight).run_id)
    dataset = api.dataset("addition-test", "v1").ref
    page = api.evaluations(page=1, size=20)
    print(page.total, page.next_page)

    graph = api.lineage(limit=200)
    batch = graph.load_training()
    while batch.next_page is not None:
        batch = graph.load_training(page=batch.next_page)
    print(graph.coverage)
    for edge in graph.neighbors(weight, role="produce").items:
        print(edge.source.name, edge.target.name)
```

`api.lineage()` 先读取最近的评测和相关资源。即使项目还没有评测，也可调用 `graph.load_training(page=1, size=20)` 分页加载训练关系。每页支持 1 至 100 条。翻页时请保持相同的 `size`。页大小或服务端关系总数变化时，SDK 会清除先前加载的训练关系，`batch.next_page` 指向首个未加载页。若不同页包含相同主关系，或同一实验出现多个初始权重，SDK 会清空已加载的训练关系并抛出 `ValueError`。请从第一页重新加载。

`batch.loaded` 和 `batch.total` 按训练关系计数，包括训练集版本到实验（`train`）、初始权重到实验（`init`）和实验到产出权重（`produce`）。服务端还会返回数据集到版本、来源实验到初始权重等关联信息。SDK 按服务端 ID 合并重复的节点和边。

`graph.coverage.complete` 为 `True` 表示评测列表未截断，且已读到服务端报告的全部训练关系。分页请求在不同时间执行，期间发生的修改仍可能影响结果。需要核对最新关系时，请重新调用 `api.lineage()` 并加载各页。

`graph.neighbors(weight)` 只查询已加载的图。可传入经 `swanlab.link` 成功登记的权重，也可传入 `swanlab.Checkpoint(id=...)`。未登记的权重缺少服务端 ID，查询会抛出 `ValueError`。

`graph.entities("dataset_version", q="addition")` 和 `graph.entities("checkpoint")` 可分页查找项目中已登记的资源。上报对象的 `ev.summary` 保存在内存中，查询对象的 `saved.summary()` 每次从服务端读取。
