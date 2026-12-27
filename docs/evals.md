# 用 Python 记录评测和训练关系

`swanlab.init()` 启动训练实验。`swanlab.eval.init()` 单独记录一次评测。两者可以同时运行，分别结束。训练、推理、保存模型和计算分数由你的代码完成。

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

## 训练期间评测

在线评测需要服务端支持评测接口。先配置训练所需的账号和服务地址。下面沿用上面的 `rows` 和 `test`，在测试项目中创建一个训练实验并比较两个步数。示例值可以替换成模型实际输出。

```python
train = swanlab.Dataset("addition-train", "v1", rows=[
    {"id": "t1", "input": "1 + 1", "target": 2},
])
with swanlab.init(project="addition-demo", config={"lr": 0.01}) as run:
    swanlab.link(run, inputs=[train])
    for step, loss, answers in [(10, 0.8, [4, 8]), (20, 0.3, [4, 7])]:
        run.log({"train/loss": loss}, step=step)
        weight = swanlab.Checkpoint("adder", step=step, path=f"weights/{step}.bin")
        if not swanlab.link(run, outputs=[weight]):
            continue

        with swanlab.eval.init(
            checkpoint=weight, dataset=test, rule="exact@v1", metrics=["accuracy"]
        ) as ev:
            for row, answer in zip(rows, answers):
                ev.log(row["id"], scores={"accuracy": answer == row["target"]}, output=answer)
        print(ev.status, ev.run_id, ev.checkpoint_id, ev.url, ev.error)
```

- `link` 可多次调用，支持多个训练数据集、一个初始化权重和不同步数的输出权重。重复声明相同资源会复用已有关系。若配置同步报错，`link` 返回 `False`。此时内存中可能已包含该声明，可再次调用 `link` 重试。重试成功后，输出权重才会绑定到实验。只有显式调用 `link` 才会更新 `run.config`，继续沿用训练本身的保存和同步方式。
- 权重路径是项目成员可见的元数据，SDK 不读取或上传权重文件。请使用不带凭据或签名参数的路径。服务端在创建评测时登记权重，`ev.checkpoint_id` 是登记后的 ID。再次登记同一实验、同一步数的权重可能更新名称和路径。
- 如果只需关联实验和步数，可直接传 `run=run, step=20`，省略 `checkpoint` 和 `link`。也可传 `run_id` 指定已结束的实验。这里需要服务端实验 CUID。内置 Python Core 完成在线绑定后，可用 `swanlab.eval.run_info(run).run_id` 取得它。`run.id` 是显示用 ID。其他 Core 若未暴露服务端身份，请用已有的实验 CUID 或已登记的权重 ID。
- 训练关系保存在 `swanlab_lineage_v1` 配置字段中，按当前进程可见的声明合并。服务端按完整配置快照更新，请让一个进程负责更新同一实验。配置中的关系声明上限为 32 KiB。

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

已登记权重的来源实验和权重步数由服务端查询确定。若同时提供 `run_id`，它须与来源实验一致。可另传 `step` 指定这次评测发生的步数。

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

`log()` 返回 `True` 表示已接收，部分记录可能仍在内存。逐题数据每批最多 100 个样本与指标组合，约 512 KiB。包含媒体的记录立即发送。`flush()` 仅发送逐题数据。`finish()` 确认逐题和全部指标汇总写入后才请求完成。网络操作同步执行，连接异常时会短暂停顿。

资源声明失败可查看对象的 `.error`。初始化失败仍可进入 `with`，后续写入返回 `False`。无效的 `log` 或 `report` 调用会增加 `ev.dropped`，具体提示见 `ev.last_warning`。同一类提示每 60 秒最多打印一次。用户在 `with` 内抛出的业务异常和中断原样传出。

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
    scan = graph.scan_runs()
    while scan.next_page is not None:
        scan = graph.scan_runs(page=scan.next_page)
    print(graph.coverage, graph.conflicts)
```

`api.lineage()` 先读取最近的评测及其关联资源。`scan_runs()` 按页补充训练声明。若评测窗口截断、部分声明无效或资源归属冲突，`graph.coverage.complete` 会是 `False`。上报对象提供本地属性 `ev.summary`，查询对象的 `saved.summary()` 每次从服务端读取。
