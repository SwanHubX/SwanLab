# 评测（Eval）SDK 用法

`swanlab.create_eval(...)` 创建一个评测句柄 `EvalRun`。上报先进入本地离线队列，调用
`eval.flush()` 才发送：

- `create_eval` / `finish(status)`：走 Server；
- `report(...)`（用户算好的最终聚合指标）与 `log_sample(...)`（可选逐题明细）：直连 House。

House 不做从样本到 summary 的聚合；样本和聚合完全解耦，互不推导、互不覆盖。创建时仍必须声明
至少一个 metric：`metric=` 声明单指标，或 `metrics=[…]` 声明多个（有序，首项 `metrics[0]`
即主指标；没有单独的 `primary` 参数，请求体也不带 `primaryMetric`）。

`create_eval` 的参数与表字段同名：`step`、`dataset_name`、`dataset_version`、
`scoring_rule_ref`、`metric` / `metrics`、`checkpoint_id`、`target_samples`、`manifest_digest`。

## 只上报最终聚合（没有逐题明细）

```python
import swanlab

swanlab.init(project="my-eval-project")

ev = swanlab.create_eval(
    step=100,
    dataset_name="cifar100-test",
    dataset_version="v1",
    scoring_rule_ref="accuracy@v1",
    metric="accuracy",
    manifest_digest="<64 lowercase hex dataset digest>",
)

# avg_value 必填且必须是有限数；计数都可选，未给=未知（不会补 0）。
ev.report(
    metric="accuracy",
    avg_value=0.82,
    reported=500,
    valued=500,
    total=500,
    correct=420,
    incorrect=80,
    failed=0,
    unjudged=0,
)

ev.finish()  # 声明过的 accuracy 已有聚合记录，可以标 FINISHED
ev.flush()   # 依次发送 create → aggregate → status
```

`report(...)` 也可以一次上报多个指标（mapping 或 list 两种写法）：

```python
ev.report({"accuracy": {"avg_value": 0.82, "reported": 500}, "f1": 0.77})
# 等价写法：
ev.report([
    {"metric": "accuracy", "avg_value": 0.82, "reported": 500},
    {"metric": "f1", "avg_value": 0.77},
])
```

同 metric 可反复 `report(...)`，后写覆盖整行。`reported / valued / total / correct / incorrect /
failed / unjudged` 都由调用方给出；SDK 不检测它们之间的关系，也不从 `avg_value` 或逐题样本推导
任何计数。

## 同时上报逐题样本与最终聚合

```python
ev.log_sample(
    sample_id="q-1",
    metric="accuracy",
    value=1.0,
    judged="correct",       # correct / incorrect / failed，或省略表示 unjudged
    output="42",
    reason="exact match",
    # media={"input": ["images/q-1.png"]},  # 可选：图片/音频/视频本地路径、bytes 或文件对象
)

# 同一 (metric, sample_id) 可以重报，后写覆盖前一格；不需要先报聚合。
ev.log_sample(sample_id="q-1", metric="accuracy", value=0.0, judged="incorrect")

# 显式 metric 只做 Series key 校验，不要求属于创建时声明的 metrics；
# 省略 metric 时落到主指标 metrics[0]。
ev.log_sample(sample_id="q-1", metric="f1", value=0.0, judged="incorrect")

# 聚合仍由调用方自己计算/上报；样本不会自动生成 summary。
ev.report(metric="accuracy", avg_value=0.82, reported=500, total=500)
ev.finish()
ev.flush()
```

## 句柄方法

| 方法 | 目的 | 目标路由 |
|---|---|---|
| `report(metrics=..., *, metric=, avg_value=, ...)` | 上报用户算好的最终聚合指标 | House `POST /api/house/eval/:evalId/aggregate` |
| `log_sample(sample_id=, value=, judged=, metric=, output=, reason=, media=)` | 上报可选的逐题明细 | House `POST /api/house/eval/:evalId/samples` |
| `finish(*, status="FINISHED")` | 更新展示状态（`RUNNING` / `FINISHED` / `FAILED`，可任意覆盖） | Server `PATCH /projects/:u/:p/evals/:evalId/status` |
| `flush()` | 按入队顺序重放队列，返回成功发送的条数 | 上述路由 |

House 直写请求的 scope 是 `{projectId, manifestDigest}`（`manifestDigest` 取创建时的
`manifest_digest`）；聚合与样本请求都带这两个字段。

### 聚合上报参数

- `metric`：1..128 字节，必须是规范的 Series key；一次调用可报 1..256 个 metric。
- `avg_value`：必填的有限数字（非 bool，拒 NaN/Inf）。
- `reported / valued / total / correct / incorrect / failed / unjudged`：可选非负整数；未给时不发送，
  在服务端保持未知。可以只报其中任意子集。
- 返回 `None`；本地只负责校验形状并入队，不发网络请求。

### `finish(FINISHED)` 的强制条件

`finish(FINISHED)` 要求创建时声明的每个 metric 都已经有聚合记录（已确认，或仍在本地队列）。
缺项会立即抛 `ValueError` 并列出缺失 metric；不会入队 status。`finish(FAILED)` 和
`finish(RUNNING)` 不强求聚合，适合任务本身失败、没有任何指标值的场景。

`flush()` 严格按入队顺序发送。排在 `FINISHED` 之前的任一必需聚合没有得到 2xx 前，status 不会
发送；某个必需聚合被确定拒绝时，依赖它的待发 status 会被撤销并把本地状态回退。瞬时失败保留
全部记录，稍后再次 `flush()` 即可。

## 离线与幂等

- `create_eval` 本身不发网络请求；所有上报先写本地 JSONL 队列，得到 2xx 且响应体是 JSON 对象
  后才出队。
- 同一聚合 metric 后写覆盖；同一 `(metric, sample_id)` 后写覆盖。
- 已确认的聚合 metric 与展示状态保存在 `state_dir`，重启后 `finish(FINISHED)` 的前置检查仍成立。
- 响应 2xx 但不是 JSON 对象、或服务端返回结果未知时，按 `OUTCOME_UNKNOWN` 保留记录并重试。
- `EvalServerRejection.retryable` 表示同一条记录原样重放是否可能成功；`EVAL_SCOPE_UNAVAILABLE`、
  `MEDIA_STORAGE_UNAVAILABLE`、`OUTCOME_UNKNOWN` 可重试，确定的内容/范围错误不可重试。
