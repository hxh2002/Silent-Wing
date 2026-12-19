# 怎样用 Silent-Wing 评测一次无线传输

[Silent-Wing](../README.zh-CN.md) · [English](README.md)

先在项目文件夹里运行 `python -m pip install .`。以下命令都从这个文件夹运行。每个 JSON 文件是一份评测设置，写着信号有多强、背景噪声如何变化、希望达到什么目标。用自己的数据时，复制一份最接近的示例再修改。

## 先读懂一份结果

运行一个只有三个时隙的[小例子](uncertain.json)。每个时隙就是一小段时间。

```sh
silentwing evaluate examples/uncertain.json --brief
```

```text
inconclusive  finite=[0.962780, 1.000000]  target=0.99
```

评分越高，发送越难被发现。这里要求至少 0.99，程序只能确定评分在 0.962780 和 1 之间。门槛落在区间内，所以暂时无法判定。如果把同一例子的门槛改为 0.95，整个区间都超过门槛，就能判为通过。

从下面三种情况中选择一种。知道噪声变化规律时，直接填模型参数。有设备静默时的测量数据，按[完整记录](#完整记录)或[缺槽记录](#缺槽记录)准备表格。还在决定保存哪些时隙，先[比较采集方案](#局部分布)。

## 请求字段

| 字段 | 含义 |
|---|---|
| `model` | `complex-gaussian/loguniform-path-v1` |
| `signal` | 按时间排列的非负信号方差增量，每槽一个值 |
| `lo`、`hi` | 背景方差的正下界与上界 |
| `m` | **每槽**条件独立的复样本数 |
| `analysis` | 下表或下文列出的分析模式 |
| `target` | 可接受的最低评分，取值在 (0, 1) 内。比较观测方案的四种模式省略此字段 |

功率使用相对标称噪声功率的线性比值。每个连续分段独立抽取对数均匀的背景方差。给定方差后，各复高斯样本条件独立且圆对称。观察者知道固定的信号模板和分段规律。[完整模型](../research/PROOFS.zh-CN.md)

| 模式 | 附加字段 |
|---|---|
| [fixed](pass.json) | `cuts` 按升序列出分界。`[2]` 表示第 3 槽开始新段 |
| [independent](uncertain.json) | `reset` 指定统一重抽概率，或为每个边界分别指定概率 |
| [mixture](mixture.json) | `components` 列出各分段方案的 `cuts` 和 `weight`，权重和为 1 |
| [unrestricted](unknown.json) | 无。计算所有分段规律下的评分范围 |

## 完整记录

设备静默时，重复测量一段与计划传输等长的时间。保存成无表头的 CSV 表格，每行是一次独立测量，每列是一个时隙的平均能量，数值必须为正。比如一行有 16 列，就要在 `signal` 中写 16 个数。`m` 是算出每个格子里的平均值用了多少个样本，与表格行数是两回事。

采样前固定参数。`alpha=0.05` 对应单次分析的 95% 置信区间。下方第一条命令保存报告，第二条用同一份数据复算。报告文件名需尚未被占用。

```sh
silentwing evaluate examples/background.json --background examples/synthetic.csv --brief --out full.report.json
silentwing verify full.report.json --background examples/synthetic.csv
```

[calibrate 请求](background.json) · [512 行合成记录](synthetic.csv)

## 缺槽记录

每行先按升序写出缺失的 $h$ 个槽号，然后按时间排列剩余 $T-h$ 个能量值。例如六槽任务中的 `2,3,1.14,0.72,1.33,0.88` 缺少第 2、3 槽。

在 `omissions` 中预先指定至少两种缺失方案及各自的采样行数。每种方案等长，位置可相邻或分散。每个任务仅用一次，所有任务相互独立且同分布。文件须覆盖全部指定方案。

[每行缺一槽](partial.json) · [每行缺两槽](partial-blocks.json) · [双槽示例 CSV](partial-blocks.csv)

```sh
silentwing evaluate examples/partial.json --background examples/partial.csv --brief
silentwing evaluate examples/partial-blocks.json --background examples/partial-blocks.csv --brief
```

若各方案互不重叠且彼此不相邻，`missing_radius` 与 `sampling_radius` 分别给出缺失和抽样误差界。若方案重叠或相邻，`view_union` 方法会合并各份可见事件的同时置信区间。`unseen_slots` 和 `unseen_edges` 列出从未被观测的条件。存在此类条件时，事件概率下界保留为零。

## 仅保留计数

`summarize` 将 `calibrate` 转为 `counts`，将 `partial` 转为 `partial_counts`。计数足以复算区间。追溯数据来源时仍需保留原始 CSV。

```sh
silentwing summarize examples/partial.json --background examples/partial.csv --out hist.json
silentwing evaluate hist.json --out hist.report.json
silentwing verify hist.report.json
```

## 局部分布

这里比较采集方式。设想每种片段都测了足够多次，连片段内所有读数的概率规律都完全清楚。此时仍可能有多个背景模型能解释全部片段。`worst_case_gap` 衡量它们给出的整段评分最多能相差多少。这个数越小，采集方案留下的不确定性越少。

例如，`omissions` 中的 `[1, 6]` 表示第 1 格和第 6 格一起缺失。所有槽号从 1 开始。若能按测量编号拼回整段，使用[完整记录](#完整记录)。

| 模式 | 观测方案 |
|---|---|
| `ambiguity` | `order` 指定槽数，比较[所有连续窗口](window15.json)或[所有任取子集](order15.json) |
| `panels` | `omissions` 每个槽号对应一份单独缺少该槽的分布。比较[集中](cluster.json)与[分散](spread.json)方案 |
| `masks` | `omissions` 的每个子列表是单份分布缺少的所有槽号。比较[连续缺失](blocks.json)、[分散缺失](triangle.json) |
| `complete_masks` | 从 `marked` 中任取 `missing` 个位置缺失，直接计算[完整组合族](complete.json) |

`masks` 接受不等长、重叠、分散的缺失集合。每个子列表非空且升序，至少留一个槽，各方案互异。`complete_masks` 要求标记位置在路径上全是单点或全是长度为 2 的连续段，至少一个槽未标记。两种模式均要求相邻信号增量不同。

`panels` 要求至少两个时隙且相邻增量不同。奇数长度且包含全部删槽位置时，支持任意模板。

```sh
silentwing evaluate examples/cluster.json --brief
silentwing evaluate examples/spread.json --brief
silentwing evaluate examples/triangle.json --brief
silentwing evaluate examples/complete.json --brief
```

## 读取结果

- `optimal_error_sum` 表示最小虚警率与漏检率之和。`worst_case_gap` 表示相容背景机制间最大的评分差距，不判定通过或失败。
- `finite` 对应给定的 `m`，`limit` 对应每槽样本数趋于无穷。判定使用未取整的有限样本区间，容差为 `1e-12`。
- `--brief` 显示取整后的摘要。`--out` 将完整 JSON 写入新文件。`verify` 检验哈希并复算报告，无法确认样本独立性或模型有效性。
- 复算浮点数的绝对容差为 `1e-12`。旧版 0.2.0 因 Beta 尾概率舍入采用 `1e-10`。哈希与判定必须完全匹配。
- 退出码 `0` 表示完成计算或校验成功，`1` 表示校验不匹配，`2` 表示输入错误。评测结论见 `result.decision`。


## Python

```python
from silentwing import Mission, masks, complete_masks, memory_threshold

model = Mission([0.0005, 0.005] * 3, m=100_000_000)
print(masks(model, [[1, 2], [3, 4], [5, 6]])["normalized"])  # ['1/2', '1/2']
print(masks(model, [[1, 6], [2, 3], [4, 5]])["normalized"])  # ['2/3', '2/3']
print(complete_masks(model, [1, 2, 4, 5], 2)["panel_count"])  # 6
print(memory_threshold(6, [[1, 6], [2, 3], [4, 5]]))  # 2
```

`memory_threshold(T, omissions)` 返回首次允许两个不同分段律在每份局部分布上完全相同的马尔可夫阶数。`None` 表示任意阶数都可识别。此诊断假设局部总体边缘已知，无法从样本估计记忆阶数。

`normalized` 是归一化极限宽度的有理数上下界。实际极限宽度见 `limit`，有限样本界见 `finite`。`sharp_limit` 表示极限精确，`limit_bounds` 表示上下界仍有差距。一般缺失方案按分量求解，至多 9 条相关边的小分量可用线性规划收紧。秩计数超过 65,536 个活跃状态时，`dimension` 返回 `null`，评分仍有效。[方法与边界](../research/MASKS.zh-CN.md)
