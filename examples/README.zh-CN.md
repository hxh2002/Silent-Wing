# 输入与输出

[Silent-Wing](../README.zh-CN.md) · [English](README.md)

从项目根目录运行命令。复制与数据最接近的 JSON 示例，修改参数。所有槽号从 1 开始。

## 请求字段

| 字段 | 含义 |
|---|---|
| `model` | `complex-gaussian/loguniform-path-v1` |
| `signal` | 按时间排列的非负信号方差增量，每槽一个值 |
| `lo`、`hi` | 背景方差的正下界与上界 |
| `m` | **每槽**条件独立的复样本数 |
| `analysis` | 下表或下文列出的分析模式 |
| `target` | 可接受的最低评分，取值在 (0, 1) 内。`ambiguity` 和 `panels` 省略此字段 |

功率使用相对标称噪声功率的线性比值。每个连续分段独立抽取对数均匀的背景方差。给定方差后，各复高斯样本条件独立且圆对称。观察者知道固定的信号模板和分段规律。[完整模型](../research/PROOFS.zh-CN.md)

| 模式 | 附加字段 |
|---|---|
| [fixed](pass.json) | `cuts` 按升序列出分界。`[2]` 表示第 3 槽开始新段 |
| [independent](uncertain.json) | `reset` 指定统一重抽概率，或为每个边界分别指定概率 |
| [mixture](mixture.json) | `components` 列出各分段方案的 `cuts` 和 `weight`，权重和为 1 |
| [unrestricted](unknown.json) | 无。计算所有分段规律下的评分范围 |

## 完整记录

使用无表头 CSV，每行对应一次独立背景任务，每槽填一个正的平均能量值。采样前固定参数。`alpha=0.05` 对应单次分析的 95% 置信区间。

```sh
silentwing evaluate examples/background.json --background examples/synthetic.csv --brief --out full.report.json
silentwing verify full.report.json --background examples/synthetic.csv
```

[calibrate 请求](background.json) · [512 行合成记录](synthetic.csv)

## 每行缺一槽

首列为缺失槽号，后续列按时间排列剩余能量。以四槽任务为例，`3,1.14,0.72,1.33` 记录了第 1、2、4 槽的能量。

在 `omissions` 中预先指定至少两个互不相邻的位置，并事先固定各位置的行数。所有任务独立且来自同一总体，每个任务只用一次。文件须包含全部指定位置。

```sh
silentwing evaluate examples/partial.json --background examples/partial.csv --brief
```

[partial 请求](partial.json) · [500 行合成记录](partial.csv)

`missing_radius` 与 `sampling_radius` 分别给出缺失数据和有限行数对事件概率的误差界。

## 仅保留计数

`summarize` 将 `calibrate` 转为 `counts`，将 `partial` 转为 `partial_counts`。计数足以复算区间。追溯数据来源时仍需保留原始 CSV。

```sh
silentwing summarize examples/partial.json --background examples/partial.csv --out hist.json
silentwing evaluate hist.json --out hist.report.json
silentwing verify hist.report.json
```

## 局部分布

比较在每份指定的局部总体分布上都一致的背景机制。若能通过任务编号拼回整段，使用完整记录。

| 模式 | 观测方案 |
|---|---|
| `ambiguity` | `order` 指定槽数，比较[所有连续窗口](window15.json)或[所有任取子集](order15.json) |
| `panels` | `omissions` 每个槽号对应一份单独缺少该槽的分布。比较[集中](cluster.json)与[分散](spread.json)方案 |

`panels` 要求至少两个时隙且相邻增量不同。奇数长度且包含全部删槽位置时，支持任意模板。

```sh
silentwing evaluate examples/cluster.json --brief
silentwing evaluate examples/spread.json --brief
```

## 读取结果

- `optimal_error_sum` 表示最小虚警率与漏检率之和。`worst_case_gap` 表示相容背景机制间最大的评分差距，不判定通过或失败。
- `finite` 对应给定的 `m`，`limit` 对应每槽样本数趋于无穷。判定使用未取整的有限样本区间，容差为 `1e-12`。
- `--brief` 显示取整后的摘要。`--out` 将完整 JSON 写入新文件。`verify` 检验哈希并复算报告，无法确认样本独立性或模型有效性。
- 退出码 `0` 表示完成计算或校验成功，`1` 表示校验不匹配，`2` 表示输入错误。评测结论见 `result.decision`。
