# 复现实验

[Silent-Wing](../README.zh-CN.md) · [English](README.md) · [模型与证明](PROOFS.zh-CN.md)

## 每次保存四格，哪四格更有用？

[首页的例子](../README.zh-CN.md)说明，换一下保留的四格就能区分甲乙。如果实际环境还有别的可能，能解释同样记录的两种环境，整段评分最多能相差多少？

把所有能解释同一批局部统计的背景模型放在一起，找出最高分与最低分之差。再考虑所有可能的局部统计，取其中最大的差值。这个数叫**最坏差值**。数值越小，我们仅凭这些片段就能把评分范围缩得越窄。

![左图标出两种设计缺失的格子，右图显示随着重复次数增加，两种方案的最坏差值之比如何变化](results/masks.png)

先看左图，深色是丢掉的格子。下方的三角形方案是首页的原始记录，上方的链式方案每次保留两对完整读数。两种方案的记录条数、每条长度、逐格覆盖次数相同，能提供的独立统计约束数量也相同。这个数量在下文称为**秩**。

右图比较每格样本足够多时的理论极限。把六格的排列重复 $q$ 次，每组后加一格始终保留的位置，每条记录只在其中一组缺两格。三角形与链式的最坏差值之比为 $(4/3)^q$。重复 20 次时约为 315 倍。两种差值本身都在变小。

## 在 14 格上复算

在项目文件夹安装好工具后，运行两个重复单元的例子。

```sh
silentwing evaluate examples/chain.json --brief
silentwing evaluate examples/triangle.json --brief
```

| 方案 | 每格取一亿个样本时的最坏差值范围 | 每格样本数趋于无穷时的最坏差值 |
|---|---:|---:|
| [链式](results/chain.report.json) | [0.11498, 0.12859] | 0.11825 |
| [三角形](results/triangle.report.json) | [0.19987, 0.22056] | 0.21022 |

上表允许相隔很远的背景变化互相关联。如果知道每一格是否沿用上一格的噪声功率只取决于前七次选择，链式就能唯一确定评分，三角形仍允许至少 0.11498 的评分差。若只取决于上一次选择，两种方案都能确定评分。[记忆长度如何改变结论](MASKS.zh-CN.md#背景只记得最近几次变化歧义还存在吗)

## 更多实验

[推导与技术背景](MASKS.zh-CN.md) · [复算脚本](multislot.py) · [核验结果](results/multislot.json)

| 要检验的结论 | 对照 |
|---|---|
| 局部分布相同，整段判定相反 | [通过](../examples/matched-pass.json) 与 [失败](../examples/matched-fail.json) |
| 每份缺两槽，极限最坏差值相差 16 倍 | [紧邻](results/blocks.report.json) 与 [间隔](results/spaced.report.json) |
| 逐槽覆盖次数也相同，仍有指数级比值 | [链式](results/chain.report.json) 与 [三角形](results/triangle.report.json) |

## 局部观测会遗漏多少信息？

16 个时隙的信号增量在 0.0005 和 0.005 之间交替，背景方差位于标称功率上下 3 dB 范围内。两种方案各提供八份 15 槽的总体联合分布，每份分别缺少一个位置。

| 各份分布缺少的槽号 | 秩 | 极限最坏差值 | 每槽一千万个样本时的解析区间 |
|---|---:|---:|---:|
| [1 至 8](results/cluster.report.json) | 32,640 | 0.117313 | [0.09045, 0.17948] |
| [1、3、…、15](results/spread.report.json) | 32,640 | 0.007332 | [0, 0.06950] |

![缺失位置、见证边与有限样本区间](results/panels.png)

两种方案的极限最坏差值相差 16 倍。这个比值衡量无法拼回完整记录时，局部分布对整段评分的约束强度，与吞吐量无关。

## 用背景记录校准评分

只有开头和结尾的两对相邻时隙可能共享组内背景方差。机制甲中，两对同时共享或同时重抽，各占一半。机制乙中，随机选一对共享，另一对重抽。两种机制在每个连续 15 槽窗口中的分布完全相同。

每种机制生成一万条独立背景任务，分别计算整段评分的 95% 置信区间。缺槽实验在同一批任务中每行删去一槽。

| 机制 | 完整记录 | 缺槽记录 |
|---|---:|---:|
| 甲 | [0.44468, 0.56611](results/high.report.json) | [0.43182, 0.57220](results/partial-high.report.json) |
| 乙 | [0, 0.10398](results/low.report.json) | [0, 0.12748](results/partial-low.report.json) |

[窗口对比](results/history.png) · [校准与独立性检验](results/experiment.json) · [线性规划](results/validation.json)

## 从项目根目录运行

```sh
python -S research/check_proof.py
python -m pip install ".[plots]"
python -m unittest discover -s tests
python research/validate.py
python research/benchmark.py
python research/multislot.py
python research/plot.py
```

第一条命令仅用标准库复核 42 份离散证书。验证脚本求解 462 组原始线性规划及 2,863 组多槽缺失案例。基准脚本重新生成示例 CSV 和报告。绘图需要 Matplotlib。
