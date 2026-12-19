# Silent-Wing

[English](README.md) · **简体中文** · [使用指南](examples/README.zh-CN.md) · [实验](research/README.zh-CN.md) · [数学证明](research/PROOFS.zh-CN.md)

**如果每个时隙都出现在两份记录中，还可能对整段通信做出相反判断吗？**

隐蔽通信研究中，有些评测把逐槽检测误差取平均，另一些让观察者联合分析整段记录。[逐槽平均示例](https://www.mdpi.com/2079-9292/15/11/2481) · [多槽联合检测](https://doi.org/10.1109/TWC.2025.3576095)

这两种做法回答的问题不同。相邻时隙可能共享背景噪声功率。即使每个局部窗口都测得很准，哪些位置会**一起**变化仍可能未知。Silent-Wing 计算这些未知关系能让整段评分相差多少，并在证据不足时返回 `inconclusive`。

## 两条命令复现相反判定

用 Python 3.9+ 在项目根目录安装 `python -m pip install .`，然后运行

```sh
silentwing evaluate examples/matched-pass.json --brief
silentwing evaluate examples/matched-fail.json --brief
```

六槽任务有三份四槽记录，分别缺少 {1,6}、{2,3}、{4,5}。两种背景机制在**每一份记录上的完整联合分布都相同**。给定各自完整的背景规律，整段评测得到下表。

| 背景机制 | 整段评分区间 | 门槛 0.50 |
|---|---:|---|
| 以 1/3 概率三对各自共享，否则全部重抽 | [0.52472, 0.66465] | `pass` |
| 随机选一对共享，其余重抽 | [0, 0.13992] | `fail` |

评分为最优检测器的虚警率与漏检率之和，越高越难区分。示例每槽有 50,000 个条件独立复样本。仅凭这三份局部分布，增加独立记录数也无法判断哪种机制成立。[查看构造与适用条件](research/MASKS.zh-CN.md)

## 采集时，该保留哪些时隙？

下图每行代表一份分布，深色为缺失位置。两种方案的份数、维度、观测秩和每个槽的覆盖次数都相同。只改变哪些槽一起缺失，整段评分的最坏差值就会改变。

![链式与三角形缺失方案，每槽均缺失一次，右图为重复单元后的极限差值之比](research/results/masks.png)

在图示构造中，重复 $q$ 个单元后，两种方案的极限最坏差值之比为 $(4/3)^q$。**每份缺失任意固定数量的时隙，都能出现指数级比值。** 如果每份缺失固定比例，且分布份数只按多项式增长，这种指数级比值就不可能出现。[多槽缺失定理与边界](research/MASKS.zh-CN.md)

**背景变化能记住多远的过去？** 在 [14 槽例子](research/MASKS.zh-CN.md#背景只记得最近几次变化歧义还存在吗)中，若每次是否共享背景只依赖前七次选择，链式方案能确定整段评分，三角形方案在每槽 $10^8$ 个样本时仍允许至少 0.11498 的评分差。若只依赖前一次选择，两种方案都能确定评分。

## 使用自己的数据

| 已有信息 | 入口 |
|---|---|
| 已知背景模型 | [填写 JSON](examples/README.zh-CN.md#请求字段) |
| 独立背景测量 | [完整记录](examples/README.zh-CN.md#完整记录) · [缺槽记录](examples/README.zh-CN.md#缺槽记录) |
| 只有局部分布或采集方案 | [比较缺失位置](examples/README.zh-CN.md#局部分布) |

```sh
silentwing evaluate examples/spaced.json --brief --out spaced.report.json
silentwing verify spaced.report.json
```

[Python 接口](examples/README.zh-CN.md#python) · [复现与验证](research/README.zh-CN.md) · [MIT 许可证](LICENSE)
