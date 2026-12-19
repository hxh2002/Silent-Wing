# Silent-Wing

[English](README.md) · **简体中文**

评估观察者在整段通信中发现信号的难易程度。Silent-Wing 计算最优检测器的虚警率与漏检率之和的上下界。评分越高，信号越难与背景噪声区分。

## 运行评测

使用 Python 3.9 及以上版本，在虚拟环境中进入项目根目录运行

```sh
python -m pip install .
silentwing evaluate examples/pass.json --brief --out pass.report.json
silentwing verify pass.report.json
```

```text
pass  finite=[0.992098, 1.000000]  target=0.99
```

整个区间高于目标，判为 `pass`。整个区间低于目标，判为 `fail`。区间覆盖目标或接近判定边界，返回 `inconclusive`。

## 选择输入

| 已有数据 | 从这里开始 |
|---|---|
| 已知信号和背景模型 | [修改 JSON 示例](examples/pass.json) |
| 背景能量记录 | [完整记录](examples/README.zh-CN.md#完整记录) · [每行缺一槽](examples/README.zh-CN.md#每行缺一槽) |
| 只有局部联合分布 | [比较观测方案](examples/README.zh-CN.md#局部分布) |

## Python 调用

```python
from silentwing import Mission, panels

mission = Mission([0.0005, 0.005] * 8, m=10_000_000)
for omitted in (range(1, 9), range(1, 17, 2)):
    result = panels(mission, list(omitted))
    print(result["limit"][0])  # 0.117313…, 0.007332…
```

两种方案各保留八份 15 槽分布。在这个例子中，分散缺失位置后，整段评分的极限最坏差值降至原来的 1/16。[复现实验](research/README.zh-CN.md)

[输入与输出](examples/README.zh-CN.md) · [模型与证明](research/PROOFS.zh-CN.md) · [MIT 许可证](LICENSE)
