# Silent-Wing

**English** · [简体中文](README.zh-CN.md)

Evaluate how easily an observer can detect a signal across a sequence of time slots. Silent-Wing bounds the minimum sum of false alarm and miss probabilities. A higher score means the signal is harder to distinguish from background noise.

## Run an evaluation

Use Python 3.9+ in a virtual environment. From the repository root, run

```sh
python -m pip install .
silentwing evaluate examples/pass.json --brief --out pass.report.json
silentwing verify pass.report.json
```

```text
pass  finite=[0.992098, 1.000000]  target=0.99
```

The entire interval exceeds the target. An interval below the target gives `fail`. A boundary case or an overlap gives `inconclusive`.

## Choose an input

| Available data | Start here |
|---|---|
| Known signal and background model | [Edit a JSON request](examples/pass.json) |
| Background measurements | [Full rows](examples/README.md#full-rows) · [One missing slot](examples/README.md#one-missing-slot) |
| Only local distributions | [Compare observation designs](examples/README.md#local-distributions) |

## Python

```python
from silentwing import Mission, panels

mission = Mission([0.0005, 0.005] * 8, m=10_000_000)
for omitted in (range(1, 9), range(1, 17, 2)):
    result = panels(mission, list(omitted))
    print(result["limit"][0])  # 0.117313…, 0.007332…
```

Each design keeps eight 15-slot distributions. Spreading the omitted positions reduces the worst gap in the limiting score by a factor of 16 for this example. [Reproduce the comparison](research/README.md).

[Input and output reference](examples/README.md) · [Model and proofs](research/PROOFS.md) · [MIT](LICENSE)
