# Reproduce the results

[Silent-Wing](../README.md) · [简体中文](README.zh-CN.md) · [Model and proofs](PROOFS.md)

## Which four slots should we keep?

In the [opening example](../README.md), changing which four slots we keep distinguishes A from B. What if other backgrounds are possible too? How much uncertainty about the full score can the recordings leave?

Take all backgrounds consistent with the same local observations and subtract the lowest possible score from the highest. The largest such difference over all possible local distributions is the **worst-case gap**. A smaller gap means that the fragments pin down the score more tightly.

![The left panel shows which slots go missing. The right panel compares worst-case gaps as the pattern repeats.](results/masks.png)

Start on the left. Dark cells are missing. The triangle at the bottom is the original recording plan. The chain at the top keeps two complete pairs each time. The plans match in number and length of recordings, coverage of each slot and number of independent statistical constraints. We call that last count the **rank**.

The right panel compares the limits as samples per slot grow without bound. Repeat the six-slot pattern $q$ times, adding a slot after each copy that is always kept. Each recording omits two slots in just one copy. The triangle's worst-case gap divided by the chain's is $(4/3)^q$. At 20 copies the ratio is about 315. Both gaps shrink in absolute terms.

## Try it with 14 slots

After installing the tool, run the two-copy example from the project folder.

```sh
silentwing evaluate examples/chain.json --brief
silentwing evaluate examples/triangle.json --brief
```

| Plan | Bounds on the gap at 100 million samples per slot | Limiting gap |
|---|---:|---:|
| [Chain](results/chain.report.json) | [0.11498, 0.12859] | 0.11825 |
| [Triangle](results/triangle.report.json) | [0.19987, 0.22056] | 0.21022 |

These results allow distant changes in the background to be related. Suppose instead that whether each slot keeps the previous noise power depends on at most the previous seven such choices. Then the chain determines the score exactly, while the triangle still allows a gap of at least 0.11498. If only the last choice matters, both plans determine the score. [How memory changes the result](MASKS.md#how-much-memory-does-ambiguity-require)

## More experiments

[Background and proofs](MASKS.md) · [Reproduction script](multislot.py) · [Validation results](results/multislot.json)

| Claim | Comparison |
|---|---|
| Identical local distributions, opposite verdicts | [Pass](../examples/matched-pass.json) and [fail](../examples/matched-fail.json) |
| Two omissions per view, 16-fold ratio | [Adjacent](results/blocks.report.json) and [spaced](results/spaced.report.json) |
| Exponential ratios with identical coverage at every slot | [Chain](results/chain.report.json) and [triangle](results/triangle.report.json) |

## What do local observations miss?

A 16-slot sequence alternates between signal increments 0.0005 and 0.005. Background variance lies within ±3 dB of nominal power. Each design supplies eight separate 15-slot population distributions, each omitting one position.

| Omitted positions | Rank | Worst limiting gap | Bounds at 10⁷ samples per slot |
|---|---:|---:|---:|
| [1 through 8](results/cluster.report.json) | 32,640 | 0.117313 | [0.09045, 0.17948] |
| [1, 3, …, 15](results/spread.report.json) | 32,640 | 0.007332 | [0, 0.06950] |

![Omitted positions, witness edges, and finite-sample bounds](results/panels.png)

The limiting gaps differ by a factor of 16. This compares how tightly local distributions constrain the score when the full sequence cannot be reconstructed. It says nothing about throughput.

## Calibrating from measurements

Only the first and last adjacent pairs can share a background variance. In model A, both pairs share or neither shares, with equal probability. In model B, exactly one pair shares, chosen uniformly. Every contiguous 15-slot window has the same law in both models.

Separate 95% intervals for the full-sequence score use 10,000 synthetic background tasks per model. The incomplete version drops one slot from each task.

| Model | Full rows | Incomplete rows |
|---|---:|---:|
| A | [0.44468, 0.56611](results/high.report.json) | [0.43182, 0.57220](results/partial-high.report.json) |
| B | [0, 0.10398](results/low.report.json) | [0, 0.12748](results/partial-low.report.json) |

[Window comparison](results/history.png) · [Calibration and independence checks](results/experiment.json) · [Linear programs](results/validation.json)

## Run from the project root

```sh
python -S research/check_proof.py
python -m pip install ".[plots]"
python -m unittest discover -s tests
python research/validate.py
python research/benchmark.py
python research/multislot.py
python research/plot.py
```

The first command checks 42 discrete certificates using only the standard library. Validation solves 462 baseline linear programs and 2,863 multi-slot cases. The benchmark regenerates the synthetic CSVs and reports. Plotting requires Matplotlib.
