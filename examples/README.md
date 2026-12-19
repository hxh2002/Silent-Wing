# Evaluate a wireless transmission with Silent-Wing

[Silent-Wing](../README.md) · [简体中文](README.zh-CN.md)

Run `python -m pip install .` in the project folder and use that folder for all commands below. Each JSON file describes one evaluation, including signal strength, background noise and the goal. To try your own setup, copy the closest example and edit its values.

## Read your first result

Start with [three short periods of time](uncertain.json), called slots.

```sh
silentwing evaluate examples/uncertain.json --brief
```

```text
inconclusive  finite=[0.962780, 1.000000]  target=0.99
```

Higher scores mean the transmission is harder to detect. We want a score of at least 0.99. The tool can only place the score between 0.962780 and 1. The target falls inside that range, so the verdict is inconclusive. Changing the target to 0.95 in this example puts the entire interval above it, giving a pass.

If you know how the background changes, enter the model parameters below. For measurements taken during silence, prepare [full rows](#full-rows) or [incomplete rows](#incomplete-rows). If you are deciding which slots to save, [compare recording plans](#local-distributions).

## Request

| Field | Meaning |
|---|---|
| `model` | `complex-gaussian/loguniform-path-v1` |
| `signal` | One nonnegative variance increment per slot, in chronological order |
| `lo`, `hi` | Positive lower and upper background variance bounds |
| `m` | Number of conditionally independent complex samples **per slot** |
| `analysis` | One of the modes below |
| `target` | Minimum acceptable score in (0, 1). Omit for all four observation design modes |

Use linear power ratios relative to nominal noise power. Each contiguous background block draws an independent log-uniform variance. Given these variances, samples are independent circular complex Gaussians. The observer knows the fixed signal and the partition law. [Full model](../research/PROOFS.md)

| Mode | Extra fields |
|---|---|
| [fixed](pass.json) | `cuts` lists boundaries in increasing order. `[2]` starts a new block at slot 3 |
| [independent](uncertain.json) | `reset` gives one reset probability or one per boundary |
| [mixture](mixture.json) | `components` lists partitions with `cuts` and `weight`. Weights sum to 1 |
| [unrestricted](unknown.json) | None. Bound the score across all partition laws |

## Full rows

While the device is silent, repeatedly record a period as long as the planned transmission. Save a CSV without a header. Each row is an independent trial. Each column holds the positive mean energy for one slot. For a 16-column row, supply 16 entries in `signal`. The number of samples averaged in each cell is `m`, separate from the number of rows.

Fix the parameters before sampling. `alpha=0.05` requests a 95% interval for one analysis. The first command saves a report under a new filename. The second recomputes it from the same data.

```sh
silentwing evaluate examples/background.json --background examples/synthetic.csv --brief --out full.report.json
silentwing verify full.report.json --background examples/synthetic.csv
```

[calibrate request](background.json) · [512 synthetic rows](synthetic.csv)

## Incomplete rows

List the $h$ omitted slot numbers in increasing order, then the remaining $T-h$ energies in time order. For six slots, `2,3,1.14,0.72,1.33,0.88` omits slots 2 and 3.

Preselect at least two equal-size masks in `omissions` and the sample size per mask. Slots within a mask may be adjacent or scattered. Use independent tasks from the same population, each once. Include all listed masks.

[One missing slot](partial.json) · [Two missing slots](partial-blocks.json) · [Two-slot CSV](partial-blocks.csv)

```sh
silentwing evaluate examples/partial.json --background examples/partial.csv --brief
silentwing evaluate examples/partial-blocks.json --background examples/partial-blocks.csv --brief
```

For disjoint, non-touching masks, `missing_radius` and `sampling_radius` bound the effects of missing data and finite row counts. For overlapping or touching masks, `method: view_union` combines simultaneous intervals for visible events. Check `unseen_slots` and `unseen_edges` for missing conditions. A missing condition leaves the event lower bound at zero.

## Compact reports

`summarize` converts `calibrate` to `counts` or `partial` to `partial_counts`. These requests replay from counts alone. Keep the source CSV for data audits.

```sh
silentwing summarize examples/partial.json --background examples/partial.csv --out hist.json
silentwing evaluate hist.json --out hist.report.json
silentwing verify hist.report.json
```

## Local distributions

Use this mode to compare recording plans. Imagine knowing the exact distribution of all readings within each type of fragment. Different backgrounds might still explain all those fragments. The `worst_case_gap` tells you how far apart the resulting full-sequence scores could be. A smaller gap means the plan leaves less uncertainty.

For example, a list `[1, 6]` inside `omissions` means slots 1 and 6 are missing together. Slot numbers start at 1. If trial IDs let you reconstruct the whole sequence, use [full rows](#full-rows).

| Mode | Observation design |
|---|---|
| `ambiguity` | `order` slots in [every contiguous window](window15.json) or [every subset](order15.json) |
| `panels` | Each entry in `omissions` defines a separate distribution missing that slot. Compare [clustered](cluster.json) and [spread](spread.json) positions |
| `masks` | Each list in `omissions` gives every missing slot in one view. Compare [contiguous](blocks.json) and [scattered](triangle.json) masks |
| `complete_masks` | Omit any `missing` slots from `marked` and compute the [complete family](complete.json) without enumeration |

`masks` accepts distinct nonempty masks that overlap, scatter or differ in length. Sort each mask and leave at least one observed slot. For `complete_masks`, marked runs must all be singletons or all pairs, with at least one unmarked slot. Both modes require distinct adjacent increments.

`panels` requires at least two slots and unequal adjacent increments. With odd length and every omission included, all profiles are supported.

```sh
silentwing evaluate examples/cluster.json --brief
silentwing evaluate examples/spread.json --brief
silentwing evaluate examples/triangle.json --brief
silentwing evaluate examples/complete.json --brief
```

## Read a report

- `optimal_error_sum` measures the minimum sum of false alarm and miss probabilities. `worst_case_gap` bounds the largest score difference between compatible laws and carries no verdict.
- `finite` covers the requested `m`. `limit` covers the case as `m` grows without bound. Decisions use the unrounded finite interval with a tolerance of `1e-12`.
- `--brief` rounds the display. `--out` writes full JSON to a new file. `verify` checks its hash and recomputes it. This cannot establish sample independence or model validity.
- Replay compares floats within `1e-12` (`1e-10` for 0.2.0 reports due to beta-tail rounding). Hashes and decisions must match exactly.
- Exit codes are `0` for a completed analysis or successful check, `1` for a mismatch and `2` for input errors. Read `result.decision` for the scientific verdict.


## Python

```python
from silentwing import Mission, masks, complete_masks, memory_threshold

model = Mission([0.0005, 0.005] * 3, m=100_000_000)
print(masks(model, [[1, 2], [3, 4], [5, 6]])["normalized"])  # ['1/2', '1/2']
print(masks(model, [[1, 6], [2, 3], [4, 5]])["normalized"])  # ['2/3', '2/3']
print(complete_masks(model, [1, 2, 4, 5], 2)["panel_count"])  # 6
print(memory_threshold(6, [[1, 6], [2, 3], [4, 5]]))  # 2
```

`memory_threshold(T, omissions)` returns the first Markov order at which distinct sharing laws can agree on every view. `None` means all orders are identifiable. This diagnostic assumes exact population marginals. It does not estimate memory from samples.

`normalized` gives rational bounds on the normalized limiting gap. See `limit` for the actual limiting gap and `finite` for the finite-sample bounds. `sharp_limit` means the limit is exact. `limit_bounds` leaves an unresolved range. The general solver can tighten bounds by linear programming on components of up to nine incident edges. Rank counting stops at 65,536 active states and returns `null` for `dimension` if exceeded. The score bounds still apply. [Methods and limits](../research/MASKS.md)
