# Input and output

[Silent-Wing](../README.md) · [简体中文](README.zh-CN.md)

Run commands from the repository root. Copy the closest JSON example and edit its values. Use one-based slot numbers throughout.

## Request

| Field | Meaning |
|---|---|
| `model` | `complex-gaussian/loguniform-path-v1` |
| `signal` | One nonnegative variance increment per slot, in chronological order |
| `lo`, `hi` | Positive lower and upper background variance bounds |
| `m` | Number of conditionally independent complex samples **per slot** |
| `analysis` | One of the modes below |
| `target` | Minimum acceptable score in (0, 1). Omit for `ambiguity` and `panels` |

Use linear power ratios relative to nominal noise power. Each contiguous background block draws an independent log-uniform variance. Given these variances, samples are independent circular complex Gaussians. The observer knows the fixed signal and the partition law. [Full model](../research/PROOFS.md)

| Mode | Extra fields |
|---|---|
| [fixed](pass.json) | `cuts` lists boundaries in increasing order. `[2]` starts a new block at slot 3 |
| [independent](uncertain.json) | `reset` gives one reset probability or one per boundary |
| [mixture](mixture.json) | `components` lists partitions with `cuts` and `weight`. Weights sum to 1 |
| [unrestricted](unknown.json) | None. Bound the score across all partition laws |

## Full rows

Use a headerless CSV. Each row is one independent background task with one positive mean energy per slot. Fix the parameters before sampling. `alpha=0.05` requests a 95% interval for one analysis.

```sh
silentwing evaluate examples/background.json --background examples/synthetic.csv --brief --out full.report.json
silentwing verify full.report.json --background examples/synthetic.csv
```

[calibrate request](background.json) · [512 synthetic rows](synthetic.csv)

## One missing slot

Each row starts with the omitted slot number, followed by the remaining energies in time order. For four slots, `3,1.14,0.72,1.33` contains energies for slots 1, 2 and 4.

Preselect at least two nonadjacent `omissions` and the row count for each. Use independent tasks from the same population, each exactly once. Include all listed omissions.

```sh
silentwing evaluate examples/partial.json --background examples/partial.csv --brief
```

[partial request](partial.json) · [500 synthetic rows](partial.csv)

`missing_radius` and `sampling_radius` bound the effects of missing data and finite row counts on the event probability.

## Compact reports

`summarize` converts `calibrate` to `counts` or `partial` to `partial_counts`. These requests replay from counts alone. Keep the source CSV for data audits.

```sh
silentwing summarize examples/partial.json --background examples/partial.csv --out hist.json
silentwing evaluate hist.json --out hist.report.json
silentwing verify hist.report.json
```

## Local distributions

Compare background laws that agree on each specified population distribution separately. If task IDs let you reconstruct the full sequence, use full rows.

| Mode | Observation design |
|---|---|
| `ambiguity` | `order` slots in [every contiguous window](window15.json) or [every subset](order15.json) |
| `panels` | Each entry in `omissions` defines a separate distribution missing that slot. Compare [clustered](cluster.json) and [spread](spread.json) positions |

`panels` requires at least two slots and unequal adjacent increments. With odd length and every omission included, all profiles are supported.

```sh
silentwing evaluate examples/cluster.json --brief
silentwing evaluate examples/spread.json --brief
```

## Read a report

- `optimal_error_sum` measures the minimum sum of false alarm and miss probabilities. `worst_case_gap` bounds the largest score difference between compatible laws and carries no verdict.
- `finite` covers the requested `m`. `limit` covers the case as `m` grows without bound. Decisions use the unrounded finite interval with a tolerance of `1e-12`.
- `--brief` rounds the display. `--out` writes full JSON to a new file. `verify` checks its hash and recomputes it. This cannot establish sample independence or model validity.
- Exit codes are `0` for a completed analysis or successful check, `1` for a mismatch and `2` for input errors. Read `result.decision` for the scientific verdict.
