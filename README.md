# Silent-Wing

**English** · [简体中文](README.zh-CN.md) · [Usage](examples/README.md) · [Experiments](research/README.md) · [Proofs](research/PROOFS.md)

**If every slot appears twice, can two models still give opposite verdicts on the full sequence?**

In covert communications, some evaluations [average detection errors across slots](https://www.mdpi.com/2079-9292/15/11/2481). Others let an observer [analyze multiple slots jointly](https://doi.org/10.1109/TWC.2025.3576095).

The distinction matters when neighboring slots share background power. Even perfectly measured windows can leave open which changes occur **together**. Silent-Wing bounds how much that uncertainty can change the full-sequence score and reports `inconclusive` when the evidence is insufficient.

## Reproduce opposite verdicts

Install with `python -m pip install .` from the repository root using Python 3.9+, then run

```sh
silentwing evaluate examples/matched-pass.json --brief
silentwing evaluate examples/matched-fail.json --brief
```

Three four-slot views of a six-slot task omit {1,6}, {2,3} and {4,5} respectively. The two background models give **identical joint distributions on each view**. Evaluating each complete model yields the following bounds.

| Background law | Full-sequence score | Target 0.50 |
|---|---:|---|
| Each pair shares with probability 1/3, all three together | [0.52472, 0.66465] | `pass` |
| Exactly one randomly chosen pair shares | [0, 0.13992] | `fail` |

The score is the minimum sum of false alarm and miss probabilities. Higher means harder to detect. Each slot has 50,000 conditionally independent complex samples. Collecting more independent rows of the same three views cannot resolve the ambiguity. [See the construction and assumptions](research/MASKS.md).

## Which observations should you keep?

Each row below is a separate distribution. Dark cells mark missing slots. Both designs have the same number of distributions, dimension, observation rank and coverage at every slot. Changing which slots disappear together changes the worst possible gap in the full-sequence score.

![Chain and triangle omissions with identical slot coverage, and the limiting gap ratio across copies](research/results/masks.png)

For $q$ copies of this pattern, the ratio of worst limiting gaps is $(4/3)^q$. **Exponential ratios are possible for any fixed number of missing slots per view.** When a fixed fraction of slots is missing, polynomially many views cannot produce an exponential ratio. [Multi-slot results and limits](research/MASKS.md).

**How much history matters?** In the [14-slot example](research/MASKS.md#how-much-memory-does-ambiguity-require), if each sharing decision depends on at most the previous seven, the chain determines the full score. The triangle still allows a gap of at least 0.11498 with $10^8$ samples per slot. With only one step of memory, both designs determine the score.

## Use your own data

| Available information | Start here |
|---|---|
| Known background law | [Edit a JSON request](examples/README.md#request) |
| Independent background measurements | [Full rows](examples/README.md#full-rows) · [Incomplete rows](examples/README.md#incomplete-rows) |
| Only local distributions or a sampling plan | [Compare omission patterns](examples/README.md#local-distributions) |

```sh
silentwing evaluate examples/spaced.json --brief --out spaced.report.json
silentwing verify spaced.report.json
```

[Python API](examples/README.md#python) · [Reproduction](research/README.md) · [MIT](LICENSE)
