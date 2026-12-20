# Silent-Wing · Evaluating wireless covert communication

**English** · [简体中文](README.zh-CN.md) · [User guide](examples/README.md) · [Experiments](research/README.md) · [Proofs](research/PROOFS.md)

A wireless sensor occasionally sends a message to a base station. Even if the message is encrypted, someone nearby may still notice **that the sensor transmitted**. Covert communication asks how to make the transmission itself hard to detect.

**Silent-Wing is a Python tool for assessing how easily an observer could detect a wireless transmission.** Give it the planned signal power over time and what you know about the background noise. It bounds how accurately an observer could tell whether the sensor transmitted. Before collecting data, you can also compare recording plans to see which leaves less uncertainty.

## Why can a short recording be misleading?

Suppose the signal alternates between weak and strong. A single rise in received power could just be a change in background noise. If the background stays steady across two readings, the difference between them can reveal the signal.

Some studies [average detection errors across time slots](https://www.mdpi.com/2079-9292/15/11/2481). Others let the observer [make one decision after listening to the entire transmission](https://doi.org/10.1109/TWC.2025.3576095). We study the second case, with a practical complication. **The observer can listen the whole time, but the person evaluating the system may have only fragments of background recordings.** Are those fragments enough?

## An example with room for four of six readings

Divide each recording into six short periods called **slots**. Record the background repeatedly while the sensor is silent. Each time, keep four slots according to one row below. The rows come from different trials, so we cannot stitch them into one complete recording.

| Slots kept | Pair 1–2 | Pair 3–4 | Pair 5–6 |
|---|:---:|:---:|:---:|
| 1, 2, 3, 6 | **1　2** | 3　— | —　6 |
| 2, 3, 4, 5 | —　2 | **3　4** | 5　— |
| 1, 4, 5, 6 | 1　— | —　4 | **5　6** |

Every slot appears twice. The bold numbers show that each row contains just one complete pair. Call a pair *steady* if its two slots have the same underlying noise power. Individual readings can still fluctuate. Consider two environments.

- **In A**, all three pairs are steady one third of the time. Otherwise none are steady.
- **In B**, exactly one pair is steady each time, with each pair equally likely.

Pick any pair. It is steady one third of the time in either environment. In this model, even the four readings in each row follow exactly the same joint distribution in A and B. Yet B always gives the observer a steady pair to compare. A gives the observer none two thirds of the time.

**That difference changes the verdict.** Suppose transmission and silence are equally likely. We set a goal that even the best observer should be correct at most 75% of the time. Evaluating the same signal under each complete background model gives these bounds.

| Environment | Best accuracy after observing all six slots | Verdict |
|---|---:|---|
| [A](examples/matched-pass.json) | Below 74% | Pass |
| [B](examples/matched-fail.json) | Above 93% | Fail |

An evaluation that assumes A when the actual environment is B would approve a transmission that is easy to detect. The stored fragments cannot rule out that mistake.

## Can we tell A and B apart with the same storage?

Repeating the original recording plan can never distinguish A from B. Try keeping two complete pairs each time. The three choices are `1 2 3 4`, `1 2 5 6` and `3 4 5 6`. Every slot still appears twice.

Now we can ask **whether the first two pairs are ever steady together**. That happens one third of the time in A and never in B. Repeated measurements of the first four slots can distinguish these environments statistically. [Why those four slots suffice](research/MASKS.md#six-slots-opposite-verdicts)

## Run the example

With Python 3.9 or later installed, open a terminal in the project folder and run

```sh
python -m pip install .
silentwing evaluate examples/matched-pass.json --brief
silentwing evaluate examples/matched-fail.json --brief
```

```text
pass  finite=[0.524728, 0.664641]  target=0.5
fail  finite=[0.000000, 0.139913]  target=0.5
```

The **covertness score** adds the probability of a false alarm during silence to the probability of missing a transmission, minimized over all observers. A score near 1 means detection is hard. With equally likely transmission and silence, best accuracy is 1 minus half the score. A minimum score of `target=0.5` therefore caps accuracy at 75%.

`finite` gives lower and upper bounds on the score. An interval above the target passes, one below fails, and insufficient evidence yields `inconclusive`. The two files specify the complete models for A and B. These [bounds](research/MASKS.md) assume 50,000 samples per slot and have yet to be validated on radio hardware.

## Use your own data

| Goal | Start here |
|---|---|
| Compare recording plans before collecting data | [Compare which slots to keep](examples/README.md#local-distributions) |
| Assess a planned transmission using measurements taken during silence | [Full recordings](examples/README.md#full-rows) · [Incomplete recordings](examples/README.md#incomplete-rows) |
| Calculate a score from a known model of background changes | [Set model parameters](examples/README.md#request) |

## How far does this finding extend?

In [a longer example](research/README.md), two plans store the same amount of data and cover every slot equally often. Yet the worst-case range of possible scores is **about 315 times as wide** under one plan as under the other. This measures uncertainty in the evaluation. It does not mean the transmission is 315 times harder to detect.

We proved that this ratio can grow exponentially with the length of the transmission for any fixed number of missing slots per recording. The picture changes when a fixed fraction of slots is missing or when background changes depend on only a short history. [General results and assumptions](research/MASKS.md)

[Python API](examples/README.md#python) · [Reproduce the results](research/README.md) · [MITNC-1.0 license](LICENSE)
