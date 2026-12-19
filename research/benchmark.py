"""Reproduce a window witness, the one-bit calibration and an independent likelihood check."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, roots_legendre

from silentwing import Mission, ambiguity, evaluate, summarize, verify
from silentwing.finite import slack

OUT = Path(__file__).resolve().parent / "results"
EXAMPLES = OUT.parents[1] / "examples"


def window_data(mode, n=10000):
    """Only the two outermost edges can share a background value."""
    rng = np.random.default_rng(2061 if mode == "high" else 2062)
    req = json.loads((EXAMPLES / "background.json").read_text())
    u = np.exp(rng.uniform(log(req["lo"]), log(req["hi"]), (n, 16)))
    bit = rng.integers(0, 2, n).astype(bool)
    u[bit, 1] = u[bit, 0]
    last = bit if mode == "high" else ~bit
    u[last, -1] = u[last, -2]
    return req, u * rng.gamma(req["m"], 1 / req["m"], u.shape)


def drop_one(y, omissions):
    # One stratum per row. No task appears twice. Assignment is independent of energies.
    parts = []
    for slot, rows in zip(omissions, np.array_split(y, len(omissions))):
        parts.append(np.column_stack([np.full(len(rows), slot), np.delete(rows, slot - 1, axis=1)]))
    return np.concatenate(parts)


def calibration():
    runs = {}
    for mode in ("high", "low"):
        req, y = window_data(mode)
        summary = summarize(req, y)
        full = evaluate(req, y)
        report = evaluate(summary)
        assert report["result"] == full["result"] and verify(report)
        (OUT / f"{mode}.report.json").write_text(json.dumps(report, indent=2) + "\n")
        runs[mode] = {"raw_hash": full["background_sha256"], "result": full["result"]}
        partial = json.loads((EXAMPLES / "partial.json").read_text())
        observed = drop_one(y, partial["omissions"])
        compact = evaluate(summarize(partial, observed))
        raw = evaluate(partial, observed)
        assert compact["result"] == raw["result"] and verify(compact)
        assert (
            raw["result"]["p0_interval"][0]
            <= full["result"]["hits"] / len(y)
            <= raw["result"]["p0_interval"][1]
        )
        (OUT / f"partial-{mode}.report.json").write_text(json.dumps(compact, indent=2) + "\n")
        runs[mode]["partial_raw_hash"] = raw["background_sha256"]
        runs[mode]["partial_result"] = compact["result"]
        if mode == "high":
            np.savetxt(EXAMPLES / "partial.csv", observed[::20], delimiter=",", fmt="%.12g")
            np.savetxt(EXAMPLES / "synthetic.csv", y[:512], delimiter=",", fmt="%.12g")
    return runs


def reuse_stress():
    """Exact binomial coverage for event estimation alone, before physical bounds."""
    from math import ceil, floor

    from scipy.stats import binom

    from silentwing.partial import weights

    a = weights(8)
    radius = 1 / 256 + float(max(a) - min(a)) * sqrt(log(40) / 20000)
    out = {}
    assert a[0] - a[-1] == 1
    for label, n in [("independent", 10000), ("reused", 1250)]:
        lo = ceil((0.5 - radius - float(a[-1])) * n)
        hi = floor((0.5 + radius - float(a[-1])) * n)
        out[label] = {
            "draws": n,
            "accepted_counts": [lo, hi],
            "coverage": float(binom.cdf(hi, n, 0.5) - binom.cdf(lo - 1, n, 0.5)),
        }
    assert out["reused"]["coverage"] < 0.95 <= out["independent"]["coverage"]
    return out


def likelihood(model, energies, nodes):
    """Integrate the independent and common two-slot variance components.

    Under each hypothesis, cancel the common powers of the observed energies
    analytically before integrating. No path theorem or bounds are used here.
    """
    x, w = roots_legendre(nodes)
    u = np.exp(log(model.lo) + model.log_width * (x + 1) / 2)
    logw = np.log(w / 2)
    vals = []
    for chunk in np.array_split(energies, int(np.ceil(len(energies) / 256))):
        logdensity = []
        for h in (0, 1):
            v = u[None, None, :] + h * np.array(model.signal)[None, :, None]
            kernel = -model.m * (np.log(v) + chunk[:, :, None] / v)
            shared = logsumexp(kernel.sum(axis=1) + logw, axis=1)
            independent = logsumexp(kernel + logw, axis=2).sum(axis=1)
            logdensity.append(np.logaddexp(shared, independent) - log(2))
        vals.extend(np.exp(np.minimum(0, logdensity[1] - logdensity[0])))
    return np.asarray(vals)


def check_likelihood(n=24000):
    results = []
    for m in (20, 200, 2000, 10000):
        rng = np.random.default_rng(1207 + m)
        model = Mission([0.08, 0.55], m)
        u = np.exp(rng.uniform(log(model.lo), log(model.hi), (n, 2)))
        shared = rng.random(n) < 0.5
        u[shared, 1] = u[shared, 0]
        y = u * rng.gamma(m, 1 / m, u.shape)
        nodes = max(64, int(3 * sqrt(m)))
        low = likelihood(model, y, nodes)
        high = likelihood(model, y, 2 * nodes)
        limit = model.independent_limit(0.5)
        upper = min(1.0, limit + slack(model).total)
        se = high.std(ddof=1) / sqrt(n)
        assert limit - 5 * se < high.mean() < upper + 5 * se
        results.append(
            {
                "m": m,
                "n": n,
                "signal": list(model.signal),
                "nodes": [nodes, 2 * nodes],
                "mean": float(high.mean()),
                "mc_se": float(se),
                "quadrature_mean_abs_change": float(abs(high - low).mean()),
                "limit": limit,
                "upper": upper,
            }
        )
    return results


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    req = json.loads((EXAMPLES / "order3.json").read_text())
    model = Mission(req["signal"], req["m"], req["lo"], req["hi"])
    rows = []
    for design in ("subsets", "windows"):
        for r in range(1, 17):
            rows.append(ambiguity(model, r, design))
    for name in ("cluster", "spread"):
        request = json.loads((EXAMPLES / f"{name}.json").read_text())
        report = evaluate(request)
        assert verify(report)
        (OUT / f"{name}.report.json").write_text(json.dumps(report, indent=2) + "\n")
    (OUT / "orders.json").write_text(json.dumps(rows, indent=2) + "\n")
    runs = calibration()
    print({k: v["result"]["finite"] for k, v in runs.items()}, flush=True)
    results = check_likelihood()
    print(results)
    (OUT / "experiment.json").write_text(
        json.dumps(
            {"calibration": runs, "likelihood": results, "reuse_stress": reuse_stress()}, indent=2
        )
        + "\n"
    )
