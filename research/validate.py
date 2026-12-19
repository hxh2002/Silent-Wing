"""Cross-check the path theorem without building the observable run basis.

Enumerate partitions, project them onto actual sets of slots and match the
whole distribution of each restricted partition. Solve the resulting two-law
LP. A separate exact interpolation proof is provided by the public package.
"""

import json
from itertools import combinations, product
from math import log, prod
from pathlib import Path

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog

from silentwing import Mission, ambiguity, moment, needed_order, panels

OUT = Path(__file__).resolve().parent / "results"


def partitions(T):
    return np.array([[0, *np.cumsum(cuts)] for cuts in product([0, 1], repeat=T - 1)], dtype=int)


def projections(labels, r, design):
    T = labels.shape[1]
    if design == "subsets":
        sets = combinations(range(T), r)
    elif design == "windows":
        sets = [tuple(range(i, i + r)) for i in range(T - r + 1)]
    else:
        sets = [tuple(i for i in range(T) if i + 1 != v) for v in design]
    rows = []
    for ids in sets:
        distinct = np.diff(labels[:, ids], axis=1) > 0
        patterns = distinct @ (1 << np.arange(r - 1))
        rows.extend(patterns == j for j in np.unique(patterns))
    matrix = np.unique(np.array(rows, dtype=float), axis=0)
    _, R, indices = qr(matrix.T, mode="economic", pivoting=True)
    rank = int(np.sum(np.abs(np.diag(R)) > 1e-9))
    return matrix[indices[:rank]]


def scores(labels, s):
    # Direct integral over one latent draw per observed block.
    lo, hi = 10**-0.3, 10**0.3

    def score(row):
        terms = []
        for i in set(row):
            parts = {s[j] for j, x in enumerate(row) if x == i}
            if len(parts) > 1:
                return 0.0
            terms.append(max(0.0, log(hi / (lo + parts.pop())) / log(hi / lo)))
        return prod(terms)

    return np.array(list(map(score, labels)))


def gap_lp(matrix, c):
    size = len(c)
    eq = np.vstack([np.c_[matrix, -matrix], np.r_[np.ones(size), np.zeros(size)]])
    r = linprog(np.r_[-c, c], A_eq=eq, b_eq=np.r_[np.zeros(len(matrix)), 1.0], method="highs")
    if not r.success:
        raise RuntimeError(r.message)
    return float(-r.fun)


def validate_paths(max_t=8):
    rows = []
    for T in range(1, max_t + 1):
        labels = partitions(T)
        signals = [
            [0.13, 0.24, 0.05, 0.4, 0.3, 0.12, 0.27, 0.22][:T],
            [0.16] * T,
            ([0.17, 0.17, 0.0, 0.0, 0.13] * 2)[:T],
        ]
        for design in ("subsets", "windows"):
            for r in range(1, T + 1):
                matrix = projections(labels, r, design)
                for index, s in enumerate(signals):
                    expected = ambiguity(Mission(s, 10**6), r, design)
                    gap = gap_lp(matrix, scores(labels, s))
                    l, u = expected["limit"]
                    assert len(matrix) == expected["dimension"]
                    assert l - 1.0e-8 <= gap <= u + 1.0e-8, (T, r, design, index, l, gap, u)
                    rows.append(
                        {
                            "T": T,
                            "r": r,
                            "design": design,
                            "profile": index,
                            "rank": len(matrix),
                            "direct": gap,
                            "interval": [l, u],
                            "exact": expected["kind"] != "limit_bounds",
                        }
                    )
    return rows


def validate_panels(max_t=7):
    rows = []
    for T in range(2, max_t + 1):
        labels = partitions(T)
        sig = [0.13, 0.24, 0.05, 0.4, 0.3, 0.12, 0.27, 0.22][:T]
        m = Mission(sig, 10**6)
        objective = scores(labels, sig)
        for count in range(1, T + 1):
            for omitted in combinations(range(1, T + 1), count):
                matrix = projections(labels, T - 1, omitted)
                gap = gap_lp(matrix, objective)
                row = panels(m, omitted)
                assert len(matrix) == row["dimension"]
                assert abs(row["limit"][0] - gap) < 1e-8, (T, omitted, gap, row)
                rows.append(
                    {
                        "T": T,
                        "omissions": omitted,
                        "rank": len(matrix),
                        "direct": gap,
                        "formula": row["limit"][0],
                    }
                )
    return rows


def validate_order():
    # Direct Boolean finite differences, no matching algorithm.
    checks = 0
    for T in range(1, 8):
        labels = partitions(T)
        for s in product((0.0, 0.47), repeat=T):
            coeff = scores(labels, s)[::-1].copy()
            for j in range(T - 1):
                idx = np.flatnonzero(np.arange(len(coeff)) & (1 << j))
                coeff[idx] -= coeff[idx ^ (1 << j)]
            nonzero = np.flatnonzero(abs(coeff) > 1e-9)

            def needed(mask):
                return 2 * sum(
                    bit == "1" and prev == "0"
                    for bit, prev in zip(bin(mask)[2:], "0" + bin(mask)[2:])
                )

            assert max(map(needed, nonzero), default=0) == needed_order(Mission(s, 1))
            checks += 1
    return checks


def simulate():
    """Draw noise from correlated contiguous partitions, then raw complex samples."""
    rng = np.random.default_rng(1601)
    n, T, m = 30000, 6, 64
    model = Mission([0.005] * T, m)
    share = rng.random((n, T - 1)) < rng.uniform(0.15, 0.95, (n, 1))
    u = np.exp(rng.uniform(log(model.lo), log(model.hi), (n, T)))
    for i in range(1, T):
        u[:, i] = np.where(share[:, i - 1], u[:, i - 1], u[:, i])
    obs = np.empty_like(u)
    for i in range(T):
        z = rng.standard_normal((n, m)) + 1j * rng.standard_normal((n, m))
        obs[:, i] = u[:, i] * np.mean(abs(z) ** 2, axis=1) / 2
    rows = []
    for k in range(1, T):
        for edges in combinations(range(1, T), k):
            result = moment(model, obs, edges)
            truth = share[:, np.array(edges) - 1].all(axis=1).mean()
            rows.append(dict(edges=edges, latent=float(truth), **result))
    assert max(abs(x["estimate"] - x["latent"]) for x in rows) < 0.05
    return rows


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    paths = validate_paths()
    panel_rows = validate_panels()
    summary = {
        "panel_cases": len(panel_rows),
        "panel_max_error": max(abs(r["direct"] - r["formula"]) for r in panel_rows),
        "lp_cases": len(paths),
        "exact_cases": sum(x["exact"] for x in paths),
        "max_error_exact": max(abs(x["interval"][0] - x["direct"]) for x in paths if x["exact"]),
        "order_checks": validate_order(),
    }
    rows = simulate()
    summary.update(
        moment_checks=len(rows),
        moment_max_error=max(abs(x["estimate"] - x["latent"]) for x in rows),
    )
    print(summary)
    (OUT / "validation.json").write_text(
        json.dumps(
            {"summary": summary, "paths": paths, "panels": panel_rows, "moments": rows}, indent=2
        )
        + "\n"
    )
