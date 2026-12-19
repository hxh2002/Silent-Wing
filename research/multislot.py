"""Reproduce missing-slot results, independently matching actual marginal laws."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial
from pathlib import Path

import numpy as np
from scipy.linalg import qr
from validate import gap_lp, partitions

from silentwing import Mission, complete_masks, evaluate, masks, memory_threshold, summarize, verify
from silentwing.identification import _witness_lower

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
OUT = ROOT / "research" / "results"


def request(name):
    return json.loads((EX / f"{name}.json").read_text())


def direct(labels, rows):
    projected = []
    for mask in rows:
        kept = [v for v in range(labels.shape[1]) if v + 1 not in mask]
        changed = np.diff(labels[:, kept], axis=1) > 0
        patterns = changed @ (1 << np.arange(len(kept) - 1))
        projected.extend(patterns == j for j in np.unique(patterns))
    mat = np.unique(np.array(projected, dtype=float), axis=0)
    basis, r, indices = qr(mat.T, mode="economic", pivoting=True)
    rank = int((np.abs(np.diag(r)) > 1e-9).sum())
    # Test every consecutive all-redraw event in the projected row space.
    i, j = np.triu_indices(labels.shape[1], 1)
    events = (labels[:, j] - labels[:, i] == j - i).astype(float)
    q = basis[:, :rank]
    coeff = np.einsum("ir,ij->rj", q, events)
    residual = events - np.einsum("ir,rj->ij", q, coeff)
    assert np.isfinite(residual).all()
    hidden = np.max(np.abs(residual), axis=0) > 1e-8
    order = min((j - i - 1)[hidden], default=None)
    assert memory_threshold(labels.shape[1], rows) == order, (order, rows)
    target = (labels[:, -1] == labels.shape[1] - 1).astype(float)
    return rank, gap_lp(mat[indices[:rank]], target)


def families(t, rng):
    for h in range(2, t):
        all_sets = list(combinations(range(1, t + 1), h))
        if t <= 5:
            pool = all_sets
            label = "all_equal_size"
        else:
            pool = [r for r in all_sets if r[-1] - r[0] + 1 == h]
            label = "intervals"
        for size in range(1, len(pool) + 1):
            for rows in combinations(pool, size):
                yield label, rows
    if t >= 6:
        for _ in range(80):
            subset = rng.choice(
                np.arange(1, (1 << t) - 1), size=int(rng.integers(2, 10)), replace=False
            )
            yield "mixed", [tuple(i + 1 for i in range(t) if n & (1 << i)) for n in subset]


def validation():
    rng = np.random.default_rng(1220)
    types = Counter()
    methods = Counter()
    err = 0.0
    for t in range(3, 9):
        model = Mission(([0.0005, 0.005] * 4)[:t], 10**8)
        labels = partitions(t)
        for label, rows in families(t, rng):
            r = masks(model, rows)
            rank, width = direct(labels, rows)
            assert rank == r["dimension"], (t, rows, rank, r)
            l, u = map(Q, r["normalized"])
            assert l == u and abs(width - float(l)) < 1e-8, (t, rows, width, r)
            err = max(err, abs(width - float(l)))
            types[label] += 1
            methods.update(part["method"] for part in r.get("components", []))
        for size in (1, 2):
            mark = [i for i in range(1, t + 1) if (i - 1) % (size + 1) < size]
            mark = mark[: len(mark) // size * size]
            if not mark or len(mark) >= t:
                continue
            for h in range(1, len(mark) + 1):
                r = complete_masks(model, mark, h)
                rank, width = direct(labels, list(combinations(mark, h)))
                assert rank == r["dimension"] and abs(width - float(Q(r["normalized"][0]))) < 1e-8
                err = max(err, abs(width - float(Q(r["normalized"][0]))))
                types["complete"] += 1
    return {
        "cases": sum(types.values()),
        "breakdown": dict(types),
        "components": dict(methods),
        "max_error": err,
    }


def scales():
    rows = []
    for k in (2, 4, 8, 12, 16, 24, 32):
        t = 4 * k
        model = Mission([0.0005, 0.005] * (t // 2), 10**8)
        pair = [v for v in range(1, t + 1) if (v - 1) % 4 < 2]
        single = list(range(1, t + 1, 2))
        a, b = [complete_masks(model, s, k) for s in (pair, single)]
        assert a["dimension"] == b["dimension"] and a["panel_count"] == b["panel_count"] == comb(
            2 * k, k
        )
        x, y = [Q(r["normalized"][0]) for r in (a, b)]
        for r in a, b:
            cert = r["and_certificate"]
            n, d = cert["k"], cert["d"]
            sq = Q(factorial(n) ** 2, factorial(n - d - 1) * factorial(n + d + 1))
            assert 4 * sq / (n + 1) <= Q(cert["normalized"]) ** 2 <= 4 * sq
        rows.append(
            {
                "T": t,
                "h": k,
                "panels": comb(2 * k, k),
                "rank": a["dimension"],
                "paired": str(x),
                "separated": str(y),
                "ratio": float(x / y),
            }
        )
    return rows


def project(law, omit, t):
    counts = Counter()
    for edges, n in law.items():
        labels = [0]
        for j in range(1, t):
            labels.append(labels[-1] + int(j not in edges))
        kept = [x for i, x in enumerate(labels, 1) if i not in omit]
        counts[tuple(x == y for x, y in zip(kept, kept[1:]))] += n
    return counts


def memory_example():
    a, b = request("chain"), request("triangle")
    t = len(b["signal"])
    chain, triangle = [memory_threshold(t, r["omissions"]) for r in (a, b)]
    edges = [3, 6, 7, 10]
    assert chain == 9 and triangle == edges[-1] - edges[0] == 7
    laws = [{}, {}]
    for n in range(len(edges) + 1):
        laws[n % 2].update({s: 1 for s in combinations(edges, n)})
    assert all(project(laws[0], row, t) == project(laws[1], row, t) for row in b["omissions"])
    model = Mission(b["signal"], b["m"], b["lo"], b["hi"])
    witness = _witness_lower(model, None, edges)
    assert witness["separation"] > 0.11498
    return {"chain_order": chain, "triangle_order": triangle, "edges": edges, **witness}


def decision_flip():
    # Compare exact restricted partition frequencies, before rounding model weights.
    out = []
    for signal, m, target, units in [
        ([0.001, 0.055] * 3, 50000, 0.5, 3),
        ([0.0001, 0.001] * 3, 500000000, 0.99, 300),
    ]:
        req = request("blocks")
        del req["omissions"]
        req.update(analysis="mixture", signal=signal, m=m, target=target)
        laws = [{(): units - 1, (1, 3, 5): 1}, {(): units - 3, (1,): 1, (3,): 1, (5,): 1}]

        masks6 = [[1, 6], [2, 3], [4, 5]]
        assert all(project(laws[0], mask, 6) == project(laws[1], mask, 6) for mask in masks6)
        bounds = []
        for label, law in zip(("pass", "fail"), laws):
            req["components"] = [
                {"cuts": [i for i in range(1, 6) if i not in edges], "weight": n / units}
                for edges, n in law.items()
                if n
            ]
            r = evaluate(req)["result"]
            assert r["decision"] == label
            bounds.append(r["finite"])
            if units == 3:
                (EX / f"matched-{label}.json").write_text(json.dumps(req, indent=2) + "\n")
        out.append(
            {
                "m": m,
                "signal": signal,
                "target": target,
                "denominator": units,
                "omissions": masks6,
                "pass_interval": bounds[0],
                "fail_interval": bounds[1],
            }
        )
    return out


def examples():
    for name in ("blocks", "spaced", "chain", "triangle", "complete", "partial-blocks"):
        req = request(name)
        if name == "partial-blocks":
            data = np.loadtxt(EX / "synthetic.csv", delimiter=",")
            records = []
            for mask, rows in zip(req["omissions"], np.array_split(data, len(req["omissions"]))):
                kept = np.delete(rows, np.array(mask) - 1, axis=1)
                records.append(np.column_stack([np.tile(mask, (len(rows), 1)), kept]))
            y = np.concatenate(records)
            np.savetxt(EX / "partial-blocks.csv", y, fmt="%.12g", delimiter=",")
            raw = evaluate(req, y)
            req = summarize(req, y)
        rep = evaluate(req)
        assert verify(rep)
        if name == "partial-blocks":
            assert rep["result"] == raw["result"]
        (OUT / f"{name}.report.json").write_text(json.dumps(rep, indent=2) + "\n")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    examples()
    summary = validation()
    print(summary, flush=True)
    rows = scales()
    print([(r["T"], r["ratio"]) for r in rows])
    (OUT / "multislot.json").write_text(
        json.dumps(
            {
                "validation": summary,
                "memory": memory_example(),
                "decision_flip": decision_flip(),
                "fixed_fraction": rows,
            },
            indent=2,
        )
        + "\n"
    )
