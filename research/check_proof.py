"""Independent check of discrete factors and omission certificates. Standard library only."""

import json
import sys
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path


def require(value):
    if not value:
        raise ValueError("invalid rational certificate")


def check(c):
    k, d = c["k"], c["d"]
    gap = Q(c["normalized"])
    if d >= k:
        require(gap == 0)
        return
    for key in ("high", "low"):
        require(set(c[key]) <= {str(j) for j in range(k + 1)})
    high, low = ([Q(c[key].get(str(j), "0")) for j in range(k + 1)] for key in ("high", "low"))
    for law in high, low:
        require(min(law) >= 0 and sum(law) == 1)
    require(high[0] - low[0] == gap)
    for l in range(1, d + 1):
        require(sum((u - v) * comb(j, l) for j, (u, v) in enumerate(zip(high, low))) == 0)
    # Reconstruct the polynomial from divided differences, independently of Lagrange code.
    nodes = c["nodes"]
    require(len(nodes) == d + 1 and nodes == sorted(set(nodes)) and 1 <= nodes[0] <= nodes[-1] <= k)
    values = [(-1) ** i * gap / 2 for i in range(d + 1)]
    for l in range(1, d + 1):
        for j in range(d, l - 1, -1):
            values[j] = (values[j] - values[j - 1]) / (nodes[j] - nodes[j - l])
    for j in range(k + 1):
        p = values[-1]
        for i in range(d - 1, -1, -1):
            p = values[i] + (j - nodes[i]) * p
        require(abs(p - int(j == 0)) <= gap / 2)


def check_panels(request, result):
    """Check an upper packing and a matching-size cover of the marked slots."""
    T = len(request["signal"])
    S = request["omissions"]
    require(request["analysis"] == "panels" and result["design"] == "panels")
    require(
        T >= 2
        and len(S) == result["panel_count"]
        and S == sorted(set(S))
        and 1 <= S[0] <= S[-1] <= T
    )
    p = len(S)
    invisible = 2 ** (T - p - 1) if p < T else int(T % 2 == 0)
    require(result["dimension"] == 2 ** (T - 1) - invisible)
    if invisible == 0:
        require(result["finite"] == result["limit"] == [0.0, 0.0])
        return
    s = request["signal"]
    require(all(x != y for x, y in zip(s, s[1:])))
    vertices = result["independent_omissions"]
    edges = result["finite_witness"]["edges"]
    c = len(vertices)
    require(set(vertices) <= set(S) and all(b - a >= 2 for a, b in zip(vertices, vertices[1:])))
    require(c == len(edges) == len(set(edges)) and 1 <= min(edges) <= max(edges) < T)
    for v in S:
        require(sum(e == v or e == v - 1 for e in edges) == 1)
    cert = result["and_certificate"]
    require((cert["k"], cert["d"]) == (c, c - 1) and Q(cert["normalized"]) == Q(1, 2 ** (c - 1)))
    check(cert)
    # For small instances also check the actual marginal laws by enumeration.
    # Do not compare latent block IDs. After a slot is removed, only the
    # equivalence relation on the remaining slots is observable.
    if c <= 10:
        laws = [[Counter() for v in S] for parity in range(2)]
        counts = [Counter(), Counter()]
        for mask in range(1 << c):
            chosen = {e for j, e in enumerate(edges) if mask >> j & 1}
            parity = len(chosen) % 2
            counts[parity][len(chosen)] += 1
            labels = [0]
            for i in range(1, T):
                labels.append(labels[-1] + int(i not in chosen))
            for j, v in enumerate(S):
                kept = labels[: v - 1] + labels[v:]
                pattern = tuple(x == y for x, y in zip(kept, kept[1:]))
                laws[parity][j][pattern] += 1
        require(laws[0] == laws[1])
        for count, key in zip(counts, ("high", "low")):
            require({str(j): str(Q(n, 1 << (c - 1))) for j, n in count.items()} == cert[key])


def check_partial(request, result):
    # Reconstruct weights via the recurrence, independently of the binomial tail formula.
    ids = request["omissions"]
    c = len(ids)
    require(c >= 2 and 1 <= ids[0] <= ids[-1] <= len(request["signal"]))
    require(all(y - x >= 2 for x, y in zip(ids, ids[1:])))
    a = [Q(x) for x in result["weights"]]
    require(len(a) == c)
    for l in range(c + 1):
        require(((c - l) * a[l % c] + l * a[l - 1]) / c == int(l == 0) - Q((-1) ** l, 1 << c))
    hist = request["summary"]["histograms"]
    require(len(hist) == c and list(map(sum, hist)) == result["stratum_sizes"])
    require(
        all(len(h) == c and sum(h) > 0 and all(type(v) is int and v >= 0 for v in h) for h in hist)
    )
    estimate = sum(sum(x * y for x, y in zip(a, h)) / sum(h) for h in hist) / c
    require(float(estimate) == result["center"] and result["missing_radius"] == float(Q(1, 1 << c)))


def check_file(path):
    obj = json.loads(path.read_text())
    if isinstance(obj, dict) and obj["request"]["analysis"] == "partial_counts":
        check_partial(obj["request"], obj["result"])
        return 1
    if isinstance(obj, dict) and obj["result"].get("design") == "panels":
        check_panels(obj["request"], obj["result"])
        return 1
    items = obj if isinstance(obj, list) else [obj["result"]]
    require(len(items) > 0)
    for item in items:
        check(item["and_certificate"])
    return len(items)


if __name__ == "__main__":
    out = Path(__file__).parent / "results"
    paths = list(map(Path, sys.argv[1:])) or [
        out / "orders.json",
        out / "cluster.report.json",
        out / "spread.report.json",
        out / "partial-high.report.json",
        out / "partial-low.report.json",
    ]
    print("Discrete certificates checked with exact fractions:", sum(check_file(p) for p in paths))
