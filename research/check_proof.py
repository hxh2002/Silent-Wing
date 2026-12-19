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
    require(c >= 2)
    groups = ids if isinstance(ids[0], list) else [[v] for v in ids]
    require(
        all(
            len(x) == len(groups[0])
            and x == sorted(set(x))
            and 1 <= x[0] <= x[-1] <= len(request["signal"])
            for x in groups
        )
    )
    for i, g in enumerate(groups):
        require(all(abs(x - y) > 1 for other in groups[:i] for x in g for y in other))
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


def check_masks(request, result):
    from itertools import combinations

    t = len(request["signal"])
    require(all(a != b for a, b in zip(request["signal"], request["signal"][1:])))
    if request["analysis"] == "complete_masks":
        mark = request["marked"]
        h = request["missing"]
        size = result["group_size"]
        require(size in (1, 2) and mark == sorted(set(mark)) and 1 <= mark[0] <= mark[-1] <= t)
        require(1 <= h <= len(mark) < t and len(mark) % size == 0)
        require(
            all((v - u == 1) == (j % size != 0) for j, (u, v) in enumerate(zip(mark, mark[1:]), 1))
        )
        k = len(mark) // size
        cert = result["and_certificate"]
        check(cert)
        require(cert["k"] == k and cert["d"] == k - (h + size - 1) // size)
        require(result["normalized"] == [cert["normalized"]] * 2)
        require(result["panel_count"] == comb(len(mark), h))
        require(
            result["dimension"]
            == sum(comb(len(mark), i) for i in range(len(mark) - h + 1)) * 2 ** (t - len(mark) - 1)
        )
        return
    masks = request["omissions"]
    require(len(masks) == result["panel_count"])
    require(all(m == sorted(set(m)) and 1 <= m[0] <= m[-1] <= t for m in masks))
    if len(masks) <= 16:
        rank = 0
        for i in range(1, len(masks) + 1):
            for subset in combinations(masks, i):
                free = t - len(set().union(*subset))
                rank += (-1) ** (i + 1) * 2 ** max(0, free - 1)
        require(rank == result["dimension"])
    if result["method"] == "full_rank":
        require(t % 2 and all([i] in masks for i in range(1, t + 1)))
        require(result["normalized"] == ["0", "0"])
        return
    seen = []
    occupied = set()
    gap = Q(2)
    for part in result["components"]:
        ids = part["mask_ids"]
        seen.extend(ids)
        rows = [masks[i - 1] for i in ids]
        neighborhoods = [{e for e in range(1, t) if e in row or e + 1 in row} for row in rows]
        combined = set().union(*neighborhoods)
        require(not occupied & combined)
        occupied.update(combined)
        if part["method"] == "private_edges":
            edges = part["private_edges"]
            require(
                len(edges) == len(rows) and all(abs(x - y) > 1 for x, y in combinations(edges, 2))
            )
            for j, e in enumerate(edges):
                require(
                    1 <= e < t
                    and all((e in hood) == (i != j) for i, hood in enumerate(neighborhoods))
                )
            factor = Q(len(edges) - 1, len(edges))
        elif part["method"] == "packing_cover":
            packed = [neighborhoods[i - 1] for i in part["packing"]]
            require(all(not a & b for a, b in combinations(packed, 2)))
            edges = part["cover_edges"]
            require(len(set(edges)) == len(edges) == len(packed) > 0 and set(edges) <= combined)
            require(all(any((v - 1 in edges) != (v in edges) for v in row) for row in rows))
            factor = Q(1, 2 ** (len(edges) - 1))
        else:
            raise ValueError("this checker supports sharp combinatorial masks only")
        require([Q(x) for x in part["normalized"]] == [factor, factor])
        gap *= factor / 2
    require(sorted(seen) == list(range(1, len(masks) + 1)))
    require(result["normalized"] == [str(gap)] * 2)


def check_file(path):
    obj = json.loads(path.read_text())
    if isinstance(obj, dict) and obj["request"]["analysis"] == "partial_counts":
        check_partial(obj["request"], obj["result"])
        return 1
    if isinstance(obj, dict) and obj["request"]["analysis"] in ("masks", "complete_masks"):
        check_masks(obj["request"], obj["result"])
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
        *(
            out / f"{name}.report.json"
            for name in ("blocks", "spaced", "chain", "triangle", "complete", "partial-blocks")
        ),
    ]
    print("Discrete certificates checked with exact fractions:", sum(check_file(p) for p in paths))
