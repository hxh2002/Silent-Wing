"""Observation designs specified by the slots missing from each marginal."""

from collections import Counter, deque
from fractions import Fraction as Q
from math import comb, prod

from .finite import gap_slack
from .identification import _witness_lower, certificate, panel_witness, verify_certificate
from .model import integer, vector


def _slots(T, values):
    row = tuple(integer(x, "slot") for x in vector(values, "slots"))
    if not row or any(a >= b for a, b in zip(row, row[1:])) or row[-1] > T:
        raise ValueError("expected nonempty, strictly increasing slot numbers in 1..T")
    return row


def _rows(T, omissions):
    rows = [_slots(T, row) for row in vector(omissions, "omissions")]
    if not rows or len(rows) != len(set(rows)) or any(len(row) == T for row in rows):
        raise ValueError("use distinct masks, with at least one observed slot per mask")
    return rows


def memory_threshold(T, omissions):
    """First Markov order allowing distinct compatible edge laws, or None.

    Transitions can vary over time. Order zero means independent edge flags.
    """
    T = integer(T, "T", 2)
    rows = _rows(T, omissions)
    incident = [[] for _ in range(T + 1)]
    for j, row in enumerate(rows):
        for i in row:
            incident[i].append(j)
    active = [deque() for _ in rows]
    forced = Counter()
    missing = len(rows)

    def update(slot, add):
        nonlocal missing
        for j in incident[slot]:
            hits = active[j]
            if len(hits) == 1:
                forced[hits[0]] -= 1
                if not forced[hits[0]]:
                    del forced[hits[0]]
            if add:
                missing -= int(not hits)
                hits.append(slot)
            else:
                hits.popleft()
                missing += int(not hits)
            if len(hits) == 1:
                forced[hits[0]] += 1

    left, best = 1, None
    for right in range(1, T + 1):
        update(right, True)
        while not missing:
            length = right - left + 1
            # An odd interval needs one removable slot to form an even hit set.
            if length % 2 and len(forced) == length:
                break
            order = length - 2
            if best is None or order < best:
                best = order
            update(left, False)
            left += 1
    return best


def _changing(model):
    if model.T < 2 or any(x == y for x, y in zip(model.signal, model.signal[1:])):
        raise ValueError("mask designs require at least two slots and unequal adjacent increments")


def _rank(T, rows):
    # Count even endpoint sets hitting every mask, by the masks still waiting
    # for their first selected slot. The complement is the observable rank.
    incident = [0] * (T + 1)
    starts, ends = incident.copy(), incident.copy()
    for j, row in enumerate(rows):
        flag = 1 << j
        starts[row[0]] |= flag
        ends[row[-1]] |= flag
        for v in row:
            incident[v] |= flag
    states = {0: (1, 0)}
    for i in range(1, T + 1):
        new = {}
        for waiting, (even, odd) in states.items():
            pending = waiting | starts[i]
            hit = pending & ~incident[i]
            a, b = new.get(hit, (0, 0))
            new[hit] = a + odd, b + even
            if not pending & ends[i]:
                a, b = new.get(pending, (0, 0))
                new[pending] = a + even, b + odd
        if len(new) > 65536:
            return None
        states = new
    return (1 << (T - 1)) - states[0][0]


def _neighborhood(T, row):
    return {e for v in row for e in (v - 1, v) if 1 <= e < T}


def _packing(T, rows):
    used = set()
    indices, edges = [], []
    for j in sorted(range(len(rows)), key=lambda j: rows[j][-1]):
        hood = _neighborhood(T, rows[j])
        if not used.intersection(hood):
            indices.append(j + 1)
            used.update(hood)
            edges.append(max(hood))
    return indices, edges


def _hits(rows, edges):
    endpoints = set()
    for i in edges:
        endpoints.symmetric_difference_update((i, i + 1))
    return all(endpoints.intersection(row) for row in rows)


def _cover(T, rows):
    # Select representatives avoiding one unforced vertex on an odd path.
    forced = {r[0] for r in rows if len(r) == 1}
    avoid = next((i for i in range(1, T + 1) if i not in forced), None)
    reps = set()
    for r in sorted(rows, key=len):
        if not reps.intersection(r):
            reps.add(next(x for x in r if x != avoid))
    return panel_witness(T, sorted(reps))[1]


def _transform(values, inverse=False):
    """Superset zeta transform or its inverse in exact arithmetic."""
    out = list(values)
    bit = 1
    while bit < len(out):
        for i in range(len(out)):
            if not i & bit:
                if inverse:
                    out[i] -= out[i | bit]
                else:
                    out[i] += out[i | bit]
        bit *= 2
    return out


def _rational_lp(basis, rows):
    """Use a numerical LP to propose a signed witness and an approximant.

    Project the witness onto the exact kernel and measure the dual residual
    at every point. Agreement of these rational bounds proves sharpness.
    """
    import numpy as np
    from scipy.optimize import linprog

    n = 1 << len(basis)
    incident = {
        v: sum(1 << i for i, e in enumerate(basis) if v in (e, e + 1)) for r in rows for v in r
    }
    visible = [
        a
        for a in range(n)
        if any(all(bin(a & incident[v]).count("1") != 1 for v in r) for r in rows)
    ]
    flags = np.arange(n)
    v = ((flags[None, :] & np.array(visible)[:, None]) == np.array(visible)[:, None]).astype(float)
    target = np.zeros(n)
    target[0] = 1
    eq = np.vstack([np.c_[v, -v], np.r_[np.ones(n), np.zeros(n)]])
    fit = linprog(
        np.r_[-target, target], A_eq=eq, b_eq=np.r_[np.zeros(len(v)), 1.0], method="highs"
    )
    if not fit.success:
        raise ArithmeticError(fit.message)

    def rational(x):
        return Q(float(x)).limit_denominator(1_000_000)

    moments = _transform(map(rational, fit.x[:n] - fit.x[n:]))
    coefficients = [Q(0)] * n
    for a, value in zip(visible, fit.eqlin.marginals[:-1]):
        moments[a] = Q(0)
        coefficients[a] = -rational(value)
    signed = _transform(moments, inverse=True)
    mass = sum(abs(x) for x in signed) / 2
    lo = abs(signed[0]) / mass if mass else Q(0)
    residual = _transform(coefficients[::-1])[::-1]
    residual[0] -= 1
    hi = min(Q(1), max(residual) - min(residual))
    if lo > hi or sum(signed) != 0:
        raise ArithmeticError("inconsistent rational bounds")
    return lo, hi


def _report(model, design, count, rank, lo, hi, method, **extra):
    weight = prod(model.weights)
    low, high = weight * float(lo), weight * float(hi)
    eps, fraction = gap_slack(model)
    finite = [max(0.0, low - eps), min(1 - model.shared_affinity_lower(), high + eps)]
    if rank == 1 << (model.T - 1):
        finite = [0.0, 0.0]
    return dict(
        quantity="worst_case_gap",
        design=design,
        panel_count=count,
        dimension=rank,
        normalized=[str(lo), str(hi)],
        method=method,
        limit=[low, high],
        finite=finite,
        kind="sharp_limit" if lo == hi else "limit_bounds",
        uniform_slack=eps,
        slack_fraction=fraction,
        **extra,
    )


def _components(T, rows):
    """Connect masks sharing at least one incident edge."""
    parent = list(range(len(rows)))

    def root(j):
        while parent[j] != j:
            parent[j] = parent[parent[j]]
            j = parent[j]
        return j

    owner = {}
    for i, row in enumerate(rows):
        for e in _neighborhood(T, row):
            j = owner.setdefault(e, i)
            parent[root(i)] = root(j)
    parts = {}
    for i in range(len(rows)):
        parts.setdefault(root(i), []).append(i)
    return list(parts.values())


def _private_edges(T, rows):
    # An edge visible in exactly one marginal. Nonadjacency prevents any
    # additional information from a run spanning a missing slot.
    all_edges = set()
    counts = {}
    hoods = []
    for row in rows:
        hood = _neighborhood(T, row)
        hoods.append(hood)
        all_edges.update(hood)
        for e in hood:
            counts[e] = counts.get(e, 0) + 1
    if max(counts.values()) == len(rows):
        return None
    chosen = []
    candidates = {e for e in all_edges if counts[e] == len(rows) - 1}
    if len(candidates) < len(rows):
        return []
    for hood in hoods:
        choices = candidates - hood
        if not choices:
            return []
        e = min(choices)
        chosen.append(e)
        candidates.difference_update((e - 1, e, e + 1))
    return chosen


def _factor(T, rows):
    packing, edges = _packing(T, rows)
    if not _hits(rows, edges):
        edges = _cover(T, rows)
    if edges is None or not _hits(rows, edges):
        raise ArithmeticError("invalid endpoint cover")
    lo, hi = Q(1, 2 ** (len(edges) - 1)), Q(1, 2 ** (len(packing) - 1))
    method = "packing_cover"
    private = []
    if lo < hi:
        private = _private_edges(T, rows)
        if private is not None:
            hi = min(hi, Q(len(rows) - 1, len(rows)))
            if private:
                lo = hi
                method = "private_edges"
        basis = sorted(set().union(*(_neighborhood(T, r) for r in rows)))
        if lo < hi and len(basis) <= 9:
            a, b = _rational_lp(basis, rows)
            lo, hi = max(a, lo), min(b, hi)
            method = "rational_lp"
    if lo > hi:
        raise ArithmeticError("inconsistent mask bounds")
    return (
        lo,
        hi,
        {
            "method": method,
            "normalized": [str(lo), str(hi)],
            "packing": packing,
            "cover_edges": edges,
            "private_edges": private or [],
        },
    )


def masks(model, omissions):
    """One sorted list of missing slots per marginal. Lists may overlap."""
    _changing(model)
    T = model.T
    rows = _rows(T, omissions)
    rank = _rank(T, rows)
    if rank == 1 << (T - 1) or (T % 2 and sum(len(r) == 1 for r in rows) == T):
        return _report(model, "masks", len(rows), 1 << (T - 1), Q(0), Q(0), "full_rank")
    lo = hi = Q(2)
    parts = []
    edges = []
    for ids in _components(T, rows):
        a, b, proof = _factor(T, [rows[i] for i in ids])
        lo *= a / 2
        hi *= b / 2
        edges.extend(proof["cover_edges"])
        parts.append(dict(proof, mask_ids=[i + 1 for i in ids]))
    report = _report(model, "masks", len(rows), rank, lo, hi, "tensor_product", components=parts)
    # A separate parity witness remains valid even when an LP sharpens the limit.
    edges.sort()
    witness = _witness_lower(model, None, edges)
    report["finite"][0] = max(report["finite"][0], witness["separation"])
    report["finite_witness"] = dict(witness, edges=edges)
    return report


def complete_masks(model, marked, missing):
    """All h-subsets of separated singletons or separated pairs, without enumeration."""
    _changing(model)
    T = model.T
    vertices = _slots(T, marked)
    h = integer(missing, "missing")
    n = len(vertices)
    if not h <= n < T:
        raise ValueError("require 1 <= missing <= number of marked slots < T")
    starts = [v for i, v in enumerate(vertices) if not i or v > vertices[i - 1] + 1]
    k = len(starts)
    size = n // k
    if size not in (1, 2) or list(vertices) != [v + j for v in starts for j in range(size)]:
        raise ValueError("marked runs must all be singletons or all be pairs")
    d = k - (h + size - 1) // size
    cert = certificate(k, d)
    if not verify_certificate(cert):
        raise ArithmeticError("invalid count law")
    gap = Q(cert["normalized"])
    rank = (1 << (T - n - 1)) * sum(comb(n, i) for i in range(n - h + 1))
    edges = [min(v, T - 1) for v in starts]
    report = _report(
        model,
        "complete_masks",
        comb(n, h),
        rank,
        gap,
        gap,
        "count_moments",
        group_size=size,
        and_certificate=cert,
    )
    witness = _witness_lower(model, cert, edges)
    report["finite"][0] = max(report["finite"][0], witness["separation"])
    report["finite_witness"] = dict(witness, edges=edges)
    return report
