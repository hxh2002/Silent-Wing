"""Stratified calibration when prespecified groups of slots are missing."""

from fractions import Fraction
from math import comb, fsum, log, sqrt

import numpy as np

from .finite import binomial, energy_array, from_event_interval, slack
from .masks import _slots
from .model import integer, probability, vector


def weights(c):
    """Rational scores for 0,...,c-1 failed groups among the observed groups."""
    c = integer(c, "group count", 2)
    tail, values = 2**c, []
    for k in range(c):
        tail -= comb(c, k)
        values.append(Fraction((-1) ** k * tail, 2**c * comb(c - 1, k)))
    return values


def positions(model, omissions):
    items = vector(omissions, "omissions")
    if len(items) < 2:
        raise ValueError("partial calibration needs at least two masks")
    if isinstance(items[0], (tuple, list, np.ndarray)):
        selected = [_slots(model.T, row) for row in items]
    else:
        selected = [(v,) for v in _slots(model.T, items)]
    if len(set(map(len, selected))) != 1:
        raise ValueError("partial CSV masks must have equal size")
    if len(set(selected)) != len(selected):
        raise ValueError("duplicate omission mask")
    return selected


def separated(selected):
    owners = {}
    for j, row in enumerate(selected):
        for v in row:
            if any(owners.get(t, j) != j for t in (v - 1, v, v + 1)):
                return False
            owners[v] = j
    return True


def groups(model, selected, margins):
    """A mask owns all conditions it can hide. Ties go to the leftmost slot."""
    owner = {v: j for j, row in enumerate(selected) for v in row}

    def nearest(x):
        return owner[min(owner, key=lambda v: (abs(v - x), v))]

    slots = [[] for _ in selected]
    edges = [[] for _ in selected]
    for v in range(1, model.T + 1):
        slots[nearest(v)].append(v)
    for e, a in zip(margins.edges, margins.thresholds):
        edges[nearest(e + 0.5)].append((e, a))
    return list(zip(slots, edges))


def histograms(model, omissions, background):
    """Each row has h sorted omitted slot IDs then T-h observed energies."""
    y = energy_array(background, model.T)
    selected = positions(model, omissions)
    h = len(selected[0])
    if set(map(tuple, y[:, :h])) != set(selected):
        raise ValueError("partial CSV must contain exactly the requested omission strata")
    margins = slack(model)
    partition = groups(model, selected, margins) if separated(selected) else None
    hist = []
    for j, mask in enumerate(selected):
        obs = y[(y[:, :h] == mask).all(axis=1), h:]
        row = np.full((len(obs), model.T), np.nan)
        kept = np.ones(model.T, dtype=bool)
        kept[np.array(mask) - 1] = False
        row[:, kept] = obs
        if partition is None:
            passed = np.ones(len(row), dtype=bool)
            if max(model.signal) > 0:
                passed = (obs >= model.lo + np.array(model.signal)[kept]).all(axis=1)
                for e, a in zip(margins.edges, margins.thresholds):
                    if kept[e - 1] and kept[e]:
                        passed &= np.abs(np.log(row[:, e - 1]) - np.log(row[:, e])) > a
            hits = int(passed.sum())
            hist.append([hits, len(row) - hits])
            continue
        fails = np.zeros(len(row), dtype=int)
        if max(model.signal) > 0:
            for i, (slots, edges) in enumerate(partition):
                if i == j:
                    continue
                passed = np.ones(len(row), dtype=bool)
                for t in slots:
                    passed &= row[:, t - 1] >= model.lo + model.signal[t - 1]
                for e, a in edges:
                    passed &= np.abs(np.log(row[:, e - 1]) - np.log(row[:, e])) > a
                fails += ~passed
        hist.append(np.bincount(fails, minlength=len(selected)).tolist())
    return hist


def _visible_bounds(model, selected, hist, alpha):
    """Bonferroni intervals for each view's observable part of the event."""
    intervals = []
    sizes = []
    for pair in hist:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("expected pass and miss counts per view")
        hits, misses = [integer(x, "frequency", 0) for x in pair]
        n = integer(hits + misses, "stratum size")
        sizes.append(n)
        intervals.append(binomial(hits, n, alpha / len(selected)))
    missing = list(map(set, selected))
    unseen_slots = sorted(set.intersection(*missing))
    unseen_edges = [e for e in slack(model).edges if all(e in r or e + 1 in r for r in missing)]
    lo = 0.0 if unseen_slots or unseen_edges else max(0.0, 1 - fsum(1 - l for l, _ in intervals))
    hi = min(u for _, u in intervals)
    return from_event_interval(
        model,
        [lo, hi],
        {
            "method": "view_union",
            "alpha": alpha,
            "stratum_sizes": sizes,
            "view_intervals": intervals,
            "unseen_slots": unseen_slots,
            "unseen_edges": unseen_edges,
        },
    )


def from_histograms(model, omissions, hist, alpha):
    alpha = probability(alpha, "alpha", strict=True)
    selected = positions(model, omissions)
    c = len(selected)
    if not isinstance(hist, list) or len(hist) != c:
        raise ValueError("one histogram per omission mask required")
    if not separated(selected):
        return _visible_bounds(model, selected, hist, alpha)
    a = weights(c)
    means, sizes = [], []
    for h in hist:
        if not isinstance(h, list) or len(h) != c:
            raise ValueError("one count per possible failure total required")
        h = [integer(z, "frequency", 0) for z in h]
        n = integer(sum(h), "stratum size")
        sizes.append(n)
        means.append(sum(x * b for x, b in zip(a, h)) / n)
    center = float(sum(means) / c)
    sampling = (
        float(max(a) - min(a)) * sqrt((log(2) - log(alpha)) * fsum(1 / n for n in sizes) / 2) / c
    )
    missing = 2.0 ** (-c)
    interval = [max(0.0, center - sampling - missing), min(1.0, center + sampling + missing)]
    context = {
        "stratum_sizes": sizes,
        "weights": [str(x) for x in a],
        "alpha": alpha,
        "center": center,
        "sampling_radius": sampling,
        "missing_radius": missing,
    }
    return from_event_interval(model, interval, context)
