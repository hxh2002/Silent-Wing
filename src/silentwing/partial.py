"""Stratified calibration when a different slot is absent from each background row."""

from fractions import Fraction
from math import comb, fsum, log, sqrt

import numpy as np

from .finite import energy_array, from_event_interval, slack
from .identification import panel_witness
from .model import integer, probability


def weights(c):
    """Rational scores for 0,...,c-1 failed groups among the observed groups."""
    c = integer(c, "group count", 2)
    tail, values = 2**c, []
    for k in range(c):
        tail -= comb(c, k)
        values.append(Fraction((-1) ** k * tail, 2**c * comb(c - 1, k)))
    return values


def positions(model, omissions):
    selected, _ = panel_witness(model.T, omissions)
    if len(selected) < 2 or len(selected) != len(omissions):
        raise ValueError("partial calibration needs at least two nonadjacent omission positions")
    return selected


def groups(model, selected, margins):
    """Assign each condition to exactly one group.

    Each potentially omitted slot owns all conditions involving it. Free
    conditions go to the group whose marked slot is closest (ties left).
    """
    owner = {v: j for j, v in enumerate(selected)}
    slots = [[] for _ in selected]
    edges = [[] for _ in selected]
    for v in range(1, model.T + 1):
        j = min(range(len(selected)), key=lambda i: abs(v - selected[i]))
        slots[j].append(v)
    for e, a in zip(margins.edges, margins.thresholds):
        j = owner.get(e, owner.get(e + 1))
        if j is None:
            j = min(range(len(selected)), key=lambda i: abs(e + 0.5 - selected[i]))
        edges[j].append((e, a))
    return list(zip(slots, edges))


def histograms(model, omissions, background):
    """Columns are omitted slot ID and the remaining T-1 slot energies in order."""
    y = energy_array(background, model.T)
    selected = positions(model, omissions)
    if set(y[:, 0]) != set(selected):
        raise ValueError("partial CSV must contain exactly the requested omission strata")
    partition = groups(model, selected, slack(model))
    hist = []
    for j, v in enumerate(selected):
        obs = y[y[:, 0] == v, 1:]
        # Insert NaN at the missing position. No other group may reference it.
        row = np.insert(obs, v - 1, np.nan, axis=1)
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


def from_histograms(model, omissions, hist, alpha):
    alpha = probability(alpha, "alpha", strict=True)
    c = len(positions(model, omissions))
    a = weights(c)
    if not isinstance(hist, list) or len(hist) != c:
        raise ValueError("one histogram per omitted position required")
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
