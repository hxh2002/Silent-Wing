"""Uniform finite-m bounds. No partition samples or fitted detectors required."""

from dataclasses import asdict, dataclass
from functools import lru_cache
from math import exp, fsum, log1p, pi, sqrt, tanh

import numpy as np
from scipy.special import betaincc, betaincinv

from .model import Mission, integer, probability


def _tail(m, margin):
    # P(log F(2m,2m) >= margin). For nonpositive margins a trivial bound is safe.
    if margin <= 0:
        return 1.0
    # If B ~ Beta(m,m), (2B-1)^2 ~ Beta(1/2,m). This avoids evaluating
    # the symmetric beta CDF near 1/2 with two very large shape parameters.
    return 0.5 * float(betaincc(0.5, m, tanh(margin / 2) ** 2))


@dataclass(frozen=True)
class Slack:
    edges: tuple
    thresholds: tuple
    null: float
    alternative: float

    @property
    def total(self):
        return min(1.0, self.null + self.alternative)

    def report(self):
        return {**asdict(self), "total": self.total}


def slack(model: Mission, fraction=0.5):
    """p0(A) <= xi_infty + null; xi_m <= p0(A) + alternative."""
    fraction = probability(fraction, "fraction", strict=True)
    if max(model.signal) == 0:
        return Slack((), (), 0.0, 0.0)
    m, L, H, W = model.m, model.lo, model.hi, model.log_width
    e = 1 / sqrt(2 * pi * m)
    misses = [min(1.0, (1 + x / L) * (e + 1 / m) / W) for x in model.signal]
    null = min(1.0, model.T * e / W)
    edges, thresholds = [], []
    # A predetermined cap going to zero, with a vanishing two-sided F tail.
    cap = sqrt(8 * log1p(m) / m)
    for i, (a, b) in enumerate(zip(model.signal, model.signal[1:])):
        if a == b:
            continue
        delta = log1p(abs(a - b) / (H + min(a, b)))
        d = min(fraction * delta, cap)
        edges.append(i + 1)
        thresholds.append(d)
        null = max(null, min(1.0, 2 * _tail(m, d)))
        misses.append(max(_tail(m, delta - d), min(1.0, 2 * d * (1 + min(a, b) / L) / W)))
    return Slack(tuple(edges), tuple(thresholds), null, min(1.0, fsum(misses)))


@lru_cache(maxsize=256)
def gap_slack(model):
    """Minimize deterministic analytical remainders, without looking at data."""
    return min((slack(model, j / 40).total, j / 40) for j in range(8, 33))


def fixed_upper(model, cuts):
    bounds = [1.0]
    for block in model.blocks(cuts):
        a, b = min(block), max(block)
        if a != b:
            bounds.append(2 * _tail(model.m, 0.5 * log1p((b - a) / (model.hi + a))))
    return min(bounds)


def envelope(model, low, high, margins, upper=1.0):
    """Finite-sample enclosure, including a partition-independent lower bound."""
    return [max(low, model.shared_affinity_lower()), min(upper, high + margins.total, 1.0)]


def energy_array(background, T):
    y = np.asarray(background)
    if (
        y.ndim != 2
        or y.shape[1] != T
        or not y.shape[0]
        or y.dtype.kind not in "fiu"
        or not (np.isfinite(y) & (y > 0)).all()
    ):
        raise ValueError("background must contain N>0 full rows of T positive slot energies")
    return np.asarray(y, dtype=float)


def event_mask(model, background, margins):
    y = energy_array(background, model.T)
    if max(model.signal) == 0:
        return np.ones(len(y), dtype=bool)
    passes = np.all(y >= model.lo + np.array(model.signal), axis=1)
    if margins.edges:
        diffs = np.diff(np.log(y), axis=1)[:, np.array(margins.edges) - 1]
        passes &= (np.abs(diffs) > margins.thresholds).all(axis=1)
    return passes


def binomial(hits, n, alpha):
    alpha = probability(alpha, "alpha", strict=True)
    if not 0 <= hits <= n or n < 1:
        raise ValueError("invalid binomial counts")
    lo = betaincinv(hits, n - hits + 1, alpha / 2) if hits else 0.0
    hi = 1 - betaincinv(n - hits, hits + 1, alpha / 2) if hits < n else 1.0
    return float(lo), float(hi)


def calibrate(model, background, alpha=0.05):
    """Background rows must be i.i.d. full missions from the same population."""
    margins = slack(model)
    y = energy_array(background, model.T)
    hits = int(event_mask(model, y, margins).sum())
    return from_counts(model, hits, len(y), alpha)


def from_counts(model, hits, n, alpha=0.05):
    """The binomial experiment needs only a pre-specified event count."""
    n = integer(n, "n")
    hits = integer(hits, "hits", 0)
    return from_event_interval(
        model, binomial(hits, n, alpha), {"n": n, "hits": hits, "alpha": alpha}
    )


def from_event_interval(model, interval, context):
    l, u = interval
    margins = slack(model)
    low, high = model.range_limit()
    # A known zero signal needs no empirical event at all.
    if max(model.signal) == 0:
        return {"finite": [1.0, 1.0], "limit": [1.0, 1.0], "reason": "identical_hypotheses"}
    limit = [max(l - margins.null, low), min(high, u + margins.alternative)]
    finite = envelope(model, *limit, margins, upper=u + margins.alternative)
    result = {
        **context,
        "p0_interval": [l, u],
        "slack": margins.report(),
    }
    if l > u or limit[0] > limit[1] or finite[0] > finite[1]:
        # A bad calibration sample or model incompatibility must not certify either way.
        return dict(
            result,
            finite=[0.0, 1.0],
            limit=[low, high],
            p0_interval=None if l > u else [l, u],
            reason="incompatible_interval",
        )
    return dict(result, finite=finite, limit=limit)


def moment(model, background, edges):
    """Unbiased estimate of a run moment from H0. Return raw estimate and range.

    Edges are 1-based adjacencies, e.g. {1,2,4} requires slots 1,3,4,5.
    """
    y = energy_array(background, model.T)
    model.blocks(edges)  # validate sorted unique internal edge indices
    chosen = set(edges)
    if not chosen:
        return {"estimate": 1.0, "bound": 1.0, "slots": []}
    plus = sorted(i - 1 for i in chosen if i - 1 not in chosen)
    minus = sorted(i for i in chosen if i + 1 not in chosen)
    omega = 2 * pi / model.log_width
    # |Gamma(m+iw)/Gamma(m)|^2 = product_{j=m}^infty (1+w^2/j^2)^(-1).
    # Use the exact log-gamma form for small m, and the tail series for large m
    # to avoid subtracting two nearly equal large logarithms.
    from scipy.special import gammaln, loggamma, zeta

    if omega < 0.1 * model.m:
        a = omega / model.m
        log_rho = fsum(
            (-1) ** j * a ** (2 * j) * float(zeta(2 * j, model.m) * float(model.m) ** (2 * j)) / j
            for j in range(1, 9)
        )
    else:
        log_rho = float(2 * (loggamma(model.m + 1j * omega).real - gammaln(model.m)))
    scale = exp(-len(plus) * log_rho)
    phases = (np.log(y[:, plus]) - np.log(y[:, minus])).sum(axis=1)
    return {
        "estimate": float(np.cos(omega * phases).mean() * scale),
        "bound": scale,
        "slots": sorted(j + 1 for j in plus + minus),
    }
