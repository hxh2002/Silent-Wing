"""The public, fixed variance profile and the contiguous noise partition model."""

from dataclasses import dataclass
from math import exp, expm1, isfinite, log, log1p, prod
from numbers import Integral, Real

import numpy as np


def integer(x, name, lower=1):
    if isinstance(x, bool) or not isinstance(x, Integral) or x < lower:
        raise ValueError(f"{name} must be an integer >= {lower}")
    return int(x)


def number(x, name):
    if isinstance(x, bool) or not isinstance(x, Real) or not isfinite(x):
        raise ValueError(f"{name} must be a finite number")
    return float(x)


def probability(x, name, strict=False):
    x = number(x, name)
    if not (0 <= x <= 1) or (strict and x in (0, 1)):
        raise ValueError(f"invalid probability: {name}")
    return x


def vector(x, name):
    if not isinstance(x, (tuple, list, np.ndarray)) or isinstance(x, np.ndarray) and x.ndim != 1:
        raise ValueError(f"{name} must be a vector")
    return tuple(x)


@dataclass(frozen=True)
class Mission:
    """Signal increments and noise support in units of nominal noise power.

    A cut i (1 <= i < T) starts a new independent block after i slots.
    """

    signal: tuple
    m: int
    lo: float = 10**-0.3
    hi: float = 10**0.3

    def __post_init__(self):
        s = tuple(number(x, "signal") for x in vector(self.signal, "signal"))
        if not s or min(s) < 0:
            raise ValueError("signal needs at least one slot and nonnegative increments")
        lo, hi = number(self.lo, "lo"), number(self.hi, "hi")
        if not 0 < lo < hi or not isfinite((hi + max(s)) / lo):
            raise ValueError("expected representable noise support 0 < lo < hi")
        object.__setattr__(self, "signal", s)
        object.__setattr__(self, "m", integer(self.m, "m"))
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", hi)

    @property
    def T(self):
        return len(self.signal)

    @property
    def log_width(self):
        return log1p((self.hi - self.lo) / self.lo)

    def g(self, x):
        if x >= self.hi - self.lo:
            return 0.0
        if x == 0:
            return 1.0
        return min(1.0, log1p((self.hi - self.lo - x) / (self.lo + x)) / self.log_width)

    @property
    def weights(self):
        return tuple(map(self.g, self.signal))

    def blocks(self, cuts):
        cuts = tuple(integer(i, "cut") for i in vector(cuts, "cuts"))
        edges = (0, *cuts, self.T)
        if any(a >= b for a, b in zip(edges, edges[1:])):
            raise ValueError("cuts must be increasing indices between 1 and T-1")
        return tuple(self.signal[a:b] for a, b in zip(edges, edges[1:]))

    def fixed_limit(self, cuts):
        return prod(self.g(b[0]) if min(b) == max(b) else 0.0 for b in self.blocks(cuts))

    def independent_limit(self, resets):
        if isinstance(resets, Real):
            p = (probability(resets, "reset"),) * (self.T - 1)
        else:
            p = tuple(probability(x, "reset") for x in vector(resets, "reset"))
        if len(p) != self.T - 1:
            raise ValueError("expected T-1 independent reset probabilities")
        s = self.signal
        return self.g(s[0]) * prod(
            q * self.g(z) + (1 - q) * (a == z) for a, z, q in zip(s, s[1:], p)
        )

    def range_limit(self):
        """Sharp over unrestricted partition laws, including deterministic ones."""
        low = prod(self.weights) if min(self.signal) == max(self.signal) else 0.0
        high = self.g(self.signal[0]) * prod(
            self.g(z) for a, z in zip(self.signal, self.signal[1:]) if a != z
        )
        return low, high

    def shared_affinity_lower(self):
        """Pair identical latent worlds under the hypotheses, then bound TV."""
        terms = []
        for x in self.signal:
            if x == 0:
                continue
            ratio = x / (self.lo + x)
            # log of squared conditional affinity at the smallest noise.
            d = ratio / (2 - ratio)
            terms.append(
                log1p(-d * d)
                if d < 0.9
                else log(4.0) + log(self.lo / (self.lo + x)) - 2 * log1p(self.lo / (self.lo + x))
            )
        value = self.m * sum(terms)
        return exp(value) / (1 + (-expm1(value)) ** 0.5)
