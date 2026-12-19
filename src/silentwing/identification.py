"""Observable moments on a path, plus exact rational ambiguity certificates."""

from fractions import Fraction
from functools import lru_cache
from math import comb, prod

from .model import integer


def runs(mask):
    return bin(mask & ~(mask << 1)).count("1")


def dimension(T, r):
    T, r = integer(T, "slots"), integer(r, "order")
    if r > T:
        raise ValueError("order exceeds number of slots")
    return sum(comb(T, j) for j in range(0, r + 1, 2))


def needed_order(model):
    """Minimum order identifying the limiting functional for all cut laws.

    Zero means the target does not depend on the law.
    """
    if max(model.signal) >= model.hi - model.lo:
        return 0
    s = model.signal
    matching = 0
    last = -2
    for i, (a, b) in enumerate(zip(s, s[1:])):
        if (a != 0 or b != 0) and i - last > 1:
            last = i
            matching += 1
    return 2 * matching


def _lagrange(nodes, x):
    if x in nodes:
        return tuple(Fraction(int(x == u)) for u in nodes)
    numer = prod(x - v for v in nodes)
    return tuple(Fraction(numer, (x - u) * prod(u - v for v in nodes if v != u)) for u in nodes)


def _alternating(nodes, x):
    return sum(((-1) ** i) * q for i, q in enumerate(_lagrange(nodes, x)))


@lru_cache(maxsize=256)
def _nodes(k, d):
    """Discrete exchange with exact arithmetic. Each pivot decreases P(0)."""
    if d == 0:
        return (1,)
    nodes = tuple(1 + i * (k - 1) // d for i in range(d + 1))
    while True:
        worst = 1
        choice = None
        for x in range(1, k + 1):
            if x in nodes:
                continue
            y = _alternating(nodes, x)
            if abs(y) > worst:
                worst, choice = abs(y), (x, 1 if y > 0 else -1)
        if choice is None:
            return nodes
        x, sign = choice
        pos = sum(j < x for j in nodes)
        idx = pos if (-1) ** pos == sign else pos - 1
        # Outside either endpoint, extrapolation has the sign of that endpoint.
        if not 0 <= idx < len(nodes):
            raise ArithmeticError("invalid interpolation pivot")
        update = nodes[:idx] + (x,) + nodes[idx + 1 :]
        if _alternating(update, 0) >= _alternating(nodes, 0):
            raise ArithmeticError("non-decreasing interpolation pivot")
        nodes = update


def certificate(k, d):
    """Proof of the normalized AND gap, encoded as decimal integers/fractions."""
    k, d = integer(k, "k", 0), integer(d, "d", 0)
    if d >= k:
        return {"k": k, "d": d, "normalized": "0", "method": "full_order"}
    nodes = _nodes(k, d)
    c = _lagrange(nodes, 0)
    gap = Fraction(2, 1 + sum(map(abs, c)))
    diff = {0: gap, **{x: -gap * q for x, q in zip(nodes, c)}}
    high = {str(j): str(p) for j, p in diff.items() if p > 0}
    low = {str(j): str(-p) for j, p in diff.items() if p < 0}
    return {
        "k": k,
        "d": d,
        "normalized": str(gap),
        "method": "alternating_interpolation",
        "nodes": list(nodes),
        "high": high,
        "low": low,
    }


def verify_certificate(cert):
    """Independent checks of the two probability laws and the dual polynomial."""
    k, d = integer(cert["k"], "k", 0), integer(cert["d"], "d", 0)
    gap = Fraction(cert["normalized"])
    if d >= k:
        return cert == {"k": k, "d": d, "normalized": "0", "method": "full_order"}
    if cert["method"] != "alternating_interpolation":
        return False
    nodes = cert["nodes"]
    if len(nodes) != d + 1 or nodes != sorted(set(nodes)) or not 1 <= nodes[0] <= nodes[-1] <= k:
        return False
    laws = []
    for key in ("high", "low"):
        law = {int(j): Fraction(p) for j, p in cert[key].items()}
        if sum(law.values()) != 1 or any(p < 0 or j < 0 or j > k for j, p in law.items()):
            return False
        laws.append(law)
    if laws[0].get(0, 0) - laws[1].get(0, 0) != gap:
        return False
    for degree in range(1, d + 1):
        if sum(j**degree * p for j, p in laws[0].items()) != sum(
            j**degree * p for j, p in laws[1].items()
        ):
            return False
    return all(abs(int(j == 0) - gap * _alternating(nodes, j) / 2) <= gap / 2 for j in range(k + 1))


def _witness_lower(model, cert, edges):
    """Finite-m separation of the matching witnesses (all adjacent levels distinct)."""
    from math import fsum, log1p

    from .finite import _tail, slack

    if cert is None:
        # Even versus odd parity on the selected edges.
        f = 1.0 if len(edges) == 1 else 0.5
        normalized = 2.0 ** (1 - len(edges))
    else:
        k = cert["k"]
        mean_j = float(sum(int(j) * Fraction(p) for j, p in cert["low"].items()))
        f = mean_j / k
        normalized = float(Fraction(cert["normalized"]))
    margins = slack(model)
    null, miss = [], []
    for edge in edges:
        i = edge - 1
        a, b = model.signal[i : i + 2]
        z = margins.thresholds[i]
        delta = log1p(abs(a - b) / (model.hi + min(a, b)))
        null.append(2 * _tail(model.m, z))
        alt_shared = _tail(model.m, delta - z)
        alt_cut = min(1.0, 2 * z * (1 + min(a, b) / model.lo) / model.log_width)
        miss.append(f * alt_shared + (1 - f) * alt_cut)
    low_upper = min(1.0, max(null) + fsum(miss))
    high_lower = prod(model.weights) * normalized
    return {
        "low_upper": low_upper,
        "high_lower": high_lower,
        "separation": max(0.0, high_lower - low_upper),
    }


def ambiguity(model, r, design="subsets"):
    """Exact for fully changing profiles; rigorous envelopes otherwise."""
    from .finite import gap_slack

    dim = dimension(model.T, r)
    s = model.signal
    need = needed_order(model)
    n = model.T - 1
    spacing = 2
    k, d = model.T // 2, r // 2
    law_identified = r >= 2 * k
    if design == "windows":
        # An r-slot window contains w=r-1 edge variables. Products are
        # observable exactly when their span fits inside one such window.
        w = r - 1
        dim = 1 if not w else (n - w + 2) * 2 ** (w - 1)
        active = [i for i, (a, b) in enumerate(zip(s, s[1:])) if a or b]
        need = active[-1] - active[0] + 2 if need else 0
        spacing = max(1, w)
        k, d = (n + spacing - 1) // spacing, int(w > 0)
        law_identified = r == model.T
    elif design != "subsets":
        raise ValueError("expected design subsets or windows")
    cert = certificate(k, d)
    if not verify_certificate(cert):
        raise ArithmeticError("rational verification failed")
    weight = prod(model.weights)
    factor = float(Fraction(cert["normalized"]))
    cap = model.range_limit()[1]
    if need <= r:
        lo = hi = 0.0
        kind = "identified_limit"
    elif all(a != b for a, b in zip(s, s[1:])):
        lo = hi = weight * factor
        kind = "sharp_limit"
    else:
        # Restrict variation to a matching of changing edges. Freeze all others cut.
        size = 0
        last = -spacing
        for i, (a, b) in enumerate(zip(s, s[1:])):
            if a != b and i - last >= spacing:
                size += 1
                last = i
        lo = weight * float(Fraction(certificate(size, d)["normalized"]))
        hi = min(cap * factor, cap - model.range_limit()[0])
        kind = "limit_bounds"
    eps, fraction = gap_slack(model)
    if law_identified:
        finite = [0.0, 0.0]  # the complete cut law is identified even at finite m
    else:
        finite = [max(0.0, lo - eps), min(1.0 - model.shared_affinity_lower(), hi + eps, 1.0)]
    proof = {}
    if kind == "sharp_limit":
        edges = list(range(1, model.T, spacing))
        witness = _witness_lower(model, cert, edges)
        witness["edges"] = edges
        finite[0] = max(finite[0], witness["separation"])
        proof["finite_witness"] = witness
    return dict(
        quantity="worst_case_gap",
        design=design,
        order=r,
        dimension=dim,
        minimum_limit_order=need,
        limit=[lo, hi],
        finite=finite,
        kind=kind,
        and_certificate=cert,
        uniform_slack=eps,
        slack_fraction=fraction,
        **proof,
    )


def panel_witness(T, omissions):
    """A packing and a cover. Edges may touch only outside the omission set."""
    from .model import vector

    T = integer(T, "slots", 2)
    omitted = [integer(v, "omitted slot") for v in vector(omissions, "omissions")]
    if not omitted or omitted != sorted(set(omitted)) or omitted[-1] > T:
        raise ValueError("panels require nonempty, sorted distinct omissions in 1..T")
    independent = []
    for v in omitted:
        if not independent or v > independent[-1] + 1:
            independent.append(v)
    if T % 2 and len(omitted) == T:
        return independent, None  # all even endpoint sets are already visible
    edges = []
    i = 0
    while i < len(omitted):
        j = i
        while j + 1 < len(omitted) and omitted[j + 1] == omitted[j] + 1:
            j += 1
        left, right = omitted[i], omitted[j]
        # Extend an odd run by one vertex outside the run. Two extensions
        # can share the same unmarked vertex, even on a path of odd length.
        if (right - left) % 2 == 0:
            if right < T:
                right += 1
            else:
                left -= 1
        edges.extend(range(left, right, 2))
        i = j + 1
    if len(edges) != len(independent):
        raise ArithmeticError("panel certificate mismatch")
    return independent, edges


def panels(model, omissions):
    """Each omission names one observed marginal of length T-1 (one-based)."""
    from .finite import gap_slack

    independent, edges = panel_witness(model.T, omissions)
    p = len(omissions)
    common = {
        "quantity": "worst_case_gap",
        "design": "panels",
        "panel_count": p,
        "independent_omissions": independent,
    }
    if edges is None:
        return dict(
            common,
            dimension=2 ** (model.T - 1),
            limit=[0.0, 0.0],
            finite=[0.0, 0.0],
            kind="identified_limit",
        )
    s = model.signal
    if any(a == b for a, b in zip(s, s[1:])):
        raise ValueError("panel formula requires distinct adjacent levels")
    c = len(edges)
    cert = certificate(c, c - 1)
    if not verify_certificate(cert) or Fraction(cert["normalized"]) != Fraction(1, 2 ** (c - 1)):
        raise ArithmeticError("panel polynomial certificate mismatch")
    dim = 2 ** (model.T - 1) - 2 ** max(0, model.T - p - 1)
    gap = prod(model.weights) * float(Fraction(cert["normalized"]))
    eps, fraction = gap_slack(model)
    witness = _witness_lower(model, cert, edges)
    witness["edges"] = edges
    return {
        **common,
        "dimension": dim,
        "and_certificate": cert,
        "limit": [gap, gap],
        "kind": "sharp_limit",
        "finite": [
            max(witness["separation"], gap - eps),
            min(1 - model.shared_affinity_lower(), gap + eps),
        ],
        "finite_witness": witness,
        "uniform_slack": eps,
        "slack_fraction": fraction,
    }
