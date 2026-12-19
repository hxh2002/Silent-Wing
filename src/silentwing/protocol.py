"""Explicit evaluation requests, ternary decisions and replayable JSON reports."""

import json
from copy import deepcopy
from hashlib import sha256
from math import fsum, isfinite

import numpy as np

from .finite import calibrate, energy_array, envelope, event_mask, fixed_upper, from_counts, slack
from .identification import ambiguity, panels, verify_certificate
from .masks import complete_masks, masks
from .model import Mission, probability
from .partial import from_histograms, histograms

VERSION = "0.3.0"
MODEL = "complex-gaussian/loguniform-path-v1"
BASE = {"model", "signal", "m", "lo", "hi", "analysis"}
OPTIONS = {
    "fixed": {"cuts"},
    "independent": {"reset"},
    "mixture": {"components"},
    "unrestricted": set(),
    "calibrate": {"alpha"},
    "counts": {"alpha", "summary"},
    "ambiguity": {"order", "design"},
    "panels": {"omissions"},
    "masks": {"omissions"},
    "complete_masks": {"marked", "missing"},
    "partial": {"omissions", "alpha"},
    "partial_counts": {"omissions", "alpha", "summary"},
}


DESIGNS = {
    "ambiguity": ambiguity,
    "panels": panels,
    "masks": masks,
    "complete_masks": complete_masks,
}


def canonical(value):
    return json.dumps(
        value, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":")
    ).encode()


def digest(value):
    return sha256(canonical(value)).hexdigest()


def rule_id(model):
    return digest(["silentwing-event-v1", model.signal, model.m, model.lo, model.hi])


def partial_rule(model, omissions):
    return digest(["silentwing-partial-v1", rule_id(model), omissions])


def summarize(request, background):
    """Replace a calibration request and its input with a self-contained count request."""
    if not isinstance(request, dict) or request.get("analysis") not in ("calibrate", "partial"):
        raise ValueError("expected a calibrate or partial request")
    evaluate(request, background)
    model = Mission(request["signal"], request["m"], request["lo"], request["hi"])
    if request["analysis"] == "partial":
        selected = request["omissions"]
        return dict(
            deepcopy(request),
            analysis="partial_counts",
            summary={
                "rule_sha256": partial_rule(model, selected),
                "histograms": histograms(model, selected, background),
            },
        )
    mask = event_mask(model, background, slack(model))
    return dict(
        deepcopy(request),
        analysis="counts",
        summary={"n": len(mask), "hits": int(mask.sum()), "rule_sha256": rule_id(model)},
    )


def decision(interval, target):
    """A small numerical guard prevents borderline float comparisons from passing."""
    low, high = interval
    if not (0 <= low <= high <= 1):
        raise ArithmeticError("invalid interval")
    target = probability(target, "target", strict=True)
    if low - target > 1e-12:
        return "pass"
    if high - target < -1e-12:
        return "fail"
    return "inconclusive"


def _mixture(model, components):
    if not isinstance(components, list) or not components:
        raise ValueError("components must be a nonempty list")
    weights, values = [], []
    for item in components:
        if not isinstance(item, dict) or set(item) != {"cuts", "weight"}:
            raise ValueError("each component needs cuts and weight")
        weights.append(probability(item["weight"], "weight"))
        values.append(model.fixed_limit(item["cuts"]))
    mass = fsum(weights)
    if abs(mass - 1) > 1e-12:
        raise ValueError("mixture weights must sum to one")
    return min(1.0, fsum(w * z for w, z in zip(weights, values)) / mass)


def evaluate(request, background=None):
    """Return a JSON-compatible report. Explicitly opts into a conditional model."""
    if not isinstance(request, dict) or request.get("model") != MODEL:
        raise ValueError("expected model " + MODEL)
    request = deepcopy(request)
    mode = request.get("analysis")
    if not isinstance(mode, str) or mode not in OPTIONS:
        raise ValueError("unknown analysis")
    fields = BASE | OPTIONS[mode] | ({"target"} if mode not in DESIGNS else set())
    if set(request) != fields:
        raise ValueError("missing or unexpected fields: " + repr(sorted(fields ^ set(request))))
    if (mode in ("calibrate", "partial")) != (background is not None):
        raise ValueError("provide a background matrix only for calibrate or partial")
    model = Mission(request["signal"], request["m"], request["lo"], request["hi"])
    header = {
        "schema": "silentwing-report-v1",
        "version": VERSION,
        "request": request,
        "request_sha256": digest(request),
        "assumptions": [
            "public_fixed_signal_in_nominal_noise_units",
            "conditionally_iid_complex_gaussian_samples",
            "same_hidden_partition_law_under_both_hypotheses",
            "independent_loguniform_variances_per_contiguous_block",
        ],
    }
    if mode in DESIGNS:
        if mode == "ambiguity":
            result = ambiguity(model, request["order"], request["design"])
        else:
            result = DESIGNS[mode](model, **{field: request[field] for field in OPTIONS[mode]})
        header["assumptions"].append("exact_population_marginals_for_selected_design")
    else:
        if mode in ("calibrate", "partial"):
            y = energy_array(background, model.T)
            header["background_sha256"] = sha256(
                np.ascontiguousarray(y, dtype="<f8").tobytes()
            ).hexdigest()
        if mode in ("partial", "partial_counts"):
            selected = request["omissions"]
            header["assumptions"].append(
                "independent_background_rows_common_law_prespecified_omissions_and_stratum_sizes"
            )
            if mode == "partial":
                hist = histograms(model, selected, y)
            else:
                c = request["summary"]
                if (
                    not isinstance(c, dict)
                    or set(c) != {"rule_sha256", "histograms"}
                    or c["rule_sha256"] != partial_rule(model, selected)
                ):
                    raise ValueError("summary must match the partial rule and omission positions")
                hist = c["histograms"]
                header["assumptions"].append("external_counts_not_audited_against_rows")
            result = from_histograms(model, selected, hist, request["alpha"])
        elif mode == "calibrate":
            header["assumptions"].append("iid_background_missions_and_prespecified_parameters")
            result = calibrate(model, y, request["alpha"])
        elif mode == "counts":
            c = request["summary"]
            if (
                not isinstance(c, dict)
                or set(c) != {"rule_sha256", "n", "hits"}
                or c["rule_sha256"] != rule_id(model)
            ):
                raise ValueError("summary must match the event rule and mission parameters")
            header["assumptions"].extend(
                [
                    "iid_background_missions_and_prespecified_parameters",
                    "external_counts_not_audited_against_rows",
                ]
            )
            result = from_counts(model, c["hits"], c["n"], request["alpha"])
        else:
            margins = slack(model)
            upper = 1.0
            if mode == "fixed":
                low = high = model.fixed_limit(request["cuts"])
                upper = fixed_upper(model, request["cuts"])
            elif mode == "independent":
                low = high = model.independent_limit(request["reset"])
            elif mode == "mixture":
                low = high = _mixture(model, request["components"])
            else:
                low, high = model.range_limit()
            result = {
                "limit": [low, high],
                "finite": envelope(model, low, high, margins, upper),
                "slack": margins.report(),
            }
        result["quantity"] = "optimal_error_sum"
        result["decision"] = decision(result["finite"], request["target"])
    header["result"] = result
    header["sha256"] = digest(header)
    return json.loads(canonical(header))


def _same(a, b, atol):
    if type(a) != type(b):
        return False
    if isinstance(a, float):
        return isfinite(a) and abs(a - b) <= atol
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(_same(a[x], b[x], atol) for x in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(_same(x, y, atol) for x, y in zip(a, b))
    return a == b


def verify(report, background=None):
    """Check internal consistency, not authorship or physical model validity."""
    if not isinstance(report, dict):
        return False
    payload = {k: v for k, v in report.items() if k != "sha256"}
    if report.get("sha256") != digest(payload):
        return False
    expected = evaluate(report["request"], background)
    # Version 0.2 evaluated symmetric beta tails with two large shape parameters.
    req = report["request"]
    legacy = (
        report.get("version") == "0.2.0"
        and req["analysis"] not in ("masks", "complete_masks")
        and all(isinstance(i, int) for i in req.get("omissions", []))
    )
    if legacy:
        expected["version"] = "0.2.0"
    del expected["sha256"]
    if not _same(payload, expected, 1e-10 if legacy else 1e-12):
        return False
    cert = report["result"].get("and_certificate")
    return cert is None or verify_certificate(cert)
