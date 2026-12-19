import json
import runpy
import unittest
from fractions import Fraction as Q
from itertools import combinations
from math import comb, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.special import stdtr

from silentwing import (
    Mission,
    complete_masks,
    evaluate,
    masks,
    memory_threshold,
    panels,
    slack,
    summarize,
    verify,
)
from silentwing.finite import _tail, event_mask
from silentwing.partial import histograms, weights
from silentwing.protocol import digest

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def example(name):
    return json.loads((EX / f"{name}.json").read_text())


def model(t):
    return Mission(([0.0005, 0.005] * t)[:t], 10**8)


class MaskDesigns(unittest.TestCase):
    def test_large_sample_tail(self):
        for m in (10**7, 10**8, 5 * 10**8):
            for d in (0.01, 0.75, 2, 5):
                margin = d / sqrt(m)
                reference = stdtr(2 * m, -sqrt(2 * m) * sinh(margin / 2))
                self.assertAlmostEqual(_tail(m, margin), reference, delta=1e-13)

    def test_legacy_beta_rounding(self):
        report = evaluate(example("cluster"))
        del report["sha256"]
        report["result"]["uniform_slack"] = 0.06216048548722777
        self.assertFalse(verify(dict(report, sha256=digest(report))))
        report["version"] = "0.2.0"
        self.assertTrue(verify(dict(report, sha256=digest(report))))
        report["result"]["uniform_slack"] += 1e-8
        self.assertFalse(verify(dict(report, sha256=digest(report))))

    def test_equal_size_and_rank(self):
        a, b = [evaluate(example(name))["result"] for name in ("blocks", "spaced")]
        self.assertEqual(a["dimension"], 7548800)
        self.assertEqual(a["dimension"], b["dimension"])
        self.assertEqual(a["panel_count"], b["panel_count"])
        self.assertEqual(Q(a["normalized"][0]) / Q(b["normalized"][0]), 16)
        self.assertGreater(a["finite"][0], b["finite"][1])

    def test_all_interval_positions(self):
        for h in range(2, 15):
            for t in (h + 1, h + 3, 3 * h + 2, 5 * h + 3):
                r = masks(model(t), [list(range(j, j + h)) for j in range(1, t - h + 2)])
                p = (t + 1) // (h + 1)
                self.assertEqual(r["normalized"], [str(Q(1, 2 ** (p - 1)))] * 2)

    def test_singletons_match_previous_formula(self):
        for t in range(2, 8):
            m = model(t)
            for k in range(1, t + 1):
                for chosen in combinations(range(1, t + 1), k):
                    a = panels(m, chosen)
                    b = masks(m, [[v] for v in chosen])
                    for key in ["dimension", "limit"]:
                        self.assertEqual(a[key], b[key])

    def test_frequency_control_and_product(self):
        for h in (2, 3, 7):
            for q in (1, 2, 8):
                t = q * (3 * h + 1)
                m = model(t)
                data = []
                orders = []
                for arrangement in (
                    "A" * h + "B" * h + "C" * h,
                    "A" * (h - 1) + "B" * h + "C" * h + "A",
                ):
                    rows = [
                        [
                            j * (3 * h + 1) + i
                            for i, label in enumerate(arrangement, 1)
                            if label == letter
                        ]
                        for j in range(q)
                        for letter in "ABC"
                    ]
                    data.append(masks(m, rows))
                    orders.append(memory_threshold(t, rows))
                offset = (q - 1) * (3 * h + 1)
                self.assertEqual(orders, [offset + h, offset if q > 1 else h])
                a, b = data
                self.assertEqual(a["dimension"], b["dimension"])
                self.assertEqual(a["normalized"], [str(2 * Q(1, 4) ** q)] * 2)
                self.assertEqual(b["normalized"], [str(2 * Q(1, 3) ** q)] * 2)

    def test_memory_threshold(self):
        self.assertIsNone(memory_threshold(3, [[1], [2], [3]]))
        self.assertEqual(memory_threshold(4, [[1], [2], [3]]), 2)
        self.assertEqual(memory_threshold(4, [[1, 2], [2, 3], [2, 4]]), 0)
        self.assertEqual(memory_threshold(6, [[1, 6], [2, 3], [4, 5]]), 2)
        with self.assertRaises(ValueError):
            memory_threshold(4, [[2, 1]])

    def test_memory_against_even_endpoint_sets(self):
        t = 4
        masks_ = [set(c) for h in range(1, t) for c in combinations(range(1, t + 1), h)]
        even = [c for h in (2, 4) for c in combinations(range(1, t + 1), h)]
        for k in range(1, len(masks_) + 1):
            for rows in combinations(masks_, k):
                expected = min(
                    (c[-1] - c[0] - 1 for c in even if all(r.intersection(c) for r in rows)),
                    default=None,
                )
                self.assertEqual(memory_threshold(t, [sorted(r) for r in rows]), expected)

    def test_lp_and_large_enclosure(self):
        a = masks(model(6), [[1, 4], [2, 5], [3, 6]])
        self.assertEqual(a["components"][0]["method"], "rational_lp")
        self.assertEqual(a["normalized"], ["2/3"] * 2)
        # One extra slot at the end of each mask keeps the component too
        # large for the local LP. The report must label any remaining gap.
        b = masks(model(16), [[1, 4, 8], [2, 5, 11], [3, 6, 14]])
        self.assertEqual(b["kind"], "limit_bounds")
        self.assertLess(Q(b["normalized"][0]), Q(b["normalized"][1]))

    def test_symbolic_family(self):
        for t in (6, 8):
            for mark in ([1, 2, 4, 5], list(range(1, t + 1, 2))):
                for h in range(1, len(mark) + 1):
                    a = complete_masks(model(t), mark, h)
                    b = masks(model(t), list(combinations(mark, h)))
                    for key in ["normalized", "panel_count", "dimension"]:
                        self.assertEqual(a[key], b[key])
        a = complete_masks(model(64), list(range(1, 65, 2)), 16)
        self.assertEqual(a["panel_count"], comb(32, 16))

    def test_bad_masks(self):
        for bad in ([], [[]], [[1, 1]], [[2, 1]], [[1], [1]], [[0]], [[1, 2, 3]], [[4]], [[True]]):
            with self.assertRaises(ValueError):
                masks(model(3), bad)
        with self.assertRaises(ValueError):
            masks(Mission([0.01] * 3, 42), [[1, 2]])
        with self.assertRaises(ValueError):
            complete_masks(model(6), [1, 2, 4], 2)

    def test_replay_existing_reports(self):
        for p in (ROOT / "research" / "results").glob("*.report.json"):
            self.assertTrue(verify(json.loads(p.read_text())), p.name)

    def test_reports_and_checker(self):
        check = runpy.run_path(str(ROOT / "research" / "check_proof.py"))["check_masks"]
        for name in ("blocks", "spaced", "chain", "triangle", "complete"):
            r = evaluate(example(name))
            self.assertTrue(verify(r))
            check(r["request"], r["result"])
            r["result"]["normalized"] = ["1", "1"]
            with self.assertRaises(ValueError):
                check(r["request"], r["result"])

    def test_matched_decisions(self):
        a, b = [evaluate(example("matched-" + name)) for name in ("pass", "fail")]
        self.assertEqual(a["request"]["target"], b["request"]["target"])
        self.assertGreater(a["result"]["finite"][0], 0.5)
        self.assertLess(b["result"]["finite"][1], 0.5)


class PartialMasks(unittest.TestCase):
    def test_masks_and_histograms(self):
        req = example("partial-blocks")
        y = np.loadtxt(EX / "partial-blocks.csv", delimiter=",")
        report = evaluate(req, y)
        reduced = evaluate(summarize(req, y))
        self.assertTrue(verify(report, y))
        self.assertTrue(verify(reduced))
        self.assertEqual(report["result"], reduced["result"])
        for bad in ([[1, 2], [2, 3]], [[1, 2], [3, 4]], [[1, 2], [5]]):
            with self.assertRaises(ValueError):
                evaluate(dict(req, omissions=bad), y)
        with self.assertRaises(ValueError):
            evaluate(req, y[:, [1, 0, *range(2, 16)]])

    def test_view_union(self):
        for selected, unseen in [
            ([[1, 6], [2, 3], [4, 5]], []),
            ([[1, 2], [3, 4]], [2]),
            ([[1, 2], [2, 5]], [1, 2]),
        ]:
            req = dict(example("partial-blocks"), signal=[0.001, 0.055] * 3, omissions=selected)
            y = np.loadtxt(EX / "synthetic.csv", delimiter=",")[:120, :6]
            records = [
                [*mask, *np.delete(row, np.array(mask) - 1)]
                for i, row in enumerate(y)
                for mask in [selected[i % len(selected)]]
            ]
            rep = evaluate(req, records)
            r = rep["result"]
            self.assertEqual(r["method"], "view_union")
            self.assertEqual(r["unseen_edges"], unseen)
            summary = summarize(req, records)
            self.assertEqual(r, evaluate(summary)["result"])
            self.assertTrue(verify(rep, records))
            if unseen:
                self.assertEqual(r["p0_interval"][0], 0)
            for j, mask in enumerate(selected):
                counts = summary["summary"]["histograms"][j]
                expected = 0
                m = Mission(req["signal"], req["m"])
                for row in y[j :: len(selected)]:
                    good = all(
                        row[i] >= m.lo + s for i, s in enumerate(m.signal) if i + 1 not in mask
                    )
                    good &= all(
                        abs(np.log(row[e - 1] / row[e])) > a
                        for e, a in zip(slack(m).edges, slack(m).thresholds)
                        if e not in mask and e + 1 not in mask
                    )
                    expected += int(good)
                self.assertEqual(counts[0], expected)

    def test_missing_group_identity(self):
        rng = np.random.default_rng(7)
        m = model(12)
        for masks_ in ([[1, 2], [4, 5], [9, 10]], [[1, 7], [3, 9], [5, 11]]):
            for row in rng.uniform(0.4, 1.99, (60, m.T)):
                partial = np.array([[*r, *np.delete(row, np.array(r) - 1)] for r in masks_])
                freq = histograms(m, masks_, partial)
                center = sum(weights(3)[h.index(1)] for h in freq) / 3
                actual = int(event_mask(m, row[None, :], slack(m))[0])
                self.assertEqual(abs(center - actual), Q(1, 8))
