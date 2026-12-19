import copy
import json
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

import numpy as np
from scipy.special import loggamma

from silentwing import (
    Mission,
    ambiguity,
    calibrate,
    certificate,
    dimension,
    evaluate,
    moment,
    needed_order,
    slack,
    summarize,
    verify,
    verify_certificate,
)
from silentwing.identification import panel_witness
from silentwing.protocol import decision, digest

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


def example(name):
    return json.loads((EX / (name + ".json")).read_text())


class Identification(unittest.TestCase):
    def test_even_odd_and_rank(self):
        for T in range(1, 20):
            self.assertEqual(dimension(T, T), 2 ** (T - 1))
            for r in range(2, T, 2):
                self.assertEqual(dimension(T, r), dimension(T, r + 1))

    def test_exact_duals(self):
        for k in range(1, 13):
            for d in range(k + 1):
                proof = certificate(k, d)
                self.assertTrue(verify_certificate(proof))
                if d == k - 1:
                    self.assertEqual(Fraction(proof["normalized"]), Fraction(1, 2 ** (k - 1)))
        self.assertEqual(certificate(8, 4)["normalized"], "9/49")

    def test_incorrect_proof(self):
        proof = certificate(8, 3)
        proof["high"]["0"] = "1/7"
        self.assertFalse(verify_certificate(proof))
        proof = certificate(8, 3)
        proof["nodes"] = [1, 2, 3, 4]
        self.assertFalse(verify_certificate(proof))

    def test_window_contrast(self):
        m = Mission([0.0005, 0.005] * 8, 10**7)
        w = ambiguity(m, 15, "windows")
        a = ambiguity(m, 15)
        self.assertAlmostEqual(w["limit"][0] / a["limit"][0], 64)
        self.assertGreater(w["finite"][0], a["finite"][1])
        self.assertEqual(ambiguity(m, 16, "windows")["finite"], [0.0, 0.0])
        self.assertEqual(a["dimension"], 32767)

    def test_same_budget_and_rank(self):
        cluster, spread = [evaluate(example(name)) for name in ("cluster", "spread")]
        for report in [cluster, spread]:
            self.assertTrue(verify(report))
            self.assertEqual(report["result"]["dimension"], 32640)
            self.assertEqual(report["result"]["panel_count"], 8)
        a, b = cluster["result"], spread["result"]
        self.assertAlmostEqual(a["limit"][0] / b["limit"][0], 16)
        self.assertGreater(a["finite"][0], b["finite"][1])
        self.assertEqual(b["limit"], evaluate(example("order15"))["result"]["limit"])

    def test_separate_checker(self):
        import runpy

        checker = runpy.run_path(str(ROOT / "research" / "check_proof.py"))["check_panels"]
        rep = evaluate(example("cluster"))
        checker(rep["request"], rep["result"])
        for field in ["independent_omissions", "finite_witness"]:
            broken = copy.deepcopy(rep["result"])
            if field == "independent_omissions":
                broken[field][1] = 2
            else:
                broken[field]["edges"][-1] = 12
            with self.assertRaises(ValueError):
                checker(rep["request"], broken)

    def test_panel_covers(self):
        for t in range(2, 11):
            for mask in range(1, 2**t):
                omit = [j + 1 for j in range(t) if mask >> j & 1]
                independent, edges = panel_witness(t, omit)
                self.assertTrue(set(independent) <= set(omit))
                self.assertTrue(all(y - x >= 2 for x, y in zip(independent, independent[1:])))
                if t % 2 and len(omit) == t:
                    self.assertIsNone(edges)
                    continue
                self.assertEqual(len(edges), len(independent))
                self.assertTrue(1 <= min(edges) <= max(edges) < t)
                for v in omit:
                    self.assertEqual(sum(e == v or e == v - 1 for e in edges), 1)

    def test_panel_exceptions(self):
        base = example("cluster")
        for omissions in [[], [1, 1], [0], [17], [2, 1], [True]]:
            with self.assertRaises(ValueError):
                evaluate(dict(base, omissions=omissions))
        with self.assertRaises(ValueError):
            evaluate(dict(base, signal=[1.0, 1.0], omissions=[1]))
        rep = evaluate(dict(base, signal=[0.0, 0.0, 1.0], omissions=[1, 2, 3]))
        self.assertTrue(verify(rep))
        self.assertEqual(rep["result"]["finite"], [0.0, 0.0])
        rep = evaluate(dict(base, signal=[0.0, 0.2, 0.0], omissions=[1, 3]))
        self.assertEqual(rep["result"]["finite_witness"]["edges"], [1, 2])
        self.assertEqual(rep["result"]["and_certificate"]["normalized"], "1/2")

    def test_odd_full_law(self):
        m = Mission([0.001, 0.01, 0.005, 0.001, 0.005], 1000)
        self.assertEqual(needed_order(m), 4)
        self.assertEqual(ambiguity(m, 4)["finite"], [0.0, 0.0])
        self.assertGreater(ambiguity(m, 4, "windows")["limit"][0], 0)

    def test_active_matching(self):
        for s, r, w in [
            ([0], 0, 0),
            ([0, 0.2, 0, 0, 0, 0.2], 4, 6),
            ([0, 0.1, 0], 2, 3),
            ([0.2, 0.2, 0.2, 0.2], 4, 4),
            ([2.0, 0.01, 0.1], 0, 0),
        ]:
            m = Mission(s, 100)
            self.assertEqual(needed_order(m), r)
            self.assertEqual(ambiguity(m, 1, "windows")["minimum_limit_order"], w)

    def test_exhaustive_envelopes(self):
        for T in range(1, 7):
            for s in product([0.0, 0.4], repeat=T):
                model = Mission(s, 500)
                vals = [
                    model.fixed_limit([j + 1 for j, b in enumerate(bits) if b])
                    for bits in product([0, 1], repeat=T - 1)
                ]
                np.testing.assert_allclose(model.range_limit(), [min(vals), max(vals)])
                self.assertAlmostEqual(model.independent_limit(0.5), sum(vals) / len(vals))
                for design in ("windows", "subsets"):
                    for r in range(1, T + 1):
                        report = ambiguity(model, r, design)
                        for key in ("limit", "finite"):
                            l, u = report[key]
                            self.assertTrue(0 <= l <= u <= 1, (s, report))

    def test_partial_exchangeable_witness(self):
        a = ambiguity(Mission([0.0005, 0.005] * 8, 10**7), 3)
        self.assertEqual(a["finite_witness"]["edges"], list(range(1, 16, 2)))
        self.assertGreater(a["finite"][0], 0.792)
        self.assertLess(a["finite"][1], 0.924)


class Sampling(unittest.TestCase):
    def test_independent_vs_enumeration(self):
        p = [0.3, 0.25, 0.125, 0.999]
        for s in product([0.0, 0.07], repeat=5):
            model = Mission(s, 500)
            exact = sum(
                prod(q if bit else 1 - q for q, bit in zip(p, bits))
                * model.fixed_limit([i + 1 for i, v in enumerate(bits) if v])
                for bits in product([0, 1], repeat=4)
            )
            self.assertAlmostEqual(model.independent_limit(p), exact)

    def test_moment_noise_factor(self):
        for m in (1, 5, 30, 47, 1000):
            model = Mission([0.01] * 5, m)
            value = moment(model, np.ones((5, 5)), [1, 2, 4])
            self.assertEqual(value["slots"], [1, 3, 4, 5])
            w = 2 * np.pi / model.log_width
            log_rho = 2 * (loggamma(m + 1j * w).real - loggamma(float(m)))
            self.assertAlmostEqual(np.log(value["estimate"]), -2 * log_rho, places=9)

    def test_empirical_run_moment(self):
        rng = np.random.default_rng(57)
        model = Mission([0.0] * 5, 1000)
        u = np.exp(rng.uniform(np.log(model.lo), np.log(model.hi), (20000, 2)))
        y = u[:, [0, 0, 0, 1, 1]] * rng.gamma(model.m, 1 / model.m, (len(u), 5))
        self.assertAlmostEqual(moment(model, y, [1, 2, 4])["estimate"], 1.0, delta=0.02)
        self.assertAlmostEqual(moment(model, y, [1, 2, 3, 4])["estimate"], 0.0, delta=0.02)

    def test_known_identity_and_near_equal(self):
        self.assertEqual(calibrate(Mission([0.0] * 3, 1), np.ones((2, 3)))["finite"], [1.0, 1.0])
        self.assertEqual(Mission([0.1, 0.10000001], 100).fixed_limit([]), 0.0)
        self.assertGreater(Mission([0.1, 0.1], 100).fixed_limit([]), 0.8)
        self.assertEqual(slack(Mission([0.1, 0.10000001], 100)).total, 1)

    def test_calibration_counts(self):
        req = example("background")
        y = np.loadtxt(EX / "synthetic.csv", delimiter=",")
        full = evaluate(req, y)
        self.assertTrue(verify(full, y))
        compact = summarize(req, y)
        reduced = evaluate(compact)
        self.assertEqual(full["result"], reduced["result"])
        self.assertTrue(verify(reduced))
        y[1, 2] *= 1.000001
        self.assertFalse(verify(full, y))
        compact["m"] += 1
        with self.assertRaises(ValueError):
            evaluate(compact)

    def test_conflicting_counts(self):
        model = Mission([0.5], 10**7)
        self.assertEqual(calibrate(model, np.ones((20000, 1)))["reason"], "incompatible_interval")


class Partial(unittest.TestCase):
    def test_all_population_identities(self):
        from silentwing.partial import weights

        for c in range(2, 65):
            a = weights(c)
            for l in range(c + 1):
                average = ((c - l) * a[l % c] + l * a[l - 1]) / c
                self.assertEqual(average, Fraction(int(l == 0)) - Fraction((-1) ** l, 2**c))

    def test_event_decomposition(self):
        # Compare all deletions of each fixed row. This checks a pointwise identity,
        # not an independence assumption about the duplicated views.
        from silentwing.finite import event_mask
        from silentwing.partial import histograms, weights

        rng = np.random.default_rng(121)
        for signal, selected in [
            ([0.002, 0.02] * 4, [1, 3, 5, 7]),
            ([0, 0.3, 0.3, 0, 0, 0.5, 0.2], [2, 5, 7]),
            ([0.03] * 5, [1, 5]),
            ([0.0] * 5, [1, 4]),
        ]:
            model = Mission(signal, 100000)
            a = weights(len(selected))
            for row in rng.uniform(0.41, 1.9, (50, len(signal))):
                partial = np.array([[v, *np.delete(row, v - 1)] for v in selected])
                freq = histograms(model, selected, partial)
                center = sum(a[h.index(1)] for h in freq) / len(a)
                actual = int(event_mask(model, row[None, :], slack(model))[0])
                self.assertEqual(abs(center - actual), Fraction(1, 2 ** len(selected)))

    def test_partial_reports(self):
        rows = np.loadtxt(EX / "partial.csv", delimiter=",")
        req = example("partial")
        raw = evaluate(req, rows)
        self.assertTrue(verify(raw, rows))
        compact = summarize(req, rows)
        reduced = evaluate(compact)
        self.assertTrue(verify(reduced))
        self.assertEqual(raw["result"], reduced["result"])
        self.assertEqual(raw["result"]["missing_radius"], 1 / 256)
        self.assertEqual(sum(raw["result"]["stratum_sizes"]), len(rows))
        self.assertFalse(verify(raw, rows[::-1]))
        for bad in [rows[:, 1:], rows[rows[:, 0] != 1], np.ones_like(rows)]:
            with self.assertRaises(ValueError):
                evaluate(req, bad)
        with self.assertRaises(ValueError):
            evaluate(dict(req, omissions=[1, 2]), rows)
        with self.assertRaises(ValueError):
            evaluate(dict(compact, omissions=list(range(2, 17, 2))))
        compact["summary"]["histograms"][0][0] = -1
        with self.assertRaises(ValueError):
            evaluate(compact)

    def test_balanced_strata_and_invalid_population(self):
        from silentwing.partial import from_histograms

        model = Mission([0.005, 0.05] * 4, 10**7)
        hist = [[100000, 0, 0, 0], [0, 10, 0, 0], [0, 100, 0, 0], [0, 1000, 0, 0]]
        result = from_histograms(model, [1, 3, 5, 7], hist, 0.05)
        self.assertEqual(result["center"], 1 / 16)
        bad = [[0, 100000, 0, 0]] * 4
        result = from_histograms(model, [1, 3, 5, 7], bad, 0.05)
        self.assertEqual(result["reason"], "incompatible_interval")
        self.assertEqual(result["finite"], [0.0, 1.0])


class Protocol(unittest.TestCase):
    def test_examples(self):
        for name, status in [
            ("pass", "pass"),
            ("fail", "fail"),
            ("uncertain", "inconclusive"),
            ("mixture", "inconclusive"),
            ("unknown", "inconclusive"),
        ]:
            x = evaluate(example(name))
            self.assertTrue(verify(x))
            self.assertEqual(x["result"]["decision"], status)
        for name in ("order3", "order15", "window15"):
            self.assertTrue(verify(evaluate(example(name))))

    def test_boundary_guard(self):
        self.assertEqual(decision([0.99, 1], 0.99), "inconclusive")
        self.assertEqual(decision([0.5, 0.99], 0.99), "inconclusive")
        self.assertEqual(decision([0.9901, 1], 0.99), "pass")

    def test_validation(self):
        for field, bad in [
            ("signal", [True, 0.1]),
            ("signal", [-1.0]),
            ("signal", []),
            ("signal", [float("inf")]),
            ("m", False),
            ("m", 1.2),
            ("lo", 0),
            ("hi", 0.1),
            ("cuts", [2, 2]),
            ("cuts", [4]),
            ("target", 1),
            ("model", "other"),
            ("unknown", 1),
        ]:
            spec = example("pass")
            spec[field] = bad
            with self.assertRaises(ValueError):
                evaluate(spec)
        with self.assertRaises(ValueError):
            evaluate(example("background"), np.zeros((2, 16)))
        with self.assertRaises(ValueError):
            evaluate(example("background"), np.ones((3, 12)))
        with self.assertRaises(ValueError):
            evaluate(example("background"))
        with self.assertRaises(ValueError):
            evaluate(example("pass"), np.ones((3, 4)))
        with self.assertRaises(ValueError):
            ambiguity(Mission([0.001], 10), 2)
        with self.assertRaises(ValueError):
            evaluate(dict(example("order3"), design="unrecognized"))
        with self.assertRaises(ValueError):
            evaluate(dict(example("mixture"), components=[{"cuts": [], "weight": 0.2}]))

    def test_replay_not_just_checksum(self):
        rep = evaluate(example("pass"))
        wrong = copy.deepcopy(rep)
        wrong["result"]["decision"] = "fail"
        self.assertFalse(verify(wrong))
        del wrong["sha256"]
        wrong["sha256"] = digest(wrong)
        self.assertFalse(verify(wrong))

    def test_command_line(self):
        with tempfile.TemporaryDirectory() as folder:

            def run(*args):
                return subprocess.run(
                    [sys.executable, "-B", "-m", "silentwing", *args],
                    check=False,
                    capture_output=True,
                    text=True,
                )

            out = Path(folder) / "report.json"
            args = ["evaluate", EX / "order3.json", "--out", out]
            self.assertEqual(run(*args).returncode, 0)
            self.assertEqual(run("verify", out).returncode, 0)
            self.assertEqual(run(*args).returncode, 2)
            brief = run("evaluate", EX / "spread.json", "--brief")
            self.assertEqual(brief.returncode, 0)
            self.assertIn("worst_case_gap", brief.stdout)
            self.assertIn("0.007332", brief.stdout)
            self.assertEqual(len(brief.stdout.splitlines()), 1)
            saved = Path(folder) / "pass.report.json"
            short = run("evaluate", EX / "pass.json", "--brief", "--out", saved)
            self.assertEqual(short.stdout.strip(), "pass  finite=[0.992098, 1.000000]  target=0.99")
            self.assertTrue(verify(json.loads(saved.read_text())))
            self.assertEqual(run("verify", saved, "--brief").returncode, 2)
            out.write_text('{"m":1,"m":2}')
            self.assertIn("duplicate", run("evaluate", out).stderr)


if __name__ == "__main__":
    unittest.main()
