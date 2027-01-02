"""Offline tests for the projection controls, derivatives and released figures."""
import unittest
from xml.etree import ElementTree

import numpy as np

from null_solver import ROOT, spaces, probe, phase_for_metric
from study import study
from report import tables, compare_original, verify
from transfer import parameters, link
from trust_phase import solve


class NullTests(unittest.TestCase):
    def test_orthogonal(self):
        h = np.eye(16, dtype=complex)[None, :, :]
        M, d = spaces(h, 12)
        self.assertAlmostEqual(d["trace_factor_mean"], 1.)
        for name in ("Null", "Trace"):
            np.testing.assert_allclose(M[name], M["Original"], atol=1.e-12)

    def test_nonorthogonal(self):
        # Three independent but nearly parallel protected rows.
        h = np.eye(16, dtype=complex)
        h[1:3, 0] = 10.
        M, d = spaces(h[None, :, :], 3)
        self.assertEqual(d["above_two"], 1)
        self.assertGreater(M["Original"][0, 0, 0].real, 1.)
        self.assertLess(abs(M["Null"][0, 0, 0]), 1.e-12)
        self.assertGreater(d["trace_factor_mean"], 1.)
        h[1] = h[0]
        with self.assertRaises(ValueError):
            spaces(h[None, :, :], 3)

    def test_same_steps(self):
        h, g, b, t = link(parameters("4a", 4), 0, 3)
        weights, _ = spaces(h, 12)
        a, x = solve(h, g, b, t)
        r, y = phase_for_metric(h, g, b, t, weights["Original"])
        np.testing.assert_array_equal(x["steps"], y["steps"])
        np.testing.assert_allclose(r, a, atol=1.e-10, rtol=0.)
        for Q in weights.values():
            err = probe(h, g, b, t, Q)
            self.assertLess(max(err.values()), 2.e-6)

    def test_short_trial(self):
        rec = study(0, draws=3)
        self.assertEqual(len(rec["results"]), 6)
        for q in rec["results"].values():
            self.assertLess(max(q["error"].values()), 1.e-7)
            self.assertEqual(len(q["raw"]["rate"]), 3)
            self.assertGreaterEqual(q["min_margin"], -1.e-8)

    def test_records(self):
        means, changes, geometry = tables()
        self.assertEqual(len({q["case"] for q in means}), 35)
        self.assertEqual(sum(q["n"] for q in geometry), 35000)
        self.assertTrue(all(x["n"] == 1000 for x in changes))
        for a in changes:
            x, y = [next(t for t in means if t["case"]==a["case"] and t["scale"]==a["scale"]
                         and t["metric"]==m) for m in (a["metric"], a["reference"])]
            for key in ("rate", "overlap", "spill"):
                self.assertAlmostEqual(a[key+"_change"], x[key]-y[key], places=11)
        self.assertEqual(len(verify(ROOT)), 8)
        for name in ROOT.glob("projection-*.svg"):
            chart = ElementTree.fromstring(name.read_text(encoding="utf-8"))
            self.assertTrue(chart.tag.endswith("svg"))

    def test_single_hotspot(self):
        import csv
        from closed_form import SINGLE, align
        from report import load, decode, mean_se
        h, g, b, _ = link(parameters("4a", 1), 0, 3)
        # Include a missing direct path and a zero reflection coefficient.
        h[0, -1] = 0.
        b[1, 0, 0] = 0.
        t, v, limit, err = align(h, g, b)
        got = (h[:, -1:, :] + (b * np.exp(1j*t[:, None, :])) @ g) @ v
        np.testing.assert_allclose(abs(got[:, 0, 0])**2, limit, rtol=1.e-12, atol=1.e-12)
        self.assertLess(max(err.values()), 1.e-10)
        with (ROOT/"single.csv").open(encoding="utf-8", newline="") as f:
            entries = list(csv.DictReader(f))
        self.assertEqual(len(entries), 40)
        seen = {}
        wanted = {(i, s, m) for i in SINGLE for s in ("Trust", "Normalized")
                  for m in ("Null", "Trace")}
        for r in entries:
            i = int(r["case"])
            wanted.remove((i, r["scale"], r["metric"]))
            a, failed = decode(load(ROOT, i)["results"][r["scale"]+"_"+r["metric"]])
            self.assertEqual(int(r["n"]), 1000)
            self.assertEqual(int(r["iterative_stops"]), 1000-len(failed))
            answer = float(r["closed_rate"])
            self.assertEqual(answer, seen.setdefault(i, answer))
            self.assertAlmostEqual(answer-mean_se(a["rate"])[0], float(r["rate_change"]), places=8)
            self.assertLess(float(r["relative_gap"]), 1.e-10)
            self.assertLess(float(r["watts"]), 1.e-7)
            self.assertGreaterEqual(float(r["min_margin"]), -1.e-8)
        self.assertFalse(wanted)

    def test_extended_budget(self):
        import json
        from phase_budget import table, csv_text
        rows = table(json.loads((ROOT/"continued.json").read_bytes()))
        self.assertEqual(len(rows), 96)
        self.assertEqual((ROOT/"continued.csv").read_bytes(), csv_text(rows).encode("utf-8"))
        for x in rows:
            self.assertGreaterEqual(x["initial_pending"], x["phase_pending"])
            self.assertLessEqual(x["stops"]+x["phase_pending"], x["n"])
            if x["cap"] == 240:
                self.assertEqual(x["change_from_240"], 0.)
            if x["metric"] == "Original":
                self.assertEqual(x["change_vs_original"], 0.)

    def test_controls_if_present(self):
        # The full simulation records in the parent folder can be checked separately.
        self.assertLess(compare_original(ROOT, required=False)["peak"], 1.e-7)


if __name__ == "__main__":
    unittest.main()
