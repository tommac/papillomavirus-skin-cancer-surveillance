"""Offline arithmetic check of the main paper tables using only Python 3.12.

Starts at published moments and enumeration summaries. For the original
trajectories and label permutations use reproduce.py --check --sources.
"""

import csv
import json
from math import comb, exp, lgamma, pi, sqrt
from pathlib import Path
from unittest import TestCase, main

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "data/summary.json").read_text())


def results(name):
    with (ROOT / "results" / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def t_cdf(x, df):
    """Integrate the Student density between zero and x by Simpson's rule."""
    normalizer = exp(lgamma((df + 1) / 2) - lgamma(df / 2)) / sqrt(df * pi)
    step = x / 512
    total = 0
    for i in range(513):
        weight = 1 if i in (0, 512) else (4 if i % 2 else 2)
        total += weight * (1 + (i * step) ** 2 / df) ** (-(df + 1) / 2)
    return 0.5 + normalizer * step * total / 3


class Check(TestCase):
    def test_estimates(self):
        expected = {
            "week25": 6.2,
            "onset_week": -1.3,
            "net_to_week25": 5.8,
            "four_visits": 1.4,
            "shared": 4.07,
            "after_four": 2.67,
        }
        output = {r["contrast"]: r for r in results("estimates")}
        self.assertEqual(output.keys(), expected.keys())
        data = dict(DATA["endpoints"])
        for label, rows, cols, bounds in DATA["contrasts"]:
            self.assertEqual(rows[1], cols[1])
            data[label] = [rows, cols]
            if label == "shared":
                self.assertEqual([v / 10 for v in bounds], [2.5, 5.4])
        for label, (a, b) in data.items():
            paired = label not in DATA["endpoints"]
            self.assertEqual((a[0], b[0]), (10, 10))
            diff = a[1] / 100 if paired else (b[1] - a[1]) / 10
            self.assertAlmostEqual(diff, expected[label])
            r = output[label]
            self.assertAlmostEqual(diff, float(r["sham_minus_colonized"]))
            parts = [
                (q - s * s / n) / (n * (n - 1)) / (100 if paired else 1)
                for n, s, q in (a, b)
            ]
            df = sum(parts) ** 2 / sum(v * v / 9 for v in parts)
            for key, probability in [("lower95", 0.025), ("upper95", 0.975)]:
                point = (float(r[key]) - diff) / sqrt(sum(parts))
                self.assertAlmostEqual(t_cdf(point, df), probability, places=7)

    def test_reference_distributions(self):
        rows = results("permutations")
        self.assertEqual(len(rows), 3)
        for r, (k, v, s, x, n), pair in zip(
            rows,
            DATA["permutations"],
            [(1624, comb(20, 10)), (64, 900), (22, 180)],
            strict=True,
        ):
            self.assertEqual(k, r["preserved"])
            self.assertEqual((x, n), pair)
            self.assertEqual(v / 100, 4.07)
            self.assertAlmostEqual(s / (100 * n), float(r["reference_mean"]))
            self.assertAlmostEqual(x / n, float(r["two_sided"]))

    def test_entries_and_microscopy(self):
        (c, cap_c), (s, cap_s) = DATA["turnover"]
        self.assertEqual((s, c, cap_s, cap_c), (106, 50, 522, 197))
        feasible = [(x, s - c + x) for x in range(cap_s + 1) if 0 <= s - c + x <= cap_c]
        self.assertEqual((feasible[0], feasible[-1]), ((0, 56), (141, 197)))
        self.assertEqual(
            [
                (int(r["extra_sham"]), int(r["replacements_to_tie"]))
                for r in results("turnover")
                if r["feasible"] == "1"
            ],
            feasible,
        )
        with (ROOT / "data/andresen.csv").open(newline="") as stream:
            panels = [row[2] for row in list(csv.reader(stream))[1:] if row[0] == "1J"]
        self.assertEqual([panels.count(k) for k in ("C_pct", "U_pct")], [55, 61])
        self.assertGreater(len(panels) - 55, 6 * 10)


if __name__ == "__main__":
    main(verbosity=2)
