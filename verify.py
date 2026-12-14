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

    def test_duration_and_truncation(self):
        groups = DATA["durations"]
        self.assertEqual([g[0] for g in groups], list(range(3, 13)))
        self.assertEqual([g[1] for g in groups], [10, 0, 0, 0, 10, 45, 5, 26, 2, 2])
        self.assertEqual(
            [g[5] for g in groups], [140, 135, 205, 257, 319, 313, 385, 409, 409, 407]
        )
        self.assertEqual(sum(g[4] for g in groups), 407)
        self.assertEqual(sum(g[4] for g in groups if g[0] in (8, 10)), 310)
        exact = [g for g in groups if g[1]]
        for row, (k, n, c, s, total, _) in zip(
            results("durations"), exact, strict=True
        ):
            self.assertTrue(max(c, s) <= n <= c * s)
            self.assertEqual(
                list(map(int, list(row.values())[:5])), [k, n, c, s, total]
            )
            self.assertAlmostEqual(float(row["mean"]), total / n)
            self.assertAlmostEqual(float(row["contribution"]), total / 100)
        cum = 0
        for row, (k, _, _, _, _, total) in zip(
            results("horizons"), groups, strict=True
        ):
            self.assertEqual(int(row["cap_weeks"]), k)
            self.assertEqual(
                int(row["pairs_reaching_cap"]), sum(g[1] for g in groups if g[0] >= k)
            )
            cum += float(row["increment"])
            self.assertAlmostEqual(cum, total / 100)
            self.assertAlmostEqual(float(row["capped_mean"]), total / 100)

    def test_interaction_and_deletions(self):
        omissions = results("omit_one")
        self.assertEqual(len(omissions), 6)
        for r, (label, a, b, _), q in zip(
            results("variance"), DATA["contrasts"], (3605, 2161), strict=True
        ):
            self.assertEqual(r["contrast"], label)
            extra = DATA["diagnostics"][label]
            self.assertEqual(extra["squares"], q)
            total = a[1]
            # Partition the centered sum of squares into row, column
            # and residual terms, independently of reproduce.py.
            between = [ss / 10 - total**2 / 100 for _, _, ss in (a, b)]
            rss = q - total**2 / 100 - sum(between)
            self.assertAlmostEqual(rss, 150.09)
            proj = sum(between) / 900
            metrics = [
                q,
                rss,
                rss / 81,
                between[0] / 900,
                between[1] / 900,
                proj,
                rss / 8100,
                proj - rss / 8100,
            ]
            for col, x in zip(list(r.values())[1:], metrics, strict=True):
                self.assertAlmostEqual(float(col), x)
            ranges = extra["omitted_sums"]
            for arm, (lo, hi) in zip(
                ("colonized", "sham", "either"),
                ranges + [[min(v[0] for v in ranges), max(v[1] for v in ranges)]],
                strict=True,
            ):
                (row,) = [
                    v
                    for v in omissions
                    if v["contrast"] == label and v["omitted_arm"] == arm
                ]
                self.assertEqual(int(row["deletions"]), 20 if arm == "either" else 10)
                self.assertAlmostEqual(float(row["minimum"]), (total - hi) / 90)
                self.assertAlmostEqual(float(row["maximum"]), (total - lo) / 90)

    def test_aligned_entry_bounds(self):
        from decompose import aggregate, check, dp

        rows = check()
        self.assertEqual(
            rows,
            [
                ["week3", 120, -20, 140, 500, 810, -380, 930, 12, 0],
                ["shared", 352, -55, 407, 1826, 3761, -1474, 4113, 36, 0],
            ],
        )
        # A tie at the lower cost bound: 35 transitions counted ten
        # times and one counted twice. No replacement counts more than ten.
        slots = dict(
            json.loads((ROOT / "data/entry_bounds.json").read_text())["shared"][
                "colonized"
            ]["slots"]
        )
        self.assertTrue(slots[10] >= 35 and slots[2] >= 1)
        self.assertEqual(35 * 10 + 2, 352)
        self.assertLess(35 * max(slots), 352)
        # A transition is shared across pairs. With all weights 2, a
        # weighted total of 1 is impossible even when the capacity is large.
        self.assertEqual(dp([[2, 2]]), {0: 0, 2: 1, 4: 2})
        self.assertEqual(dp([]), {0: 0})
        ex = aggregate([[1, 1, 2]], [[1, 1], [1, 1, 1]])["shared"]
        self.assertEqual(
            ex["colonized"], {"entries": 1, "losses": 0, "slots": [[1, 1], [2, 1]]}
        )

    def test_joint_entry_bounds(self):
        # Independent extrema via deficits. Force the extra colonized slots
        # first, then add one pair of replacements at a time when beneficial.
        groups = json.loads((ROOT / "data/entry_bounds.json").read_text())["shared"]
        c, s = (groups[k] for k in ("colonized", "sham"))
        a, b = ([10 - w for w, n in arm["slots"] for _ in range(n)] for arm in (c, s))
        self.assertEqual((len(a), len(b), sum(a)), (197, 522, 144))
        base = s["entries"] - c["entries"]
        self.assertEqual(base, 352)
        self.assertEqual(sum(x == 0 for x in a), 161)
        rows = results("joint_entries")
        self.assertEqual(len(rows), 2)
        for r, gap, limits in zip(
            rows, (56, 52), ((-1032, -64), (-1012, -24)), strict=True
        ):
            self.assertEqual(int(r["extra_colonized_to_tie"]), gap)
            self.assertEqual(int(r["sham_min"]) - int(r["colonized_min"]), gap)
            # Upper witness includes all nonzero colonized deficits and no sham.
            high = base - 10 * gap + sum(a)
            # To minimize, take smallest colonized and largest sham deficits.
            ordered = sorted(a)
            gains = (y - x for x, y in zip(ordered[gap:], sorted(b, reverse=True)))
            low = base - 10 * gap + sum(ordered[:gap]) - sum(max(0, z) for z in gains)
            self.assertEqual((low, high), limits)
            self.assertEqual((int(r["weighted_min"]), int(r["weighted_max"])), limits)
            self.assertEqual(
                (float(r["mean_min"]), float(r["mean_max"])), (low / 100, high / 100)
            )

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
