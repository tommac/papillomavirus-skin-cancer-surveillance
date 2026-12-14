"""Check arithmetic independently of the published source files."""

import json
from itertools import combinations, product
from unittest import TestCase

import numpy as np
from scipy import stats

from reproduce import bounds, estimate, kernel_variance
from sources import (
    andresen,
    duration_summary,
    interaction,
    kernel_summary,
    moments,
    net_kernel,
    permutation,
)
from support import ROOT

DATA = json.loads((ROOT / "data/summary.json").read_text())


class TestAnalysis(TestCase):
    def test_shared_duration(self):
        paths = [[4, 6, 7, 10], [1, 5], [3, 5, 11], [1, 1, 3]]
        mat = net_kernel(paths)
        self.assertEqual(mat[0, 1], 2)
        self.assertEqual(mat[0, 2], 5)
        self.assertEqual(net_kernel(paths, 2)[0, 2], 0)
        np.testing.assert_array_equal(mat, -mat.T)
        self.assertTrue(np.all(net_kernel(paths, 1) == 0))

    def test_reassignment_reference(self):
        mat = net_kernel([[4, 6, 7], [1, 5], [3, 5, 11], [1, 1, 3]])
        choices = list(combinations(range(4), 2))
        for labels, sets in [
            ([0] * 4, choices),
            ([0, 1, 0, 0], [c for c in choices if 1 in c]),
        ]:
            vals = [
                sum(mat[i, j] for i in a for j in range(4) if j not in a) for a in sets
            ]
            n = len(vals)
            center = sum(vals)
            count = sum(abs(x * n - center) >= abs(vals[0] * n - center) for x in vals)
            self.assertEqual(permutation(mat, labels), [vals[0], center, count, n])

    def test_projection(self):
        g, h = [1, 2, 3, 6], [3, 6, 8, 10]
        a = np.subtract.outer(h, g)
        v = estimate(moments(a.sum(0)), moments(a.sum(1)), True)
        ci = stats.ttest_ind(h, g, equal_var=False).confidence_interval()
        np.testing.assert_allclose(v, [np.mean(h) - np.mean(g), ci.low, ci.high])
        self.assertAlmostEqual(estimate(*DATA["contrasts"][0][1:3], True)[0], 4.07)
        self.assertAlmostEqual(estimate(*DATA["endpoints"]["four_visits"])[0], 1.4)

    def test_nonadditive_variance(self):
        # Unequal sample sizes. Enumerate every iid draw with replacement
        # from two equiprobable trajectories per arm, including tied samples.
        population = net_kernel([[1, 2], [2, 4, 9], [2, 0, 6], [3, 5, 6]])[:2, 2:]
        samples, projections, corrected = [], [], []
        for a in product(range(2), repeat=2):
            for b in product(range(2), repeat=3):
                h = population[np.ix_(a, b)]
                r = h - h.mean(axis=1, keepdims=True) - h.mean(axis=0) + h.mean()
                info = kernel_variance(
                    moments(h.sum(1)), moments(h.sum(0)), kernel_summary(h)["squares"]
                )
                self.assertAlmostEqual(info[1], np.sum(r**2))
                samples.append(h.mean())
                projections.append(info[-3])
                corrected.append(info[-1])
        self.assertGreater(np.mean(projections), np.var(samples))
        self.assertAlmostEqual(np.mean(corrected), np.var(samples))

    def test_duration_horizon(self):
        paths = [[1, 2, 3, 4], [2, 3, 4, 6, 9], [4, 3, 8, 11, 15], [1, 3, 4, 6, 9, 10]]
        rows = duration_summary(paths, 2)
        self.assertEqual(rows, [[3, 2, 1, 2, 6, 10], [4, 2, 1, 2, 5, 11]])
        for cap, _, _, _, _, total in rows:
            # Recalculate from the timelines without net_kernel.
            vals = []
            for c, s in product(paths[:2], paths[2:]):
                end = min(len(c) - 1, len(s) - 1, cap)
                vals.append((s[end] - s[0]) - (c[end] - c[0]))
            self.assertEqual(total, sum(vals))

    def test_invasive_bounds(self):
        a = next(r for r in DATA["xpc"] if r[:2] == ["invasive", 30])
        np.testing.assert_allclose(bounds(*a[2:]), [4 / 13 - 3 / 15, 7 / 13])
        np.testing.assert_allclose(bounds(1, 0, 5, 2, 0, 5), [0.2, 0.2])

    def test_depletion_and_microscopy(self):
        g = andresen()
        self.assertEqual((len(g["C_pct"]), len(g["U_pct"])), (55, 61))
        self.assertGreater(len(g["U_pct"]), 6 * 10)
        exp = [[2, 4, 6], [4, 8, 12], [1, 2, 3], [2, 4, 6]]
        self.assertEqual(interaction(exp, True)[0], 1)
        self.assertEqual(interaction(exp, False)[0], 2)

    def test_capacity_is_hypothetical(self):
        from field_limits import profiles, sensitivity

        self.assertEqual(profiles(61, 6, 1, 10), ())
        eleven, twelve = sensitivity(andresen())
        self.assertGreater(eleven[1], 0)
        self.assertLess(twelve[1], 0)


class TestEntryBounds(TestCase):
    def test_exhaustive_toy_histories(self):
        from itertools import product

        from decompose import bounds, dp

        slots = [[3, 2], [5, 1]]
        feasible = {}
        for a, b in product(range(3), range(2)):
            x = 3 * a + 5 * b
            feasible[x] = min(a + b, feasible.get(x, 99))
        self.assertEqual(dp(slots), feasible)
        c = {"entries": 0, "losses": 0, "slots": [[2, 2]]}
        s = {"entries": 1, "losses": 0, "slots": []}
        self.assertIsNone(bounds({"sham": s, "colonized": c})[-2])
        s["slots"] = [[3, 1]]
        self.assertEqual(bounds({"sham": s, "colonized": c})[-2:], [3, 3])

    def test_two_windows_exhaustive(self):
        from itertools import product

        from joint import conditioned_bounds

        c, s = [0, 2, 3, 3], [1, 1, 3]
        for gap in range(-len(s), len(c) + 1):
            feasible = [
                7 + sum(a * b for a, b in zip(s, y)) - sum(a * b for a, b in zip(c, x))
                for x in product((0, 1), repeat=len(c))
                for y in product((0, 1), repeat=len(s))
                if sum(x) - sum(y) == gap
            ]
            self.assertEqual(
                conditioned_bounds(gap, 7, c, s), (min(feasible), max(feasible))
            )
        with self.assertRaises(ValueError):
            conditioned_bounds(5, 7, c, s)
