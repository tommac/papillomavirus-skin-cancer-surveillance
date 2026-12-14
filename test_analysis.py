"""Check arithmetic independently of the published source files."""

import json
from itertools import combinations
from unittest import TestCase

import numpy as np
from reproduce import bounds, estimate
from scipy import stats
from sources import andresen, interaction, moments, net_kernel, permutation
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
