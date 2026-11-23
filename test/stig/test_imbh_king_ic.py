"""Tests for the IMBH King benchmark: initial conditions (imbh_king_ic.build_ics)
and the cluster-loop profile summary parser (bench_imbh_king.parse_profile_line).

Run (from petar/): stigmergy/run.sh -- python3 -m pytest PeTar/test/stig/test_imbh_king_ic.py
Food: .scratch/hard-step-taskflow/issues/03-imbh-king-benchmark-and-baseline.md
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import imbh_king_ic as ic  # noqa: E402
import bench_imbh_king as bench  # noqa: E402


def potential_energy_bruteforce(m, x):
    """Independent O(N^2) double loop, G=1, no softening."""
    u = 0.0
    n = len(m)
    for i in range(n):
        for j in range(i + 1, n):
            u -= m[i] * m[j] / np.sqrt(np.sum((x[i] - x[j]) ** 2))
    return u


def toy_stars(n=64, seed=3):
    """Equal-mass stars, deliberately off-centre and moving, to exercise the shift."""
    rng = np.random.default_rng(seed)
    m = np.full(n, 1.0 / n)
    x = rng.normal(size=(n, 3)) + np.array([0.3, -0.2, 0.1])
    v = rng.normal(size=(n, 3)) * 0.4 + np.array([0.05, 0.0, -0.07])
    return m, x, v


class BuildIcs(unittest.TestCase):
    def setUp(self):
        self.m, self.x, self.v = toy_stars()
        self.imbh, self.twin = ic.build_ics(self.m, self.x, self.v, imbh_frac=0.015)

    def test_imbh_is_first_particle_at_origin_at_rest(self):
        m, x, v = self.imbh
        self.assertEqual(len(m), len(self.m) + 1)
        self.assertTrue(np.all(x[0] == 0.0))
        self.assertTrue(np.all(v[0] == 0.0))

    def test_imbh_mass_fraction_of_total(self):
        m, _, _ = self.imbh
        self.assertAlmostEqual(m[0] / m.sum(), 0.015, places=14)

    def test_twin_has_no_imbh_and_same_star_positions(self):
        m, x, _ = self.twin
        self.assertEqual(len(m), len(self.m))
        np.testing.assert_array_equal(x, self.imbh[1][1:])
        np.testing.assert_array_equal(m, self.imbh[0][1:])

    def test_zero_centre_of_mass_and_momentum(self):
        for m, x, v in (self.imbh, self.twin):
            self.assertLess(np.abs((m[:, None] * x).sum(axis=0)).max(), 1e-14)
            self.assertLess(np.abs((m[:, None] * v).sum(axis=0)).max(), 1e-14)

    def test_virial_ratio_half_against_bruteforce_potential(self):
        for m, x, v in (self.imbh, self.twin):
            t = 0.5 * np.sum(m * np.sum(v * v, axis=1))
            u = potential_energy_bruteforce(m, x)
            self.assertAlmostEqual(-t / u, 0.5, delta=1e-12)

    def test_star_positions_relative_shape_kept(self):
        # Only the centre-of-mass shift is applied to positions (Henon units kept).
        _, x, _ = self.twin
        d_in = self.x[1] - self.x[0]
        d_out = x[1] - x[0]
        np.testing.assert_allclose(d_out, d_in, rtol=0, atol=1e-14)


class ParseProfile(unittest.TestCase):
    LINE = ("STIG_CLUSTER_LOOP n_thread=4 n_loop=10 wall=2.0 busy=4.0 "
            "hard_wall=3.0 dom_steps=5 dom_total=1.5 dom_hermite=1.0 dom_ar=0.25 dom_nptcl_max=300")

    def test_utilisation_and_split(self):
        p = bench.parse_profile_line(self.LINE)
        self.assertEqual(p["n_thread"], 4)
        self.assertAlmostEqual(p["utilisation"], 0.5)          # 4.0 / (2.0 * 4)
        self.assertAlmostEqual(p["dom_hermite_frac"], 1.0 / 1.5)
        self.assertAlmostEqual(p["dom_ar_frac"], 0.25 / 1.5)
        self.assertAlmostEqual(p["hard_wall"], 3.0)


if __name__ == "__main__":
    unittest.main()
