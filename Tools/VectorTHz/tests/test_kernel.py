"""These tests compile the actual supplied WarpX kernel headers, in serial only."""

import unittest

import numpy as np
from bench import run
from bench.adapters import finite_error, leapfrog_error
from bench.cpu import segment


class KernelTests(unittest.TestCase):
    def test_clipping(self):
        stats = run.boundaries()
        if "upstream" in stats["cases"][0]:
            self.assertEqual(stats["cases"][0]["upstream"], 0.0)
        for row in stats["cases"]:
            self.assertAlmostEqual(row["patched"], row["exact"], delta=1e-14)
        self.assertLess(stats["max_abs_error"], 5e-14)

    def test_partition_and_sentinel(self):
        # Chunking a constant segment cannot change its deposit.
        a = segment(-0.5, 1.5, n=23)
        b = segment(-0.5, 0.377, n=23) + segment(0.377, 1.5, n=23)
        np.testing.assert_allclose(a, b, rtol=0.0, atol=1.0e-14)
        np.testing.assert_allclose(a[0, :-1], 1 / 23, rtol=0.0, atol=1.0e-14)
        np.testing.assert_array_equal(a[:, -1], np.zeros(3))

    def test_polarization_and_absolute_si(self):
        data = run.polarization()
        for case in data["cases"].values():
            self.assertLess(case["relative_waveform_error"], 2e-11)
            self.assertLess(case["max_error_stokes"], 2e-11)
            self.assertAlmostEqual(
                case["peak_si"] / data["theory_E0_V_per_m"], 1.0, delta=2e-11
            )

    def test_scaling_and_delay(self):
        data = run.delays()
        for name in ["advance_rel", "radius_rel", "charge_rel", "cancellation_rel"]:
            self.assertLess(data[name], 2e-11)
        self.assertEqual(data["inertial_max"], 0.0)
        for k, expected in enumerate((4.0, 2.0, 0.0)):
            self.assertAlmostEqual(
                data["pair_energy_ratios"][f"quarter_cycles_{k}"],
                expected,
                delta=1.0e-11,
            )
        self.assertAlmostEqual(data["scaled_energy_ratio"], 49.0, delta=1e-10)

    def test_spatial_variation(self):
        data = run.radial()
        for key in ["max_error_stokes", "relative_azimuthal", "relative_longitudinal"]:
            self.assertLess(data[key], 2e-11)

    def test_off_axis_convergence(self):
        rows = run.convergence()["relative_l2"]
        self.assertTrue(
            all(a["patched"] > b["patched"] for a, b in zip(rows, rows[1:]))
        )
        self.assertGreater(np.log2(rows[0]["patched"] / rows[-1]["patched"]) / 4, 1.7)
        self.assertLess(rows[-1]["patched"], 2.0e-5)
        if "upstream" in rows[-1]:
            self.assertLess(rows[-1]["patched"], 0.05 * rows[-1]["upstream"])

    def test_spherical_energy_balance(self):
        errors = [x["relative_error"] for x in run.energy()["refinement"]]
        self.assertLess(errors[-1], 1.0e-4)
        self.assertTrue(all(a > 3 * b for a, b in zip(errors, errors[1:])))

    def test_staggered_time_adapter(self):
        self.assertLess(leapfrog_error(), 5.0e-12)

    def test_finite_distance_midpoint(self):
        self.assertLess(finite_error(), 5.0e-12)


if __name__ == "__main__":
    unittest.main()
