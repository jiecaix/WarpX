"""Independent checks for coherent vector spectra and angular mode diagnostics."""

import unittest

import numpy as np
from numpy.testing import assert_allclose
from vthz.optics import analyze, basis, solid_angle


class OpticalChecks(unittest.TestCase):
    def test_basis(self):
        for frame in ("transport", "spherical"):
            a, b, n = basis([0, 0.4, 2.7], [0, 0.8, 4.1], frame)
            assert_allclose(np.cross(a, b), n, atol=8e-16)
            assert_allclose((a * a).sum(-1), 1.0, atol=8e-16)
            assert_allclose((b * b).sum(-1), 1.0, atol=8e-16)
        x, y, _ = basis([0], [0.2, 1.4])
        assert_allclose(x[0], [[1.0, 0.0, 0.0]] * 2, atol=1e-15)
        assert_allclose(y[0], [[0.0, 1.0, 0.0]] * 2, atol=1e-15)

    def test_stokes_phase_and_si(self):
        n, dt = 200, 5e-14
        t = (np.arange(n) + 2.75) * dt
        f, amp, R, a0 = 1e12, 4e3, 0.7, 0.816
        arg = 2 * np.pi * t * f + a0
        E = np.zeros((n, 1, 1, 3))
        for ratio in (0, 0.4, 1.0, -1.0):
            E[:, 0, 0, 0] = amp * np.cos(arg)
            E[:, 0, 0, 1] = amp * ratio * np.sin(arg)
            z = analyze(t, [0], [0], E, R, fmin=f, fmax=f)
            self.assertEqual(z["A"].shape, (1, 1, 1))
            norm = amp * dt * n / 2
            assert_allclose(z["A"] / norm, np.exp(1j * a0), atol=1e-13)
            assert_allclose(z["B"] / norm, -1j * ratio * np.exp(1j * a0), atol=1e-13)
            for i, target in enumerate((1 + ratio**2, 1 - ratio**2, 0.0, -2 * ratio)):
                assert_allclose(z["S" + str(i)] / norm**2, target, atol=1e-13)
            if ratio:
                assert_allclose(z["phase_rad"], -np.sign(ratio) * np.pi / 2, atol=1e-12)
            else:
                self.assertTrue(np.isnan(z["phase_rad"]).all())
            assert_allclose(z["chi_rad"], -np.arctan(ratio), atol=1e-13)
            self.assertEqual(z["psi_valid"].item(), abs(ratio) != 1)
            target = (
                8.8541878188e-12
                * 299792458
                * R
                * R
                * amp**2
                * n
                * dt
                * (1 + ratio**2)
                / 2
            )
            assert_allclose(z["dW_dOmega_band"], target, rtol=1e-13)
            self.assertTrue(np.isnan(z["dW_df"]).all())
            self.assertTrue(np.isnan(z["concurrence"]).all())

    def test_parseval_and_block(self):
        rng = np.random.default_rng(928)
        for n in (51, 52):
            t = np.arange(n) * 2e-14
            E = rng.standard_normal((n, 3, 4, 3))
            args = (t, [0, 0.2, 0.5], [0, 0.4, 1.0, 6.2], E, 1.0)
            for win in ("rect", "hann"):
                z = analyze(*args, window=win)
                self.assertLess(z["parseval_rel"], 2e-15)
                assert_allclose(z["dW_dOmega_band"], z["dW_dOmega_time"], rtol=2e-15)
                z2 = analyze(
                    *args, window=win, block=2, fmin=z["f_Hz"][1], fmax=z["f_Hz"][4]
                )
                for k in ("A", "B", "dW_df", "S0", "S3", "chi_rad", "gram"):
                    assert_allclose(z2[k], z[k][1:5], rtol=1e-12)
                assert_allclose(z2["dW_dOmega_fft"], z["dW_dOmega_time"], rtol=2e-15)
                self.assertFalse(z["valid"][0].any())
                self.assertEqual(z["valid"][-1].all(), n % 2 == 1)

    def test_dc_and_nyquist(self):
        n = 12
        E = np.zeros((n, 1, 1, 3))
        E[:, 0, 0, 0] = 2.0 + (-1.0) ** np.arange(n)
        z = analyze(np.arange(n), [0], [0], E, 1)
        assert_allclose(z["dW_df_dOmega"][0] / z["dW_df_dOmega"][-1], 4.0)
        self.assertFalse(z["valid"].any())
        self.assertLess(z["parseval_rel"], 1e-15)

    def test_aperture(self):
        th = np.linspace(0, np.pi, 17)
        ph = np.linspace(-np.pi, np.pi, 13)
        assert_allclose(solid_angle(th, ph).sum(), 4 * np.pi, rtol=1e-15)
        assert_allclose(solid_angle([0, 1e-9], ph).sum(), np.pi * 1e-18, rtol=1e-14)
        self.assertTrue(np.isnan(solid_angle(th, [0])).all())
        self.assertTrue(np.isnan(solid_angle([-0.1, 0, 0.1], ph)).all())
        self.assertTrue(np.isnan(solid_angle(th, [0, 7])).all())

    def test_classical_modes_depend_on_frame(self):
        t = np.arange(64) / 64
        th, ph = np.linspace(0.1, 0.5, 6), np.linspace(0, 2 * np.pi, 17)
        e1, e2, _ = basis(th, ph, "spherical")
        pulse = np.cos(2 * np.pi * t)[:, None, None, None]
        for j, u in enumerate((e1, e2)):
            E = pulse * u
            # In the transported (+z) frame these are radial and azimuthal textures.
            z = analyze(t, th, ph, E, 1.0)
            assert_allclose(z["gram"][1], np.eye(2) * 0.5, atol=1e-15)
            assert_allclose(z["concurrence"][1], 1.0, atol=1e-14)
            assert_allclose(z["schmidt_number"][1], 2.0, atol=1e-14)
            self.assertLess(z["radial_fraction"], 1e-29)
            # A direction-dependent frame change removes the apparent variation.
            zs = analyze(t, th, ph, E, 1.0, frame="spherical")
            self.assertLess(zs["concurrence"][1], 1e-14)
            assert_allclose(zs["gram"][1, j, j], 1.0, atol=1e-14)
            assert_allclose(zs["dW_df"][1], z["dW_df"][1], rtol=2e-15)

    def test_separable_elliptic_field(self):
        t = np.arange(100) / 100
        th, ph = np.linspace(0.0, 0.4, 7), np.linspace(-np.pi, np.pi, 25)
        a, b, _ = basis(th, ph)
        phase = 2 * np.pi * t[:, None, None, None]
        E = np.cos(phase) * a + 0.75 * np.sin(phase) * b
        z = analyze(t, th, ph, E, 1.0, fmin=1.0, fmax=1.0)
        self.assertLess(z["concurrence"][0], 1e-14)
        assert_allclose(z["S3"] / z["S0"], -0.96, atol=2e-15)
        assert_allclose(z["gram"][0, 0, 1], 0.48j, atol=1e-15)

    def test_zero_and_pure_longitudinal(self):
        E = np.zeros((8, 2, 2, 3))
        args = (np.arange(8), [0.0, 0.1], [0.0, 0.5], E, 1.0)
        z = analyze(*args)
        self.assertTrue(np.isnan(z["concurrence"]).all())
        self.assertFalse(z["valid"].any())
        self.assertTrue(np.isnan(z["radial_fraction"]))
        E[:, 0, :, 2] = 5.0
        z = analyze(*args)
        self.assertEqual(z["radial_fraction"], 1.0)
        self.assertEqual(z["dW_df"].sum(), 0.0)
        direction = basis(args[1], args[2])[2]
        E[:] = np.sin(np.arange(8))[:, None, None, None] * direction
        z = analyze(*args)
        self.assertFalse(z["valid"].any())
        self.assertTrue(np.isnan(z["concurrence"]).all())

    def test_reject_invalid(self):
        E = np.ones((8, 1, 1, 3))
        args = (np.arange(8), [0], [0], E, 1.0)
        for opts in (
            {"fmin": 0.1, "fmax": 0.101},
            {"frame": "bad"},
            {"window": "bad"},
            {"block": 0},
            {"floor": -1.0},
            {"fmin": -1},
        ):
            with self.assertRaises(ValueError):
                analyze(*args, **opts)
        with self.assertRaises(ValueError):
            analyze(np.arange(8) ** 2, *args[1:])
        E[0] = np.nan
        with self.assertRaises(ValueError):
            analyze(*args)


if __name__ == "__main__":
    unittest.main()
