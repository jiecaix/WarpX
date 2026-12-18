"""Negative controls for the radial example, independent of a WarpX build."""

import unittest
from dataclasses import replace

import numpy as np
from analysis_radial import PAD, SHAPE, check_screen, compare_windows, equatorial_mean
from vthz.io import Screen
from vthz.optics import basis


class TestRadial(unittest.TestCase):
    def setUp(self):
        # Synthetic meridional field with the exact equatorial waveform.
        # Only WarpX supplies the actual angle-dependent retardation in CTest.
        nt, nh, np_ = SHAPE
        edges = np.linspace(0, 5e-12, nt + 2 * PAD)
        t = (edges[1:] + edges[:-1]) / 2
        theta = np.linspace(0, np.pi / 2, nh)
        phi = np.linspace(0, 2 * np.pi, np_)
        et, _, _ = basis(theta, phi, frame="spherical")
        field = equatorial_mean(edges)[:, None, None, None] * (
            np.sin(theta)[:, None, None] * et
        )
        self.wide = Screen(
            t, theta, phi, field, edges, (640,), (641 * 7.8125e-15,), "single"
        )
        self.narrow = replace(
            self.wide, t=t[PAD:-PAD], E=field[PAD:-PAD].copy(), edges=edges[PAD:-PAD]
        )

    def test_lost_boundary(self):
        self.assertEqual(
            compare_windows(self.narrow, self.wide)["nested_max_error_over_peak"], 0.0
        )
        for idx in (0, -1):
            with self.subTest(idx=idx):
                field = self.narrow.E.copy()
                field[idx] *= 0.75
                changed = replace(self.narrow, E=field)
                with self.assertRaises(ValueError):
                    compare_windows(changed, self.wide)
                with self.assertRaises(ValueError):
                    check_screen(changed)

    def test_time_mismatch(self):
        shifted = replace(self.wide, edges=self.wide.edges + 1e-15)
        with self.assertRaises(AssertionError):
            compare_windows(self.narrow, shifted)

    def test_wrong_orientation(self):
        check_screen(self.narrow)
        # Leave the equator intact and misorient a single off-axis ring.
        field = self.narrow.E.copy()
        field[:, 2, :, 0] *= -1
        with self.assertRaisesRegex(ValueError, "Stokes winding"):
            check_screen(replace(self.narrow, E=field))
