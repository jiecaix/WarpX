import unittest

import numpy as np
from examples.cyclotron.check import DT, N
from examples.cyclotron.selftest import replay
from vthz.optics import analyze
from vthz.reversal import compare


class MagneticReversal(unittest.TestCase):
    def test_boris(self):
        t = (0.5 + np.arange(N)) * DT
        z = [analyze(t, [0], [0], replay(s)[:, None, None, :], 1.0) for s in (1, -1)]
        r = compare(*z)
        self.assertLess(r["normalized_S3_odd"][4, 0, 0], -0.99999)
        self.assertAlmostEqual(r["normalized_S3_even"][4, 0, 0], 0.0)
        self.assertAlmostEqual(r["odd_fraction"][4, 0, 0], 0.5, delta=1.0e-4)
        self.assertTrue(np.all(r["A_odd"] == 0))
        self.assertTrue(np.all(r["B_even"] == 0))
        self.assertTrue(np.isnan(r["odd_fraction"][0]).all())
        for k in ("A", "B"):
            np.testing.assert_allclose(r[k + "_even"] + r[k + "_odd"], z[0][k])
            np.testing.assert_allclose(r[k + "_even"] - r[k + "_odd"], z[1][k])
        z[0]["radius_m"] = np.array(2.0)
        with self.assertRaises(ValueError):
            compare(*z)

    def test_common_mode(self):
        n = 120
        E = np.zeros((n, 1, 1, 3))
        E[:, 0, 0, 0] = np.cos(np.arange(n) * 2 * np.pi / n)
        u = analyze(np.arange(n), [0], [0], E, 1.0)
        v = analyze(np.arange(n), [0], [0], 0.5 * E, 1.0)
        self.assertAlmostEqual(compare(u, u)["odd_fraction"][1, 0, 0], 0.0)
        r = compare(u, v)
        self.assertAlmostEqual(r["odd_fraction"][1, 0, 0], 0.1)
        self.assertAlmostEqual(r["intensity_contrast"][1, 0, 0], 0.6)
