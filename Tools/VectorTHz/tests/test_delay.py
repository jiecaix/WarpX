import unittest

import numpy as np
from vthz.delay import relative_delay
from vthz.optics import analyze


class GroupDelay(unittest.TestCase):
    def test_shifted_broadband_pulse(self):
        dt = 2.0e-15
        t = dt * (np.arange(1024) - 512)
        E = np.zeros((len(t), 1, 1, 3))
        x = np.exp(-0.5 * (t / 22e-15) ** 2)
        E[:, 0, 0, 0] = x
        E[:, 0, 0, 1] = 0.7 * x
        ref = analyze(t, [0], [0], E, 1.0)
        E[:, 0, 0, 1] = np.roll(E[:, 0, 0, 1], 75)
        s = analyze(t, [0], [0], E, 1.0)
        r = relative_delay(s, ref)
        # Compares through multiple phase wraps and excludes the dark tail.
        np.testing.assert_allclose(
            r["delay_B_minus_A_s"][2:36], 150.0e-15, atol=1.0e-25, rtol=1.0e-10
        )
        self.assertFalse(r["delay_valid"][0, 0, 0])
        s["phase_valid"][5, 0, 0] = False
        r = relative_delay(s, ref)
        self.assertTrue(np.isnan(r["delay_B_minus_A_s"][4:7]).all())
        self.assertTrue(r["delay_valid"][7, 0, 0])
        s["f_Hz"] = s["f_Hz"] * 2
        with self.assertRaises(ValueError):
            relative_delay(s, ref)
