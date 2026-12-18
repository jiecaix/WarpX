import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import numpy as np
from vthz.__main__ import main
from vthz.io import read_screen
from vthz.optics import analyze


def frame(step=12, scale=1.0):
    rows = []
    for i in range(5):
        for th in (0.0, 0.3):
            for ph in (-0.1, 0.3, 0.7):
                rows.append(
                    [
                        step,
                        step * 1e-15,
                        i,
                        (i - 2) * 1e-13,
                        th,
                        ph,
                        scale * [1.0, 0.0, -1.0, 0.0, 0.0][i],
                        0.0,
                        0.0,
                    ]
                )
    return np.asarray(rows)


class TestWriter(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.p = Path(d.name) / "rad.txt"

    def save(self, table, sep=" "):
        np.savetxt(
            self.p,
            table,
            header="step time index radiation_time th ph Ex Ey Ez",
            delimiter=sep,
        )

    def test_bin_centers_and_cli(self):
        self.save(frame(), ",")
        d = read_screen(self.p, shape=(5, 2, 3), chunk_rows=2)
        np.testing.assert_allclose(
            d.t, np.array([-1.5, -0.5, 0.5, 1.5]) * 1e-13, atol=1e-28
        )
        self.assertEqual(d.E.shape, (4, 2, 3, 3))
        out = self.p.with_suffix(".npz")
        with contextlib.redirect_stdout(io.StringIO()):
            main(
                [
                    str(self.p),
                    "--radius",
                    "1",
                    "-o",
                    str(out),
                    "--keep-time",
                    "--shape",
                    "5",
                    "2",
                    "3",
                ]
            )
        with np.load(out, allow_pickle=False) as r:
            np.testing.assert_allclose(r["E_V_per_m"], d.E)
            self.assertAlmostEqual(r["df_Hz"] / 1e12, 2.5)
            self.assertLess(r["parseval_rel"], 2.0e-15)
            self.assertAlmostEqual(abs(r["A"][1, 0, 0]) / 1e-13, 2.0)

    def test_mode_and_interference(self):
        self.save(np.vstack([frame(), frame(13, -1)]))
        with self.assertRaises(ValueError):
            read_screen(self.p)
        for n in (1, 4, 13, 30, 100):
            d = read_screen(self.p, mode="increments", chunk_rows=n)
            self.assertTrue(np.all(d.E == 0.0))
            self.assertEqual(d.steps, (12, 13))
            d = read_screen(self.p, mode="cumulative", chunk_rows=n)
            self.assertEqual(d.E[0, 0, 0, 0], -1.0)

    def test_initial_step(self):
        init = frame(-1, 0.0)
        init[:, 1] = 0.0
        self.save(np.vstack([init, frame()]))
        d = read_screen(self.p, mode="cumulative")
        self.assertEqual(d.steps, (-1, 12))
        self.assertEqual(d.E[0, 0, 0, 0], 1.0)

    def test_invalid(self):
        a = frame()
        for i, j, value in [
            (0, 1, 0.0),
            (3, 2, -1),
            (2, 3, 0.1),
            (1, 4, 0.3),
            (2, 5, 0.3),
            (0, 6, np.inf),
            (-1, 7, 1e-12),
            (0, 2, 0.1),
        ]:
            b = a.copy()
            b[i, j] = value
            self.save(b)
            with self.assertRaises(ValueError):
                read_screen(self.p, chunk_rows=3)
        for table in (
            a[1:],
            a[:-1],
            a[:-6],
            a[:, 1:],
            np.vstack([a, a]),
            np.vstack([a, frame(3)]),
        ):
            self.save(table)
            with self.assertRaises(ValueError):
                read_screen(self.p, mode="increments", shape=(5, 2, 3))

    def test_bad_or_changed_grid(self):
        a = frame()
        b = frame(13)
        b[:, 4] += 1.0e-8
        self.save(np.vstack((a, b)))
        with self.assertRaises(ValueError):
            read_screen(self.p, mode="cumulative", chunk_rows=12)
        a[a[:, 2] == 1, 3] += 1.0e-14
        self.save(a)
        with self.assertRaises(ValueError):
            read_screen(self.p)

    def test_cpp_to_npz(self):
        from bench.run import radial

        radial(self.p)
        d = read_screen(self.p, shape=(257, 3, 9), chunk_rows=1000)
        r = analyze(d.t, d.theta, d.phi, d.E, 1.0, fmin=1e12, fmax=1e12)
        self.assertAlmostEqual(r["concurrence"][0], 1.0)
        self.assertAlmostEqual(r["schmidt_number"][0], 2.0)
        self.assertLess(r["parseval_rel"], 2e-14)
        rs = analyze(
            d.t, d.theta, d.phi, d.E, 1.0, frame="spherical", fmin=1e12, fmax=1e12
        )
        self.assertLess(rs["concurrence"][0], 1e-8)
        np.testing.assert_allclose(rs["dW_df"], r["dW_df"], rtol=1e-13)
        np.testing.assert_allclose(
            r["S1"][0, 1] / r["S0"][0, 1], np.cos(2 * d.phi), atol=1e-12
        )
        np.testing.assert_allclose(
            r["S2"][0, 1] / r["S0"][0, 1], np.sin(2 * d.phi), atol=1e-12
        )


if __name__ == "__main__":
    unittest.main()
