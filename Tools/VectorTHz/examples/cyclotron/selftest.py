"""CPU replay with a Python magnetic pusher. Does not execute WarpX or MPI."""

from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from bench.cpu import screen

from .check import B0, DT, E_CHARGE, M_E, C, N, T, U, run


def boris(u, dt, sign):
    """Magnetic Boris rotation in normalized momentum units; q = -e."""
    gamma = np.sqrt(1.0 + u @ u)
    t = -E_CHARGE * dt * sign * B0 / (2 * M_E * gamma)
    s = 2 * t / (1 + t * t)
    x, y, z = u
    x_prime, y_prime = x + y * t, y - x * t
    return np.array([x + y_prime * s, y - x_prime * s, z])


def replay(sign):
    state = np.zeros((N + 2, 7))
    state[:, 0] = np.arange(N + 2) * DT
    state[0, 4:] = boris(np.array([U, 0.0, 0.0]), -DT / 2, sign)
    for k in range(N + 1):
        u = boris(state[k, 4:], DT, sign)
        state[k + 1, 4:] = u
        state[k + 1, 1:4] = state[k, 1:4] + C * DT * u / np.sqrt(1 + u @ u)
    return screen(state, N, (0.0, T), leapfrog=True)[:, 0, 0, :]


def write_synthetic(path, fields):
    rows = np.zeros((N + 1, 9))
    rows[:, 0] = N
    rows[:, 1] = DT * (N + 1)
    rows[:, 2] = np.arange(N + 1)
    rows[:, 3] = rows[:, 2] * DT
    rows[:-1, 6:] = fields
    np.savetxt(
        path,
        rows,
        fmt=["%d", "%.17e", "%d"] + ["%.17e"] * 6,
        header="SYNTHETIC: Python magnetic pusher + CPU radiation header",
    )


def selftest():
    with TemporaryDirectory(prefix="cyclotron-") as root:
        a, b = Path(root) / "plus.txt", Path(root) / "minus.txt"
        x = replay(+1)
        write_synthetic(a, x)
        write_synthetic(b, replay(-1))
        report = run(a, b)
        # A bad sign, clipped-edge loss, a global lag or a weight error must fail.
        bad_edge = x.copy()
        bad_edge[[0, -1]] *= 0.5
        for bad in (bad_edge, x * [1.0, -1.0, 1.0], np.roll(x, 1, axis=0), 2 * x):
            write_synthetic(a, bad)
            try:
                run(a, b)
            except ValueError as exc:
                if "discrete_waveform" not in str(exc):
                    raise
            else:
                raise AssertionError("Malformed signal was accepted")
    return {
        "source": "synthetic Boris + patched CPU header, not a WarpX simulation",
        "negative_controls_rejected": 4,
        **report,
    }


if __name__ == "__main__":
    print(json.dumps(selftest(), indent=2, allow_nan=False))
