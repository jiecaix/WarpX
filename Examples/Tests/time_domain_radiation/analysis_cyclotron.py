#!/usr/bin/env python3
"""Check axial single-electron radiation against the discrete Boris trajectory."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from vthz.optics import analyze

E_CHARGE = 1.602176634e-19
M_E = 9.1093837139e-31
C = 299792458.0
EPS0 = 8.8541878188e-12
R = 1.0
U = 0.1
B0 = 35.902042585837
GAMMA = np.sqrt(1.0 + U**2)
OMEGA = E_CHARGE * B0 / (GAMMA * M_E)
F0 = OMEGA / (2 * np.pi)
E0 = E_CHARGE * (U / GAMMA) * OMEGA / (4 * np.pi * EPS0 * C * R)
DT = 3.90625e-15
N = 1024
T = DT * N


def reference(sign):
    """Closed-form discrete Boris prediction and continuum bin means, no FFT."""
    k = np.arange(N, dtype=float)
    alpha = 2 * np.arctan(OMEGA * DT / 2)
    half = 2 * np.arctan(OMEGA * DT / 4)
    phase = (k + 1) * alpha - half
    boris = E0 * np.sin(alpha) / (OMEGA * DT)
    exact = E0 * np.sinc(OMEGA * DT / (2 * np.pi))

    def vector(angle):
        return np.column_stack((-np.sin(angle), sign * np.cos(angle), np.zeros(N)))

    return boris * vector(phase), exact * vector((k + 0.5) * OMEGA * DT)


def check(screen, sign):
    if sign not in (-1, 1):
        raise ValueError("Expected sign +1 or -1")
    if (
        screen.E.shape != (N, 1, 1, 3)
        or not np.array_equal(screen.theta, [0.0])
        or not np.array_equal(screen.phi, [0.0])
        or not np.allclose(
            screen.t, DT * (np.arange(N) + 0.5), rtol=0.0, atol=1.0e-9 * DT
        )
    ):
        raise ValueError("Expected +z, phi=0 and 1024 bins spanning [0,4 ps]")
    fields = screen.E[:, 0, 0]
    boris, continuum = reference(sign)
    delta = np.linalg.norm(fields - boris, axis=1) / E0
    result = analyze(screen.t, screen.theta, screen.phi, screen.E, R)
    k = int(np.argmax(result["S0"][:, 0, 0]))

    def at(name):
        return result[name][k, 0, 0]

    if not at("S0") > 0:
        raise ValueError("No spectral signal")
    a, b = at("A"), at("B")
    f = result["f_Hz"][k]
    s1, s2, s3 = [at(s) / at("S0") for s in ("S1", "S2", "S3")]
    # Independent frequency observable, not limited by nearest FFT bin.
    phase = np.unwrap(np.angle(fields[:, 1] * sign - 1j * fields[:, 0]))
    slope_hz = (phase[-1] - phase[0]) / (2 * np.pi * (N - 1) * DT)
    boris_hz = np.arctan(OMEGA * DT / 2) / (np.pi * DT)
    metrics = dict(
        Bz_T=sign * B0,
        E0_target_V_m=E0,
        E_mean_norm_V_m=np.linalg.norm(fields, axis=1).mean(),
        max_error_over_E0=np.max(delta),
        edge_error_over_E0=np.max(delta[[0, -1]]),
        continuum_rms_over_E0=np.sqrt(
            np.mean(np.sum((fields - continuum) ** 2, axis=1))
        )
        / E0,
        f_target_Hz=F0,
        f_peak_Hz=f,
        f_Boris_Hz=boris_hz,
        f_phase_Hz=slope_hz,
        phase_A_rad=np.angle(a),
        phase_B_minus_A_rad=at("phase_rad"),
        S1_S0=s1,
        S2_S0=s2,
        S3_S0=s3,
        dW_dOmega_J_sr=float(result["dW_dOmega_time"][0, 0]),
    )
    # Conservative tolerances for fixed-step FP64, one particle, no grid force.
    tests = dict(
        discrete_waveform=metrics["max_error_over_E0"] < 2e-7,
        continuum=metrics["continuum_rms_over_E0"] < 1.5e-3,
        peak_bin=abs(f / F0 - 1) < 1e-10,
        phase_slope=abs(slope_hz / boris_hz - 1) < 1e-7,
        amplitude=abs(metrics["E_mean_norm_V_m"] / E0 - 1) < 3e-4,
        absolute_phase=abs(np.angle(a / 1j)) < 1.5e-3,
        relative_phase=abs(np.angle(np.conj(a) * b / (1j * (-sign)))) < 3e-4,
        circular=max(abs(s1), abs(s2), abs(s3 + sign)) < 3e-4,
        energy=abs(metrics["dW_dOmega_J_sr"] / (EPS0 * C * R**2 * E0**2 * T) - 1)
        < 6e-4,
    )
    failed = [name for name, ok in tests.items() if not ok]
    if failed:
        raise ValueError(f"Failed {failed}: {metrics}")
    return {name: float(value) for name, value in metrics.items()}


def check_file(path, sign):
    """Check the one final frame produced by the matching CTest input."""
    from vthz.io import read_screen

    screen = read_screen(path, mode="single", shape=(N + 1, 1, 1))
    if screen.steps[-1] != N or abs(screen.sim_times[-1] - (N + 1) * DT) > DT * 1e-8:
        raise ValueError("Expected final step column 1024 and sim_time = 1025 * dt")
    return check(screen, sign)


def run(plus: Path, minus: Path):
    return {"plus": check_file(plus, 1), "minus": check_file(minus, -1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("polarity", choices=("minus", "plus"), help="sign of Bz")
    args = parser.parse_args()
    sign = 1 if args.polarity == "plus" else -1
    metrics = check_file(Path("diags/reducedfiles/rad.txt"), sign)
    print(json.dumps(metrics, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
