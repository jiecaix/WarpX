#!/usr/bin/env python3
"""Check the field of a driven axial oscillator on a hemispherical screen."""

import json
from pathlib import Path

import numpy as np
from vthz import analyze, read_screen
from vthz.optics import EPS0, C

F0 = 1.0e12
DRIVE = 1.0e9
RADIUS = 1.0
Q = -1.602176634e-19
M = 9.1093837139e-31
SHAPE = (257, 7, 17)
PAD = 32


def equatorial_mean(edges):
    """Continuous solution integrated over each bin at theta = pi/2."""
    omega = 2 * np.pi * F0
    u = Q * DRIVE / (M * C * omega) * np.sin(omega * edges)
    beta = u / np.sqrt(1 + u**2)
    return Q / (4 * np.pi * EPS0 * C * RADIUS) * np.diff(beta) / np.diff(edges)


def check_screen(s):
    """Check the input grid, field sign and scale, polarization and aperture."""
    np.testing.assert_allclose(
        s.edges, np.linspace(0.5e-12, 4.5e-12, SHAPE[0]), rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(
        s.theta, np.linspace(0, np.pi / 2, SHAPE[1]), rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(
        s.phi, np.linspace(0, 2 * np.pi, SHAPE[2]), rtol=1e-12, atol=0
    )
    # Here e_theta = -e_z at the equator and the common delay is zero.
    ref = equatorial_mean(s.edges)
    err = np.abs(-s.E[:, -1, :, 2] - ref[:, None]) / np.max(np.abs(ref))
    if not err.max() < 1.0e-3:
        raise ValueError(
            f"Equatorial bin mean differs from the analytic field: {err.max()}"
        )

    args = (s.t, s.theta, s.phi, s.E, RADIUS)
    z = analyze(*args, fmax=5 * F0)
    sph = analyze(*args, frame="spherical", fmax=5 * F0)
    k = int(z["dW_df"].argmax())
    np.testing.assert_allclose(z["f_Hz"][k], F0, rtol=1e-12)
    np.testing.assert_allclose(z["solid_angle_sr"].sum(), 2 * np.pi, rtol=1e-12)
    if z["valid"][k, 0].any() or not z["valid"][k, 1:].all():
        raise ValueError("Expected a dark axis and valid off-axis polarization")
    stokes = np.stack([z[name][k, 1:] for name in ("S1", "S2", "S3")]) / z["S0"][k, 1:]
    expected = np.stack((np.cos(2 * s.phi), np.sin(2 * s.phi), np.zeros_like(s.phi)))
    residual = np.max(np.abs(stokes - expected[:, None, :]))
    if not residual < 1.0e-10:
        raise ValueError(f"Radial Stokes winding mismatch: {residual}")
    for spec, concurrence, schmidt in ((z, 1, 2), (sph, 0, 1)):
        np.testing.assert_allclose(
            [
                spec["concurrence"][k],
                spec["schmidt_number"][k],
                spec["radial_fraction"],
                spec["parseval_rel"],
            ],
            [concurrence, schmidt, 0, 0],
            rtol=0,
            atol=1e-10,
        )
    metrics = {
        "peak_THz": float(z["f_Hz"][k] / 1e12),
        "equator_max_error_over_peak": float(err.max()),
        "equator_edge_error_over_peak": float(err[[0, -1]].max()),
        "max_normalized_stokes_error": float(residual),
        "hemisphere_sr": float(z["solid_angle_sr"].sum()),
        "transport_C": float(z["concurrence"][k]),
        "transport_K": float(z["schmidt_number"][k]),
        "spherical_C": float(sph["concurrence"][k]),
        "spherical_K": float(sph["schmidt_number"][k]),
    }
    return metrics, z


def check_file(path):
    return check_screen(read_screen(path, shape=SHAPE))


def compare_windows(s, wide):
    """Match equal physical time bins before comparing the Cartesian fields."""
    for name in ("theta", "phi"):
        np.testing.assert_array_equal(getattr(s, name), getattr(wide, name))
    np.testing.assert_allclose(
        s.edges, wide.edges[PAD:-PAD], rtol=0, atol=1e-10 * np.diff(s.edges)[0]
    )
    difference = np.linalg.norm(s.E - wide.E[PAD:-PAD], axis=-1)
    peak = np.linalg.norm(s.E, axis=-1).max()
    if not peak > 0 or not difference.max() < 1e-10 * peak:
        raise ValueError(
            "Narrow screen does not match the corresponding wide-screen bins"
        )
    return {
        "nested_max_error_over_peak": float(difference.max() / peak),
        "nested_edge_error_over_peak": float(difference[[0, -1]].max() / peak),
    }


if __name__ == "__main__":
    metrics, _ = check_file(Path("diags/reducedfiles/rad.txt"))
    print(json.dumps(metrics, indent=2, allow_nan=False))
