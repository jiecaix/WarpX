"""Measure a radially polarized THz field and compare two nested time windows."""

import argparse
import json
from pathlib import Path

import numpy as np
from vthz import analyze, read_screen
from vthz.optics import EPS0, C

from ._warpx import run_warpx

INPUT = (
    Path(__file__).resolve().parents[3]
    / "Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_radial"
)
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


def plot(s, z, path):
    """Plot measured linear polarization axes, Stokes winding and edge bins."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    k = int(z["dW_df"].argmax())
    fig = plt.figure(figsize=(11, 5.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=(1.08, 1))
    ax = direction_plot = fig.add_subplot(grid[:, 0])
    # The final azimuth coincides with the first. Do not draw it twice.
    th, ph = np.meshgrid(np.rad2deg(s.theta), s.phi[:-1], indexing="ij")
    points = np.stack((th * np.cos(ph), th * np.sin(ph)), axis=-1)
    psi = z["psi_rad"][k, :, :-1]
    vec = 5 * np.stack((np.cos(psi), np.sin(psi)), axis=-1)
    mask = z["psi_valid"][k, :, :-1]
    lines = np.stack((points - vec, points + vec), axis=-2)[mask]
    power = z["S0"][k, :, :-1][mask]
    sticks = LineCollection(lines, linewidths=2.6, capstyle="round", cmap="viridis_r")
    sticks.set_array(power / power.max())
    sticks.set_clim(0, 1)
    for angle in (30, 60, 90):
        ax.add_patch(plt.Circle((0, 0), angle, color="#dee5ef", fill=False))
    ax.add_collection(sticks)
    ax.set(
        aspect="equal",
        xlim=(-100, 100),
        ylim=(-100, 100),
        xlabel=r"$\theta\cos\phi$ (deg)",
        ylabel=r"$\theta\sin\phi$ (deg)",
        title="Polarization axes at 1 THz",
    )
    fig.colorbar(
        sticks,
        ax=ax,
        orientation="horizontal",
        shrink=0.72,
        label=r"$S_0$ / peak $S_0$",
    )
    ax = stokes_plot = fig.add_subplot(grid[0, 1])
    for name, color in zip(("S1", "S2", "S3"), ("#10617b", "#c35d12", "#646698")):
        ax.plot(
            np.rad2deg(s.phi),
            z[name][k, -1] / z["S0"][k, -1],
            "o-",
            ms=3.5,
            color=color,
            label=name + "/S0",
        )
    ax.set(
        title="Equatorial Stokes parameters",
        xlabel="Azimuth (deg)",
        xticks=np.arange(0, 361, 90),
    )
    ax.legend(ncol=3, fontsize=9, loc="upper center", frameon=False)
    ax.set_ylim(-1.2, 1.55)
    ax = fig.add_subplot(grid[1, 1])
    ax.plot(
        s.t * 1e12,
        equatorial_mean(s.edges) * 1e6,
        color="#10617b",
        label="Analytic bin means",
    )
    ax.plot(
        s.t[::5] * 1e12,
        -s.E[::5, -1, 0, 2] * 1e6,
        "o",
        mfc="white",
        ms=4,
        color="#c35d12",
        label="WarpX (every fifth bin)",
    )
    ax.set(
        title="Equatorial waveform",
        xlabel="Screen time (ps)",
        ylabel=r"$E_\theta$ ($\mu$V/m)",
        ylim=(-3.5, 4.85),
    )
    ax.legend(ncol=2, fontsize=8, frameon=False)
    for axis in (direction_plot, stokes_plot, ax):
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def run(executable, output):
    exe = Path(executable).resolve(strict=True)
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    deck = INPUT.read_text(encoding="utf-8")
    raw = run_warpx(exe, deck, out / "narrow", 1)
    s = read_screen(raw, shape=SHAPE)
    metrics, z = check_screen(s)
    # Reuse the same drive and particle steps. Add 32 bins on each side.
    wide_deck = deck.replace("rad.time_min = 0.5e-12", "rad.time_min = 0")
    wide_deck = wide_deck.replace("rad.time_max = 4.5e-12", "rad.time_max = 5e-12")
    wide_deck = wide_deck.replace("rad.n_time = 257", "rad.n_time = 321")
    raw = run_warpx(exe, wide_deck, out / "wide", 1)
    wide = read_screen(raw, shape=(SHAPE[0] + 2 * PAD, *SHAPE[1:]))
    metrics.update(compare_windows(s, wide))
    np.savez_compressed(out / "radial.npz", **z)
    plot(s, z, out / "radial.png")
    report = json.dumps(metrics, indent=2, allow_nan=False)
    (out / "validation.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path, help="a new output directory")
    options = parser.parse_args()
    run(options.executable, options.output)
