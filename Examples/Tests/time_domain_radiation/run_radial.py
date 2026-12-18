"""Measure a radially polarized THz field and compare two nested time windows."""

import argparse
import json
from pathlib import Path

import numpy as np
from analysis_radial import PAD, SHAPE, check_screen, compare_windows, equatorial_mean
from run_common import run_warpx
from vthz import read_screen

INPUT = Path(__file__).with_name("inputs_test_3d_time_domain_radiation_radial")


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
