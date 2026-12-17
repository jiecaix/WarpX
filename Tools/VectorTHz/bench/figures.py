"""Recreate the numerical and polarization figures from the saved data."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from vthz import analyze

root = Path("results")
dark = "#123654"
teal = "#008178"
warm = "#c56137"
blue = "#4168a2"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": dark,
        "axes.titlecolor": dark,
        "font.size": 10,
        "xtick.color": dark,
        "ytick.color": dark,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#a3b3bc",
        "text.color": dark,
        "axes.titlepad": 10,
    }
)


def convergence():
    data = json.loads((root / "bench.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.15), layout="constrained")
    rows = data["convergence"]["relative_l2"]
    x = [r["steps"] for r in rows]
    for k, c, title in [("upstream", warm, "Original"), ("patched", teal, "Midpoint")]:
        if k not in rows[0]:
            continue
        y = [r[k] for r in rows]
        a.loglog(x, y, "o-", c=c, lw=2, ms=5, label=title)
    a.set_xticks(x, labels=x, minor=False)
    a.set_xticks([], minor=True)
    a.set(xlabel="Source steps / cycle", ylabel="Relative L2 error")
    a.set_title("A   Off-axis field  |  128 fixed bins", loc="left")
    rows = data["sphere_energy"]["refinement"]
    x = np.array([r["bins"] for r in rows])
    y = np.array([r["relative_error"] for r in rows])
    b.loglog(x, y, "o-", lw=2, ms=5, c=blue, label="Integrated energy")
    b.loglog(
        x, 2 * y[0] * (x[0] / x) ** 2, "--", lw=1.2, c=warm, label=r"$\propto N^{-2}$"
    )
    b.set_xticks(x, labels=x, minor=False)
    b.set_xticks([], minor=True)
    b.set(xlabel="Observer bins / cycle", ylabel="Relative energy error")
    b.set_title("B   Full sphere  |  circular orbit", loc="left")
    b.set_ylim(2.0e-5, 9.0e-3)
    for ax in (a, b):
        ax.grid(color="#dfe8ee", alpha=0.85)
        ax.legend(frameon=False, fontsize=9)
    fig.savefig(root / "convergence.png", dpi=230)
    plt.close(fig)


def vector():
    with np.load(root / "demo.npz") as data:
        f = data["f_Hz"]
        k = int(np.argmin(abs(f - 1e12)))
        th, ph = data["theta_rad"], data["phi_rad"]
        A, B = data["A"][k], data["B"][k]
        s0 = data["S0"][k]
        fig, (a, b) = plt.subplots(
            1,
            2,
            figsize=(9, 3.6),
            layout="constrained",
            gridspec_kw={"width_ratios": [0.95, 1.3]},
        )
        a.set_aspect("equal")
        phase = np.exp(1j * np.linspace(0, 2 * np.pi, 101))
        for i in range(len(th)):
            x, y = np.degrees(th[i]) * np.cos(ph), np.degrees(th[i]) * np.sin(ph)
            curve = np.linspace(0, 2 * np.pi, 201)
            a.plot(
                np.degrees(th[i]) * np.cos(curve),
                np.degrees(th[i]) * np.sin(curve),
                lw=0.9,
                color="#dce3ec",
            )
            for j in range(len(ph) - 1):
                fac = 6.0 / np.sqrt(s0.max())
                a.plot(
                    x[j] + fac * (phase * A[i, j]).real,
                    y[j] + fac * (phase * B[i, j]).real,
                    color=teal,
                    lw=2.6,
                    solid_capstyle="round",
                )
                a.scatter(x[j], y[j], s=7, color=dark, zorder=3)
        a.set(
            xlabel=r"$\theta\cos\phi$  (deg)",
            ylabel=r"$\theta\sin\phi$  (deg)",
            xlim=(-54, 54),
            ylim=(-54, 54),
        )
        a.set_title("A   Polarization at 1 THz", loc="left")
        for idx, c, m in [(1, teal, "o"), (2, blue, "s"), (3, warm, "^")]:
            y = data[f"S{idx}"][k, 1] / s0[1]
            b.plot(np.degrees(ph), y, m, ms=5, c=c, label=f"$S_{idx}/S_0$", zorder=4)
            xx = np.linspace(0, 2 * np.pi, 361)
            b.plot(
                np.degrees(xx),
                [np.cos(2 * xx), np.sin(2 * xx), 0 * xx][idx - 1],
                c=c,
                lw=1.2,
            )
        b.set(
            xlabel="Azimuth (deg)",
            ylabel="Normalized Stokes",
            ylim=(-1.18, 1.18),
            xlim=(-5, 365),
        )
        b.set_xticks(np.arange(0, 361, 45))
        b.set_title("B   Stokes on the 30 deg ring", loc="left")
        b.grid(color="#dfe8ee", alpha=0.85)
        b.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22), frameon=False)
        fig.savefig(root / "radial.png", dpi=230)
        plt.close(fig)
        out = {}
        for frame in ("transport", "spherical"):
            d = analyze(
                data["t_s"],
                th,
                ph,
                data["E_V_per_m"],
                1.0,
                frame=frame,
                fmin=1e12,
                fmax=1e12,
            )
            out[frame] = {
                key: float(d[key][0])
                for key in ("concurrence", "schmidt_number", "dW_df")
            }
        (root / "frame_comparison.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    convergence()
    vector()
