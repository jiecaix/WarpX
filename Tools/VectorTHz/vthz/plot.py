"""Quick review of a spectral map. Plot measured angular samples without interpolation."""

import argparse
from pathlib import Path

import numpy as np


def draw(d, thz, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    f = d["f_Hz"] / 1.0e12
    if not np.isfinite(thz) or abs(f - thz).min() > 0.500001 * d["df_Hz"] / 1.0e12:
        raise ValueError("target frequency outside saved band")
    k = int(abs(f - thz).argmin())
    theta, phi = np.rad2deg(d["theta_rad"]), np.rad2deg(d["phi_rad"])
    s = d["S0"][k]
    mask = d["valid"][k]
    if not mask.any():
        raise ValueError("no valid polarization samples at the requested frequency")
    fig, axs = plt.subplots(2, 2, figsize=(10.8, 6.8), layout="constrained")
    ink = "#17314e"
    fig.suptitle(
        f"{f[k]:.5g} THz   /   {d['frame']} frame   /   {d['window']} window",
        color=ink,
        fontsize=15,
        fontweight="bold",
    )
    ax = axs[0, 0]
    if np.isfinite(d["dW_df"]).all():
        y = d["dW_df"]
        label = "Aperture energy density (J/Hz)"
    else:
        i, j = np.unravel_index(np.argmax(s), s.shape)
        y = d["dW_df_dOmega"][:, i, j]
        label = f"J/(Hz sr) at ({theta[i]:.2f} deg, {phi[j]:.2f} deg)"
    ax.plot(f, y, ".-", color="#097972")
    ax.axvline(f[k], color="#d36436", lw=1)
    ax.set(xlabel="Frequency (THz)", ylabel=label)
    ax.grid(alpha=0.2)
    m = np.meshgrid(phi, theta)
    dot_size = min(125, max(5, 33000 / s.size))
    for ax, z, title, limit, cmap in (
        (axs[0, 1], d["dW_df_dOmega"][k], "Energy per Hz and sr", {}, "viridis"),
        (
            axs[1, 0],
            np.divide(d["S3"][k], s, where=mask, out=np.full_like(s, np.nan)),
            r"$S_3 / S_0$",
            dict(vmin=-1, vmax=1),
            "RdBu_r",
        ),
        (
            axs[1, 1],
            d["phase_rad"][k],
            r"$\arg B-\arg A$  (rad)",
            dict(vmin=-np.pi, vmax=np.pi),
            "twilight",
        ),
    ):
        if np.any(np.isfinite(z)):
            im = ax.scatter(
                *m,
                c=z,
                s=dot_size,
                marker="s",
                edgecolors="#99aab8",
                linewidths=0.5,
                cmap=cmap,
                **limit,
            )
            fig.colorbar(im, ax=ax, shrink=0.83)
        else:
            ax.text(0.5, 0.5, "Undefined", ha="center", transform=ax.transAxes)
        ax.set(xlabel="Azimuth (deg)", ylabel="Polar angle (deg)")
        ax.set_title(title, color=ink)
        ax.margins(0.06)
    for ax in axs.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(colors=ink)
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("--thz", type=float, required=True)
    p.add_argument("-o", "--output", type=Path, required=True)
    args = p.parse_args()
    with np.load(args.data, allow_pickle=False) as data:
        draw(data, args.thz, args.output)
