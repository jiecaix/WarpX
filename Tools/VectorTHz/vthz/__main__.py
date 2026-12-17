"""Command-line entry point. See README.md for working examples."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import __version__, analyze, read_screen


def _scalar(x):
    return float(x) if np.isfinite(x) else None


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Coherent WarpX far-field screen to vector spectra (SI)"
    )
    p.add_argument("path", type=Path, help="nine-column rad.txt")
    p.add_argument("-o", "--output", type=Path, required=True, help="destination .npz")
    p.add_argument(
        "--radius",
        type=float,
        required=True,
        help="rad.radius in metres (absent from text file)",
    )
    p.add_argument(
        "--mode",
        choices=("single", "increments", "cumulative"),
        default="single",
        help="single frame, sum reset frames, or use last cumulative frame",
    )
    p.add_argument(
        "--shape",
        nargs=3,
        type=int,
        metavar=("NT", "NTH", "NPH"),
        help="writer dimensions incl. last edge",
    )
    p.add_argument("--frame", choices=("transport", "spherical"), default="transport")
    p.add_argument("--window", choices=("rect", "hann"), default="rect")
    p.add_argument("--band-thz", nargs=2, type=float, metavar=("LO", "HI"))
    p.add_argument("--floor", type=float, default=1e-12, help="relative S0 threshold")
    p.add_argument("--block", type=int, default=128, help="directions per FFT block")
    p.add_argument(
        "--keep-time", action="store_true", help="include time samples and real E"
    )
    args = p.parse_args(argv)
    if args.output.suffix != ".npz" or args.output.resolve() == args.path.resolve():
        p.error("provide a separate .npz output")
    r = read_screen(args.path, mode=args.mode, shape=args.shape)
    low, high = (0.0, None) if args.band_thz is None else np.array(args.band_thz) * 1e12
    d = analyze(
        r.t,
        r.theta,
        r.phi,
        r.E,
        args.radius,
        frame=args.frame,
        window=args.window,
        fmin=low,
        fmax=high,
        block=args.block,
        floor=args.floor,
    )
    d.update(
        version=np.asarray(__version__),
        source_file=np.asarray(args.path.name),
        source_steps=np.asarray(r.steps),
        sim_times_s=np.asarray(r.sim_times),
        output_mode=np.asarray(args.mode),
        time_edges_s=r.edges,
    )
    if args.keep_time:
        d.update(t_s=r.t, E_V_per_m=r.E)
    norm = np.linalg.norm(r.E, axis=-1)
    peak = norm.max()
    edge = float(max(norm[0].max(), norm[-1].max()) / peak) if peak else np.nan
    d.update(edge_peak_ratio=np.array(edge))
    args.output.parent.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(args.output, **d)
    warnings = []
    if not peak:
        warnings.append(
            "Zero field. Check diagnostic species, full push and time window."
        )
    if edge > 0.01:
        warnings.append(
            "Non-negligible field at screen edges. Check truncation or periodicity."
        )
    if not np.isfinite(d["solid_angle_sr"]).all():
        warnings.append(
            "Slice or unsupported aperture. No inferred solid angle, energy integral or modal score."
        )
    if d["radial_fraction"] > 1e-6:
        warnings.append(
            "Non-negligible longitudinal component. Verify far-field geometry."
        )
    if args.window != "rect":
        warnings.append("Time and frequency energies refer to the tapered field only.")
    if high is not None and high > 0.5 / d["dt_s"] * (1 + 1e-9):
        warnings.append("Requested band exceeds Nyquist. Only available bins saved.")
    info = dict(
        file=str(args.output),
        writer_shape=[len(r.edges), len(r.theta), len(r.phi)],
        frames=len(r.steps),
        df_THz=float(d["df_Hz"] / 1e12),
        nyquist_THz=float(0.5 / d["dt_s"] / 1e12),
        bins=len(d["f_Hz"]),
        peak_sample_V_per_m=float(peak),
        parseval_rel=float(d["parseval_rel"]),
        edge_peak_ratio=_scalar(edge),
        radial_fraction=_scalar(d["radial_fraction"]),
        aperture_band_J=_scalar(d["df_Hz"] * d["dW_df"].sum()),
        warnings=warnings,
    )
    print(json.dumps(info, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
