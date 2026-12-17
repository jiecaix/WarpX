"""Differential spectral phase and group delay against a matched reference."""

import numpy as np


def relative_delay(signal, reference):
    """Use only neighboring valid bins. Output delay of channel B relative to A.

    Use the total field including the incident field for transmission work.
    A and B need to be aligned with the desired polarization eigenchannels.
    The local phase variation between samples MUST be smaller than pi.
    """
    for k in ("f_Hz", "theta_rad", "phi_rad", "frame", "window", "dt_s", "n_samples"):
        if not np.array_equal(signal[k], reference[k]):
            raise ValueError(f"unmatched {k}")
    f = signal["f_Hz"]
    if len(f) < 3 or np.any(np.diff(f) <= 0):
        raise ValueError("requires at least three consecutive increasing frequencies")
    ok = signal["phase_valid"] & reference["phase_valid"]
    phase = signal["phase_rad"] - reference["phase_rad"]
    u = np.exp(1j * phase)
    d = np.angle(u[1:] * u[:-1].conj())
    adjacent = ok[1:] & ok[:-1]
    valid = np.zeros_like(ok)
    valid[1:-1] = (
        adjacent[1:]
        & adjacent[:-1]
        & (abs(d[1:]) < 0.95 * np.pi)
        & (abs(d[:-1]) < 0.95 * np.pi)
    )
    delay = np.full_like(phase, np.nan)
    # Adjacent principal increments handle isolated 2*pi wraps.
    delay[1:-1] = -(d[1:] + d[:-1]) / (2 * np.pi * (f[2:] - f[:-2])[:, None, None])
    delay[~valid] = np.nan
    return dict(
        f_Hz=f,
        theta_rad=signal["theta_rad"],
        phi_rad=signal["phi_rad"],
        frame=signal["frame"],
        retardance_rad=np.where(ok, np.angle(u), np.nan),
        delay_B_minus_A_s=delay,
        delay_valid=valid,
    )


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("signal", type=Path)
    p.add_argument("reference", type=Path)
    p.add_argument("-o", "--output", required=True, type=Path)
    args = p.parse_args()
    if args.output.suffix != ".npz" or args.output.resolve() in (
        args.signal.resolve(),
        args.reference.resolve(),
    ):
        p.error("provide a separate output .npz")
    with (
        np.load(args.signal, allow_pickle=False) as s,
        np.load(args.reference, allow_pickle=False) as r,
    ):
        np.savez_compressed(args.output, **relative_delay(s, r))
