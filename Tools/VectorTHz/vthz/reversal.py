"""Field parity under B reversal. Use only phase-locked, matched runs."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def compare(plus, minus):
    """Return Jones parity parts and Stokes contrasts on a common grid.

    Positive and negative runs must use a common physical phase reference,
    geometry, initial state and detector. Only file metadata can be checked.
    """
    keys = (
        "f_Hz",
        "theta_rad",
        "phi_rad",
        "radius_m",
        "frame",
        "window",
        "t0_s",
        "dt_s",
        "n_samples",
        "floor",
    )
    for key in keys:
        if not np.array_equal(plus[key], minus[key]):
            raise ValueError(f"unmatched {key}")
    out = {k: plus[k] for k in keys}

    def power(x, y):
        return abs(x) ** 2 + abs(y) ** 2

    for pol in ("A", "B"):
        p, m = plus[pol], minus[pol]
        if p.shape != m.shape:
            raise ValueError("Jones shape mismatch")
        out[pol + "_even"] = (p + m) / 2.0
        out[pol + "_odd"] = (p - m) / 2.0
    even = power(out["A_even"], out["B_even"])
    odd = power(out["A_odd"], out["B_odd"])
    total = even + odd
    use = plus["valid"] & minus["valid"]

    def fraction(top, bot):
        return np.divide(top, bot, out=np.full_like(bot, np.nan), where=use & (bot > 0))

    out.update(
        valid=use,
        odd_fraction=fraction(odd, total),
        intensity_contrast=fraction(plus["S0"] - minus["S0"], 2 * total),
    )
    for name in ("S1", "S2", "S3"):
        p, m = (fraction(z[name], z["S0"]) for z in (plus, minus))
        out["normalized_" + name + "_odd"] = (p - m) / 2
        out["normalized_" + name + "_even"] = (p + m) / 2
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plus", type=Path)
    p.add_argument("minus", type=Path)
    p.add_argument("-o", "--output", required=True, type=Path)
    a = p.parse_args()
    if a.output.suffix != ".npz" or a.output.resolve() in (
        a.plus.resolve(),
        a.minus.resolve(),
    ):
        p.error("provide a separate output .npz")
    with (
        np.load(a.plus, allow_pickle=False) as pos,
        np.load(a.minus, allow_pickle=False) as neg,
    ):
        np.savez_compressed(a.output, **compare(pos, neg))
