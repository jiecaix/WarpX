#!/usr/bin/env python3
"""Compare complete time-domain radiation outputs from text and PICMI inputs."""

import argparse
from pathlib import Path

import numpy as np


def read_output(directory):
    path = directory / "diags/reducedfiles/rad.txt"
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 9 or not np.isfinite(data).all():
        raise ValueError(f"Expected nine finite columns in {path}")

    # Include the initial snapshot when present, plus every terminal plane.
    steps, indices, theta, phi = (np.unique(data[:, j]) for j in (0, 2, 4, 5))
    shape = (steps.size, indices.size, theta.size, phi.size)
    if len(data) != np.prod(shape) or indices.size < 2:
        raise ValueError(f"Incomplete or repeated screen in {path}")
    field = data[:, 6:].reshape(*shape, 3)
    if np.any(field[:, -1] != 0):
        raise ValueError(f"Nonzero terminal plane in {path}")
    if steps[0] == -1 and np.any(field[0] != 0):
        raise ValueError(f"Nonzero radiation before the first push in {path}")
    if not np.any(field):
        raise ValueError(f"Empty radiation signal in {path}")
    return data


def compare(reference, picmi, single=False):
    expected = read_output(reference)
    actual = read_output(picmi)
    # Step, simulation time, edge index, observer time and both angles must
    # agree exactly, in writer order. Compare signed fields before any FFT.
    np.testing.assert_array_equal(actual[:, :6], expected[:, :6])
    peak = np.max(np.abs(expected[:, 6:]))
    error = np.abs(actual[:, 6:] - expected[:, 6:])
    print(f"{len(expected)} rows, max |delta E| = {error.max():.6e} V/m")
    print(f"max |delta E| / peak = {error.max() / peak:.6e}")
    # Scale by the peak to avoid dividing by dark directions or zero crossings.
    tolerance = 1.0e-5 if single else 1.0e-12
    np.testing.assert_allclose(
        actual[:, 6:], expected[:, 6:], rtol=0, atol=tolerance * peak
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--single", action="store_true", help="single or mixed precision"
    )
    args = parser.parse_args()
    run = Path.cwd()
    case, suffix, rest = run.name.rpartition("_picmi")
    if not suffix or rest:
        parser.error("run from a PICMI test output directory ending in _picmi")
    compare(run.with_name(case), run, args.single)
