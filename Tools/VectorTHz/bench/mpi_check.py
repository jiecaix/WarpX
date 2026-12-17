"""Run with mpiexec -n 2 python -m bench.mpi_check. No WarpX executable."""

import json
import platform

import numpy as np
from mpi4py import MPI

from .cpu import C, E, library
from .run import T, trajectory


def main():
    comm = MPI.COMM_WORLD
    r, n = comm.rank, comm.size
    th = np.array([0.0, 0.1, 0.47])
    ph = np.linspace(0.0, 2 * np.pi, 5)
    bins = 192

    def partial(ids):
        field = np.zeros((3, bins + 1, len(th), len(ph)))
        for j in ids:
            state = np.ascontiguousarray(
                trajectory(768, 0.5, cycles=3, z0=C * T * j / 8)
            )
            library().track(
                field,
                bins + 1,
                0.0,
                T,
                1.0,
                1,
                np.sin(th),
                np.cos(th),
                len(th),
                np.sin(ph),
                np.cos(ph),
                len(ph),
                state,
                len(state),
                -E,
                0,
            )
        return field

    # Eight uniformly phased equal charges cancel on axis, not off-axis.
    local = partial(range(r, 8, n))
    full = np.empty_like(local)
    comm.Allreduce(local, full, op=MPI.SUM)
    ref = partial(range(8))
    single = partial([0])
    dt = T / bins
    err = np.max(abs((full - ref) / dt)) / np.max(abs(single / dt))
    null = np.max(abs(full[:, :, 0])) / np.max(abs(single[:, :, 0]))
    guard = np.max(abs(full[:, -1]))
    sig = np.max(abs(full[:, :, -1])) / np.max(abs(single[:, :, -1]))
    if not (err < 2e-12 and null < 1e-11 and guard == 0.0 and sig > 0.01):
        raise AssertionError((r, err, null, guard, sig))
    if r == 0:
        print(
            json.dumps(
                dict(
                    method="mpi4py Allreduce on serial CPU header integrals; same host",
                    python=platform.python_version(),
                    numpy=np.__version__,
                    ranks=n,
                    charges=8,
                    mpi=MPI.Get_library_version().split(",")[0],
                    max_error_over_single_peak=float(err),
                    on_axis_residual_over_single_peak=float(null),
                    off_axis_peak_ratio=float(sig),
                    sentinel_abs_max=float(guard),
                ),
                indent=2,
                allow_nan=False,
            )
        )


if __name__ == "__main__":
    main()
