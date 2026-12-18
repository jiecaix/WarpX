"""Load the CPU test module built against WarpX and AMReX by CMake."""

import ctypes as ct
import operator
import os
from functools import lru_cache
from pathlib import Path

import numpy as np

EPS0 = 8.8541878188e-12
C = 299792458.0
E = 1.602176634e-19
D, INT = ct.c_double, ct.c_int
ARR = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))


LIBRARIES = {"current": "WARPX_TDR_LIBRARY"}
if os.getenv("WARPX_TDR_BASELINE"):
    LIBRARIES["baseline"] = "WARPX_TDR_BASELINE"


def module_path(snapshot):
    variable = LIBRARIES[snapshot]
    if not os.getenv(variable):
        raise RuntimeError(
            f"Set {variable} to the CPU module path or use the check_time_domain_radiation target"
        )
    return Path(os.environ[variable]).resolve(strict=True)


@lru_cache(maxsize=2)
def library(snapshot="current"):
    lib = ct.CDLL(str(module_path(snapshot)))
    lib.segment.argtypes = [ARR, INT, D, D, D, D, D]
    lib.segment.restype = None
    lib.track.argtypes = [
        ARR,
        INT,
        D,
        D,
        D,
        INT,
        ARR,
        ARR,
        INT,
        ARR,
        ARR,
        INT,
        ARR,
        INT,
        D,
        INT,
    ]
    lib.track.restype = None
    return lib


def segment(a, b, n=10, window=(0.0, 1.0), amplitude=1.0, snapshot="current"):
    """Return raw integrals [component, time slot], including the sentinel."""
    n = operator.index(n)
    lo, hi = window
    if (
        n < 1
        or 3 * (n + 1) > np.iinfo(np.int32).max
        or hi <= lo
        or not np.isfinite([a, b, lo, hi, amplitude]).all()
    ):
        raise ValueError("Invalid segment or screen window")
    result = np.zeros((3, n + 1))
    library(snapshot).segment(result, n + 1, lo, hi, a, b, amplitude)
    return result


def screen(
    state,
    n,
    window,
    theta=(0.0,),
    phi=(0.0,),
    q=-E,
    radius=1.0,
    far_field=True,
    snapshot="current",
    leapfrog=False,
):
    """Average E[bin, theta, phi, xyz] in V/m. Emulates the host /dt once."""
    if leapfrog and snapshot != "current":
        raise ValueError("Leapfrog adapter is only supported on the current kernel")
    n = operator.index(n)
    state = np.ascontiguousarray(state, dtype=float)
    theta, phi = np.asarray(theta, float), np.asarray(phi, float)
    lo, hi = window
    if (
        n < 1
        or hi <= lo
        or radius <= 0
        or not np.isfinite([q, lo, hi, radius]).all()
        or 3 * (n + 1) * theta.size * phi.size > np.iinfo(np.int32).max
        or not np.isfinite(theta).all()
        or not np.isfinite(phi).all()
        or state.ndim != 2
        or state.shape[1] != 7
        or len(state) < 2
        or not np.isfinite(state).all()
        or (np.diff(state[:, 0]) <= 0).any()
        or theta.ndim != 1
        or phi.ndim != 1
        or not theta.size
        or not phi.size
    ):
        raise ValueError("Invalid screen or trajectory")
    raw = np.zeros((3, n + 1, theta.size, phi.size))
    library(snapshot).track(
        raw,
        n + 1,
        lo,
        hi,
        radius,
        int(far_field),
        np.sin(theta),
        np.cos(theta),
        theta.size,
        np.sin(phi),
        np.cos(phi),
        phi.size,
        state,
        len(state),
        q,
        int(leapfrog),
    )
    if np.any(raw[:, -1] != 0.0) or not np.isfinite(raw).all():
        raise ArithmeticError(
            "Kernel returned non-finite values or wrote to the sentinel"
        )
    return np.moveaxis(raw[:, :-1], 0, -1) / ((hi - lo) / n)
