"""Build and invoke the WarpX radiation header in a temporary directory."""

import ctypes as ct
import hashlib
import operator
import os
import shlex
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EPS0 = 8.8541878188e-12
C = 299792458.0
E = 1.602176634e-19
D, INT = ct.c_double, ct.c_int
ARR = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))


ROOT = HERE.parents[2]
KERNEL = ROOT / "Source" / "Diagnostics" / "TimeDomainRadiation_K.H"
# Exact pre-fix Git blob at 440d99d. Offline, opt-in, never fetch or modify a checkout.
BASE_BLOB = "9b4758d5d7a73563602e213219f5d6e0b53c5b7b"
BASE_DIGEST = "deef8df09cf1553da5c52ff3a66b81a7030229320e9935e389c2bcc734a49cbb"
SNAPSHOTS = (
    ("upstream", "patched")
    if os.getenv("VECTOR_THZ_COMPARE_BASE") == "1"
    else ("patched",)
)


@lru_cache(maxsize=2)
def source(snapshot):
    if snapshot == "patched":
        return KERNEL.read_bytes()
    if snapshot != "upstream" or snapshot not in SNAPSHOTS:
        raise ValueError(
            "For the old kernel, set VECTOR_THZ_COMPARE_BASE=1 in a full Git checkout"
        )
    result = subprocess.run(
        ["git", "-C", str(ROOT), "--no-lazy-fetch", "cat-file", "blob", BASE_BLOB],
        capture_output=True,
        env=dict(os.environ, GIT_NO_LAZY_FETCH="1"),
    )
    if result.returncode or hashlib.sha256(result.stdout).hexdigest() != BASE_DIGEST:
        raise RuntimeError(
            "Historical blob not found or invalid. Use a full clone or unset VECTOR_THZ_COMPARE_BASE."
        )
    return result.stdout


@lru_cache(maxsize=2)
def library(snapshot="patched"):
    # A temporary copy allows isolation of AMReX types from the PIC build.
    with tempfile.TemporaryDirectory(prefix="warpx-kernel-") as tmp:
        headers = Path(tmp)
        (headers / KERNEL.name).write_bytes(source(snapshot))
        target = Path(tmp) / "bridge.so"
        subprocess.run(
            shlex.split(os.environ.get("CXX", "g++"))
            + [
                "-std=c++17",
                "-Werror=return-type",
                "-O2",
                "-fPIC",
                "-shared",
                "-Wall",
                "-Wextra",
                *(["-DBENCH_LEAPFROG"] if snapshot == "patched" else []),
                "-I",
                str(headers),
                "-I",
                str(HERE / "shim"),
                str(HERE / "bridge.cpp"),
                "-o",
                str(target),
            ],
            check=True,
        )
        lib = ct.CDLL(str(target))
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


def segment(a, b, n=10, window=(0.0, 1.0), amplitude=1.0, snapshot="patched"):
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
    snapshot="patched",
    leapfrog=False,
):
    """Average E[bin, theta, phi, xyz] in V/m. Emulates the host /dt once."""
    if leapfrog and snapshot != "patched":
        raise ValueError("Leapfrog adapter is only supported on the patched kernel")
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
