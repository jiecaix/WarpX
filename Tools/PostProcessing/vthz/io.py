"""Strict reader for the WarpX TimeDomainRadiation reduced diagnostic.

Two sequential passes. Memory is bounded by one output field, the angular
mesh and a chunk of ASCII rows. No whole-run list of particle/field records.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import islice
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Screen:
    t: np.ndarray  # physical bin centers [s]
    theta: np.ndarray  # [rad]
    phi: np.ndarray  # [rad]
    E: np.ndarray  # (time_bin, theta, phi, 3), [V/m]
    edges: np.ndarray  # all time coordinates of writer
    steps: tuple[int, ...]  # actual step column, zero based
    sim_times: tuple[float, ...]
    mode: str


def _chunks(path, chunk_rows):
    with Path(path).open("rb") as h:
        lines = (
            s.replace(b",", b" ")
            for s in h
            if s.strip() and not s.lstrip().startswith(b"#")
        )
        while batch := list(islice(lines, chunk_rows)):
            a = np.loadtxt(batch, ndmin=2, comments=None)
            if a.shape[1] != 9 or not np.isfinite(a).all():
                raise ValueError("expected 9 finite columns in rad.txt")
            ids = a[:, (0, 2)]
            if (
                (ids[:, 0] < -1).any()
                or (ids[:, 1] < 0).any()
                or (ids != np.floor(ids)).any()
            ):
                raise ValueError("bad step or time_index")
            yield a


def _groups(a):
    for g in np.split(a, np.flatnonzero(np.diff(a[:, 0])) + 1):
        yield int(g[0, 0]), g


def read_screen(path, *, mode="single", shape=None, chunk_rows=32768):
    """Read one uninterrupted run in the branch writer's native row order.

    Pass shape=(n_time,n_theta,n_phi) INCLUDING the terminal sentinel. Supplying
    it also detects a file truncated at a perfectly zero, complete time plane.
    mode='single' rejects multiple frames. 'cumulative' keeps only the last;
    'increments' sums independent reset frames coherently, never intensities.
    """
    if mode not in ("single", "cumulative", "increments") or chunk_rows < 1:
        raise ValueError("invalid read mode or chunk size")
    path = Path(path)
    version = path.stat()
    counts, clock, initial, edge_list = {}, {}, [], []
    last, last_it = None, -1
    for a in _chunks(path, chunk_rows):
        for step, g in _groups(a):
            if step != last:
                if last is not None and (step <= last or g[0, 1] <= clock[last]):
                    raise ValueError("non-monotone or repeated output steps / times")
                last = step
                counts[step] = 0
                clock[step] = g[0, 1]
            if not np.all(g[:, 1] == clock[step]):
                raise ValueError("simulation time changes within one output")
            counts[step] += len(g)
            if len(counts) == 1:
                zero = g[:, 2] == 0
                if zero.any():
                    initial.append(g[zero, 4:6].copy())
                changes = np.flatnonzero(np.diff(g[:, 2], prepend=last_it))
                edge_list.extend(g[changes, 3])
                last_it = g[-1, 2]
    if not initial or len(edge_list) < 3:
        raise ValueError("empty or incomplete screen (need at least two bins)")
    if mode == "single" and len(counts) != 1:
        raise ValueError("multiple outputs: specify cumulative or increments")
    angles = np.concatenate(initial)
    th, ph = np.unique(angles[:, 0]), np.unique(angles[:, 1])
    edges = np.asarray(edge_list)
    nt, nh, np_ = len(edges), len(th), len(ph)
    if shape is not None and tuple(shape) != (nt, nh, np_):
        raise ValueError(
            f"observed {(nt, nh, np_)} differs from requested shape {tuple(shape)}"
        )
    plane = nh * np_
    if len(angles) != plane or any(k != nt * plane for k in counts.values()):
        raise ValueError("duplicate or missing samples or incomplete output")
    dt = (edges[-1] - edges[0]) / (nt - 1)
    if dt <= 0 or not np.allclose(np.diff(edges), dt, rtol=1e-7, atol=0):
        raise ValueError("nonuniform radiation_time; set rad.precision = 17")
    E = np.zeros(((nt - 1) * plane, 3), dtype=np.float64)
    pos = {step: 0 for step in counts}
    for a in _chunks(path, chunk_rows):
        for step, g in _groups(a):
            start = pos[step]
            pos[step] += len(g)
            k = np.arange(start, pos[step])
            idx = k // plane
            if (
                not np.array_equal(g[:, 2], idx)
                or not np.array_equal(g[:, 3], edges[idx])
                or not np.array_equal(g[:, 4], th[k // np_ % nh])
                or not np.array_equal(g[:, 5], ph[k % np_])
            ):
                raise ValueError(
                    "duplicate, missing, reordered, or incompatible grid samples"
                )
            cut = max(0, min(len(g), len(E) - start))
            if (g[cut:, 6:9] != 0.0).any():
                raise ValueError("nonzero terminal row: expected branch edge layout")
            if cut and (mode == "increments" or step == last):
                E[start : start + cut] += g[:cut, 6:9]
    end = path.stat()
    if pos != counts or (version.st_size, version.st_mtime_ns) != (
        end.st_size,
        end.st_mtime_ns,
    ):
        raise RuntimeError("file changed during reading; wait for the writer to finish")
    return Screen(
        edges[:-1] + 0.5 * np.diff(edges),
        th,
        ph,
        E.reshape(nt - 1, nh, np_, 3),
        edges,
        tuple(counts),
        tuple(clock.values()),
        mode,
    )
