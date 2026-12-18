"""Analytic trajectories and reference solutions in SI units."""

import hashlib
import json
import platform
from pathlib import Path

import numpy as np

from .adapters import finite_error, leapfrog_error
from .cpu import EPS0, LIBRARIES, C, E, module_path, screen, segment

F = 1.0e12
W = 2 * np.pi * F
B = 0.35
A = E * B * W / (4 * np.pi * EPS0 * C)  # on-axis peak for R=1 m
T = 1 / F


def trajectory(n, ratio=None, cycles=1, z0=0.0):
    """Exact source endpoints. ratio=None: axial dipole, else transverse ellipse."""
    t = np.linspace(0.0, cycles * T, n + 1)
    a = W * t
    s, c = np.sin(a), np.cos(a)
    zero = np.zeros_like(a)
    if ratio is None:
        beta = B * np.stack((zero, zero, s), axis=1)
        xyz = B * C / W * np.stack((zero, zero, 1.0 - c), axis=1)
    else:
        beta = B * np.stack((s, -ratio * c, zero), axis=1)
        xyz = B * C / W * np.stack((1.0 - c, -ratio * s, zero), axis=1)
    xyz[:, 2] += z0
    gb = beta / np.sqrt(1.0 - np.sum(beta**2, axis=1, keepdims=True))
    return np.column_stack((t, xyz, gb))


def rel(out, ref):
    return float(np.linalg.norm(out - ref) / np.linalg.norm(ref))


def stokes(a, b):
    """Normalized Stokes vector at one spectral line, convention FFT exp(-iwt)."""
    aa, bb, ab = abs(a) ** 2, abs(b) ** 2, np.conj(a) * b
    return np.stack((aa - bb, 2 * ab.real, 2 * ab.imag), axis=-1) / (aa + bb)[..., None]


def boundaries():
    cases = [
        (-0.1, 0.1),
        (0.9, 1.1),
        (-0.5, 1.5),
        (0.32, 0.32),
        (1.0, 2.0),
        (0.4, 0.2),
        (0.0, 1.0),
    ]
    tests = []
    for a, b in cases:
        item = dict(a=a, b=b, exact=max(0.0, min(1.0, max(a, b)) - max(0.0, min(a, b))))
        for snap in LIBRARIES:
            item[snap] = float(segment(a, b, snapshot=snap)[0].sum())
        tests.append(item)
    rng = np.random.default_rng(2841)
    err = 0.0
    for a, b, amp in rng.uniform(-2.0, 2.0, (1000, 3)):
        n = int(rng.integers(1, 96))
        edges = np.linspace(-0.2, 1.1, n + 1)
        overlap = np.maximum(
            0.0, np.minimum(edges[1:], max(a, b)) - np.maximum(edges[:-1], min(a, b))
        )
        exact = np.outer([amp, -amp, 2 * amp], np.append(overlap, 0.0))
        raw = segment(a, b, n, (-0.2, 1.1), amp)
        err = max(err, float(np.max(abs(raw - exact))))
    return dict(cases=tests, random_cases=1000, max_abs_error=err)


def polarization():
    out = {}
    n = 256
    for name, ratio in (
        ("linear", 0.0),
        ("circular", 1.0),
        ("elliptic", 0.5),
        ("opposite", -1.0),
    ):
        v = screen(trajectory(n, ratio), n, (0.0, T))[:, 0, 0]
        phase = 2 * np.pi * (np.arange(n) + 0.5) / n
        ref = (
            A
            * np.sinc(1 / n)
            * np.column_stack((np.cos(phase), ratio * np.sin(phase), np.zeros(n)))
        )
        line = np.fft.rfft(v, axis=0)[1]
        ss = stokes(line[0], line[1])
        expected = np.array([1.0 - ratio**2, 0.0, -2.0 * ratio]) / (1.0 + ratio**2)
        out[name] = dict(
            peak_si=float(2.0 * abs(line[0]) / n / np.sinc(1 / n)),
            relative_waveform_error=rel(v, ref),
            normalized_stokes=ss.tolist(),
            max_error_stokes=float(np.max(abs(ss - expected))),
        )
    return dict(theory_E0_V_per_m=A, cases=out)


def delays():
    # One period at the axis. +z displacement makes arrival earlier by z0/c.
    n = 128
    state = trajectory(n, 0.5)
    orig = screen(state, n, (0.0, T))
    shift = 0.17 * T
    earlier = screen(trajectory(n, 0.5, z0=C * shift), n, (-shift, T - shift))
    r3 = screen(state, n, (0.0, T), radius=3.0)
    q7 = screen(state, n, (0.0, T), q=-7.0 * E)
    inv = screen(state, n, (0.0, T), q=E)
    # Two sources observed in the same complete period. Extend trajectories
    # over two periods to ensure that neither shifted field is truncated.
    ratios = {}
    for k in (0, 1, 2):
        delayed = screen(
            trajectory(2 * n, 0.5, cycles=2, z0=C * T * k / 4), n, (0.0, T)
        )
        ratios[f"quarter_cycles_{k}"] = float(
            np.sum((orig + delayed) ** 2) / np.sum(orig**2)
        )
    # Constant-velocity, exactly inertial particle.
    uniform = state.copy()
    uniform[:, 1:4] = 0.0
    uniform[:, 1] = B * C * uniform[:, 0]
    uniform[:, 4:] = (B / np.sqrt(1.0 - B * B), 0.0, 0.0)
    static = screen(uniform, n, (0.0, T))
    return dict(
        pair_energy_ratios=ratios,
        advance_s=shift,
        advance_rel=rel(earlier, orig),
        radius_rel=rel(3.0 * r3, orig),
        charge_rel=rel(q7, 7.0 * orig),
        cancellation_rel=rel(-inv, orig),
        scaled_energy_ratio=float(np.sum(q7 * q7) / np.sum(orig * orig)),
        inertial_max=float(np.max(abs(static))),
    )


def axial_bins(n, theta):
    """Exact angular bin averages from the antiderivative, with bisection in t."""
    mu = np.cos(theta)
    u = np.linspace(0.0, T, n + 1)
    low, high = np.zeros_like(u), np.full_like(u, T)
    for _ in range(60):
        mid = 0.5 * (low + high)
        umid = mid - mu * B * (1.0 - np.cos(W * mid)) / W
        low, high = np.where(umid < u, mid, low), np.where(umid < u, high, mid)
    beta = B * np.sin(W * 0.5 * (low + high))
    return (
        -E
        * np.sin(theta)
        / (4 * np.pi * EPS0 * C)
        * np.diff(beta / (1.0 - mu * beta))
        / (T / n)
    )


def convergence():
    theta = 0.78
    n = 128
    e_theta = np.array([np.cos(theta), 0.0, -np.sin(theta)])
    exact = axial_bins(n, theta)
    rows = []
    for steps in (128, 256, 512, 1024, 2048):
        row = dict(steps=steps)
        for snap in LIBRARIES:
            field = screen(trajectory(steps), n, (0.0, T), [theta], snapshot=snap)
            row[snap] = rel(field[:, 0, 0] @ e_theta, exact)
            if rows:
                row[snap + "_order"] = float(np.log2(rows[-1][snap] / row[snap]))
        rows.append(row)
    return dict(theta_rad=theta, fixed_bins=n, relative_l2=rows)


def energy():
    # Circular motion. beta dot beta_dot = 0, gamma is constant. No endpoint
    # mismatch: position starts and ends at 0 for every angular ray.
    nmu, nphi = 24, 48
    mu, wt = np.polynomial.legendre.leggauss(nmu)
    phi = np.arange(nphi) * (2 * np.pi / nphi)
    expected = E**2 / (6 * np.pi * EPS0 * C) * (B * W) ** 2 / (1.0 - B * B) ** 2 * T
    rows = []
    for n in (64, 128, 256, 512):
        field = screen(trajectory(2 * n, 1.0), n, (0.0, T), np.arccos(mu), phi)
        power = np.sum(field**2, axis=(0, 2, 3))
        integral = EPS0 * C * T / n * (2 * np.pi / nphi) * (wt @ power)
        rows.append(
            dict(
                bins=n,
                steps=2 * n,
                energy_J=float(integral),
                relative_error=float(abs(integral / expected - 1.0)),
            )
        )
    return dict(n_mu=nmu, n_phi=nphi, theory_J=float(expected), refinement=rows)


def radial(path=None):
    n = 256
    theta = np.deg2rad([15.0, 30.0, 45.0])
    phi = np.linspace(0.0, 2 * np.pi, 9)
    field = screen(trajectory(4 * n, cycles=4), n, (0.0, 4 * T), theta, phi)
    ex, ey, ez = np.fft.rfft(field, axis=0)[4].transpose(2, 0, 1)
    st, ct = np.sin(theta[:, None]), np.cos(theta[:, None])
    sp, cp = np.sin(phi), np.cos(phi)
    et, ep = ct * (cp * ex + sp * ey) - st * ez, cp * ey - sp * ex
    ss = stokes(cp * et - sp * ep, sp * et + cp * ep)
    target = np.stack((np.cos(2 * phi), np.sin(2 * phi), 0.0 * phi), axis=-1)
    if path is not None:
        with Path(path).open("w", encoding="utf-8") as f:
            f.write(
                "# Synthetic test. step sim_time(s) time_index t_left(s) "
                "theta(rad) phi(rad) Ex(V/m) Ey(V/m) Ez(V/m)\n"
            )
            raw = np.pad(field, ((0, 1), (0, 0), (0, 0), (0, 0)))
            for i, field_i in enumerate(raw):
                for th, field_ij in zip(theta, field_i):
                    for ph, (x, y, z) in zip(phi, field_ij):
                        f.write(
                            f"{4 * n - 1} {4 * T:.16e} {i} {i * (4 * T / n):.16e} "
                            f"{th:.16e} {ph:.16e} {x:.16e} {y:.16e} {z:.16e}\n"
                        )
    return dict(
        frequency_Hz=F,
        radius_m=1.0,
        shape=list(field.shape),
        max_error_stokes=float(np.max(abs(ss - target))),
        relative_azimuthal=float(np.linalg.norm(ep) / np.linalg.norm(et)),
        relative_longitudinal=float(
            np.linalg.norm(st * (cp * ex + sp * ey) + ct * ez) / np.linalg.norm(et)
        ),
    )


def main():
    root = Path("results")
    root.mkdir(exist_ok=True)
    hashes = {
        name: hashlib.sha256(module_path(name).read_bytes()).hexdigest()
        for name in LIBRARIES
    }
    report = dict(
        module_sha256=hashes,
        method="WarpX CPU kernel on analytic trajectories",
        python=platform.python_version(),
        numpy=np.__version__,
        f_Hz=F,
        beta_peak=B,
        boundaries=boundaries(),
        polarization=polarization(),
        delay_and_scaling=delays(),
        angular=radial(root / "rad_demo.txt"),
        convergence=convergence(),
        sphere_energy=energy(),
        leapfrog_relative_error=leapfrog_error(),
        finite_geometry_relative_error=finite_error(),
    )
    text = json.dumps(report, indent=2, allow_nan=False)
    (root / "bench.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
