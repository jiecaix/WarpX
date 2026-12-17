"""Angle-resolved diagnostics for coherent time-domain radiation in SI units.

See docs/optics.md for conventions. No implicit time shifts, detrending, one-sided
amplitude doubling, deconvolution, phase unwrapping or missing-angle extrapolation.
"""

from __future__ import annotations

import operator

import numpy as np

C = 299792458.0
EPS0 = 8.8541878188e-12  # WarpX Source/ablastr/constant.H


def _axis(x, name):
    a = np.asarray(x)
    if (
        a.ndim != 1
        or not a.size
        or a.dtype.kind not in "iuf"
        or not np.all(np.isfinite(a))
    ):
        raise ValueError(f"{name} must be a finite real vector")
    return a.astype(np.float64, copy=False)


def basis(theta, phi, frame="transport"):
    """Return right-handed (e1, e2, n) arrays, each (n_theta,n_phi,3)."""
    th = _axis(theta, "theta")[:, None]
    ph = _axis(phi, "phi")[None, :]
    st, ct = np.sin(th), np.cos(th)
    sp, cp = np.sin(ph), np.cos(ph)
    n = np.stack(np.broadcast_arrays(st * cp, st * sp, ct), axis=-1)
    et = np.stack(np.broadcast_arrays(ct * cp, ct * sp, -st), axis=-1)
    ep = np.broadcast_to(np.stack((-sp, cp, np.zeros_like(sp)), axis=-1), n.shape)
    if frame == "spherical":
        return et, ep, n
    if frame != "transport":
        raise ValueError("frame must be 'transport' or 'spherical'")
    # R_z(phi) R_y(theta) R_z(-phi): parallel transport along the meridian.
    cp, sp = cp[..., None], sp[..., None]
    return cp * et - sp * ep, sp * et + cp * ep, n


def solid_angle(theta, phi):
    """Trapezoid in -cos(theta), phi. Undefined apertures return all NaNs."""
    th, ph = _axis(theta, "theta"), _axis(phi, "phi")
    # Some files round pi at the last few decimal places.
    if (
        min(th.size, ph.size) < 2
        or th.min() < 0
        or th.max() > np.pi + 1e-12
        or np.ptp(ph) > 2 * np.pi + 1e-12
        or (np.diff(th) <= 0).any()
        or (np.diff(ph) <= 0).any()
    ):
        return np.full((th.size, ph.size), np.nan)

    def nodes(widths):
        return 0.5 * (np.r_[0.0, widths] + np.r_[widths, 0.0])

    # 2 sin(mean) sin(half difference) is stable in small forward cones.
    dmu = 2 * np.sin(0.5 * (th[:-1] + th[1:])) * np.sin(0.5 * np.diff(th))
    return np.outer(nodes(dmu), nodes(np.diff(ph)))


def _modal(A, B, w, threshold, keep):
    """Compute the reduced 2x2 matrix after tracing out detector directions."""
    nf = A.shape[0]
    G = np.full((nf, 2, 2), np.nan + 0j)
    score = np.full(nf, np.nan)
    K = np.full(nf, np.nan)
    if np.isfinite(w).all() and w.sum() > 0:

        def dot(x, y):
            return np.einsum("fij,fij,ij->f", x, np.conj(y), w)

        aa, bb, ab = dot(A, A).real, dot(B, B).real, dot(A, B)
        trace = aa + bb
        ok = (trace > threshold * w.sum()) & keep
        G[ok, 0, 0], G[ok, 1, 1] = aa[ok] / trace[ok], bb[ok] / trace[ok]
        G[ok, 0, 1] = ab[ok] / trace[ok]
        G[ok, 1, 0] = G[ok, 0, 1].conj()
        eig, vectors = np.linalg.eigh(G[ok])
        weak = eig[:, 0]
        # In nearly separable fields, tiny eigenvalues lose relative precision.
        # Re-measure weak-mode energy directly, avoiding subtractive cancellation.
        active = np.flatnonzero(ok)
        for row in np.flatnonzero(weak < np.sqrt(np.finfo(float).eps)):
            u, v = vectors[row, :, 0].conj()
            k = active[row]
            residual = u * A[k] + v * B[k]
            weak[row] = np.sum(w * np.abs(residual) ** 2) / trace[k]
        weak = np.clip(weak, 0.0, 0.5)
        score[ok] = 2 * np.sqrt(weak * (1.0 - weak))
        K[ok] = 1 / (weak**2 + (1.0 - weak) ** 2)
    return G, score, K


def analyze(
    t,
    theta,
    phi,
    E,
    radius,
    *,
    frame="transport",
    window="rect",
    fmin=0.0,
    fmax=None,
    block=128,
    floor=1e-12,
):
    """Analyze real screen-bin means E[time,theta,phi,xyz] at bin centers t.

    Frequency selection is inclusive in Hz. block caps directions per transient
    FFT, not the size of the returned spectral maps. floor is a relative power
    threshold. Raw spectra and energies always include weak bins, DC and (if
    present) Nyquist. Interpret dW as radiation energy only in the far field.
    """
    t = _axis(t, "t")
    theta, phi = _axis(theta, "theta"), _axis(phi, "phi")
    n, nt, np_ = t.size, theta.size, phi.size
    if n < 2 or (np.diff(t) <= 0).any():
        raise ValueError("at least two increasing time centers are needed")
    dt = (t[-1] - t[0]) / (n - 1)
    if not np.allclose(np.diff(t), dt, rtol=1e-7, atol=0):
        raise ValueError("nonuniform time grid")
    E = np.asarray(E)
    if E.shape != (n, nt, np_, 3) or E.dtype.kind not in "fiu":
        raise ValueError("E must be a real array with shape (time,theta,phi,3)")
    radius = float(radius)
    if not (np.isfinite(radius) and radius > 0 and 0 <= floor < 1):
        raise ValueError("require finite positive radius and 0 <= floor < 1")
    block = operator.index(block)
    if block <= 0:
        raise ValueError("block must be positive")
    if window == "rect":
        win = np.ones(n)
    elif window == "hann" and n >= 4:
        win = np.hanning(n)
    else:
        raise ValueError("use rect or hann (hann requires at least 4 samples)")

    freq = np.fft.rfftfreq(n, dt)
    df = 1.0 / (n * dt)
    if fmax is None:
        fmax = freq[-1]
    if not (np.isfinite([fmin, fmax]).all() and 0 <= fmin <= fmax):
        raise ValueError("invalid frequency bounds")
    tol = 16 * np.finfo(float).eps * freq[-1]
    sel = (freq >= fmin - tol) & (freq <= fmax + tol)
    f = freq[sel]
    if not f.size:
        raise ValueError("no discrete frequency in requested band")
    mult = np.full(freq.size, 2.0)
    mult[0] = 1.0
    if n % 2 == 0:
        mult[-1] = 1.0
    oscillating = mult[sel] == 2.0
    phase0 = np.exp(-2j * np.pi * f * t[0])[:, None]
    coeff = EPS0 * C * radius**2
    e1, e2, direction = basis(theta, phi, frame)
    w = solid_angle(theta, phi)
    wr = w if np.isfinite(w).all() else np.ones_like(w)
    Wt, Wf = np.empty_like(w), np.empty_like(w)
    A = np.empty((f.size, nt, np_), complex)
    B = np.empty_like(A)
    peak, max_rad, radial_power, total_power = 0.0, 0.0, 0.0, 0.0
    for start in range(0, nt * np_, block):
        i, j = np.divmod(np.arange(start, min(nt * np_, start + block)), np_)
        data = E[:, i, j, :].astype(np.float64, copy=False)
        if not np.isfinite(data).all():
            raise ValueError("non-finite electric field")

        def project(v):
            return np.einsum("tbc,bc->tb", data, v[i, j]) * win[:, None]

        x, y = project(e1), project(e2)
        trans = np.sum(x * x + y * y, axis=0)
        rad = np.sum(project(direction) ** 2, axis=0)
        max_rad = max(max_rad, rad.max())
        radial_power += np.dot(wr[i, j], rad)
        total_power += np.dot(wr[i, j], rad + trans)
        Wt[i, j] = coeff * dt * trans
        a, b = dt * np.fft.rfft(x, axis=0), dt * np.fft.rfft(y, axis=0)
        s = np.abs(a) ** 2 + np.abs(b) ** 2
        peak = max(peak, s.max())
        Wf[i, j] = coeff * df * np.sum(mult[:, None] * s, axis=0)
        A[:, i, j], B[:, i, j] = a[sel] * phase0, b[sel] * phase0

    ax, by = np.abs(A) ** 2, np.abs(B) ** 2
    cross = A.conj() * B
    s0, s1, s2, s3 = ax + by, ax - by, 2 * cross.real, 2 * cross.imag
    linear = np.hypot(s1, s2)
    # Reject roundoff from projecting an entirely longitudinal test field.
    # Cauchy-Schwarz bounds the radial spectral power by dt**2*n*max_rad.
    roundoff = (16 * np.finfo(float).eps * dt) ** 2 * n * max_rad
    threshold = max(floor * peak, roundoff)
    valid = (s0 > threshold) & oscillating[:, None, None]
    phase_valid = valid & (np.minimum(ax, by) > floor * s0)
    psi_valid = valid & (linear > np.sqrt(floor) * s0)
    phase = np.where(phase_valid, np.angle(cross), np.nan)
    psi = np.where(psi_valid, 0.5 * np.arctan2(s2, s1), np.nan)
    chi = np.where(valid, 0.5 * np.arctan2(s3, linear), np.nan)
    dW = coeff * mult[sel, None, None] * s0
    G, score, K = _modal(A, B, w, threshold, oscillating)
    return dict(
        f_Hz=f,
        df_Hz=np.asarray(df),
        theta_rad=theta,
        phi_rad=phi,
        dt_s=np.asarray(dt),
        t0_s=np.asarray(t[0]),
        n_samples=np.asarray(n),
        radius_m=np.asarray(radius),
        frame=np.asarray(frame),
        window=np.asarray(window),
        floor=np.asarray(floor),
        A=A,
        B=B,
        S0=s0,
        S1=s1,
        S2=s2,
        S3=s3,
        phase_rad=phase,
        psi_rad=psi,
        chi_rad=chi,
        valid=valid,
        phase_valid=phase_valid,
        psi_valid=psi_valid,
        dW_df_dOmega=dW,
        dW_dOmega_time=Wt,
        dW_dOmega_fft=Wf,
        dW_dOmega_band=df * dW.sum(axis=0),
        solid_angle_sr=w,
        dW_df=np.einsum("fij,ij->f", dW, w),
        parseval_rel=np.asarray(
            np.max(np.abs(Wt - Wf)) / Wt.max() if Wt.max() else 0.0
        ),
        radial_fraction=np.asarray(
            radial_power / total_power if total_power else np.nan
        ),
        gram=G,
        concurrence=score,
        schmidt_number=K,
    )
