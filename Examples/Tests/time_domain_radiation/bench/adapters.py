"""Single-step checks of the diagnostic's timing and finite-distance conventions."""

import numpy as np

from .cpu import EPS0, C, E, screen


def leapfrog_error():
    # Momentum at n-1/2, n+1/2. Position at n, n+1, pushed with beta(n+1/2).
    dt = 1.2e-12
    t = 2.0 * dt
    beta = np.array([[0.08, -0.17, 0.1], [0.21, 0.11, 0.29]])
    gb = beta / np.sqrt(1.0 - np.sum(beta**2, axis=1, keepdims=True))
    x = np.array([0.05, -0.04, 0.07]) * C * dt
    xp = x + C * dt * beta[1]
    stagger = np.column_stack(([t, t + dt], [x, xp], gb))
    centered = np.column_stack(
        ([t - 0.5 * dt, t + 0.5 * dt], [x - 0.5 * C * dt * beta[0], 0.5 * (x + xp)], gb)
    )
    args = (70, (t - 1.2 * dt, t + 1.2 * dt), [0.1, 0.87], [0.4, 1.6])
    reference = screen(centered, *args)
    result = screen(stagger, *args, leapfrog=True)
    return float(np.linalg.norm(result - reference) / np.linalg.norm(reference))


def finite_error():
    # Exact endpoint distances sqrt(R^2+d^2). Geometric midpoint at the origin.
    # Test the midpoint discretization of the *radiation term* only.
    dt = 1.0e-12
    radius = C * dt
    b = 0.4
    d = 0.25 * b * dt * C
    u = b / np.sqrt(1.0 - b * b)
    track = np.array(
        [[0.0, -d, 0.0, 0.0, 0.0, 0.0, 0.0], [dt, d, 0.0, 0.0, u, 0.0, 0.0]]
    )
    offset = (np.hypot(radius, d) - radius) / C
    out = screen(track, 60, (-0.25 * dt, 1.25 * dt), radius=radius, far_field=False)
    edges = np.linspace(-0.25 * dt, 1.25 * dt, 61)
    fraction = np.diff(np.clip(edges - offset, 0.0, dt)) / np.diff(edges)
    exact = np.zeros_like(out)
    exact[:, 0, 0, 0] = fraction * E * b / (4.0 * np.pi * EPS0 * C * dt * radius)
    return float(np.linalg.norm(out - exact) / np.linalg.norm(exact))
