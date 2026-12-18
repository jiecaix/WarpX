#!/usr/bin/env python3
"""Measure radial polarization from an electron driven along z at 1 THz."""

from math import pi

from pywarpx import picmi

grid = picmi.Cartesian3DGrid(
    number_of_cells=[8, 8, 8],
    lower_bound=[-1.0e-4] * 3,
    upper_bound=[1.0e-4] * 3,
    lower_boundary_conditions=["periodic"] * 3,
    upper_boundary_conditions=["periodic"] * 3,
    lower_boundary_conditions_particles=["periodic"] * 3,
    upper_boundary_conditions_particles=["periodic"] * 3,
)
electron = picmi.Species(
    particle_type="electron",
    name="electron",
    initial_distribution=picmi.ParticleListDistribution(weight=1.0),
    warpx_do_not_deposit=True,
    warpx_do_not_gather=True,
)
drive = picmi.AnalyticAppliedField(
    Ex_expression="0.0",
    Ey_expression="0.0",
    Ez_expression="1.0e9*cos(2*pi*1.0e12*t)",
)

# Record four cycles with a half-cycle margin at each end of the drive.
max_steps = 641
rad = picmi.ReducedDiagnostic(
    diag_type="TimeDomainRadiation",
    name="rad",
    period=f"{max_steps}:{max_steps}",
    precision=17,
    species=[electron],
    n_time=257,
    time_min=0.5e-12,
    time_max=4.5e-12,
    n_theta=7,
    theta_min=0.0,
    theta_max=pi / 2,
    n_phi=17,
    phi_min=0.0,
    phi_max=2 * pi,
    radius=1.0,
    far_field_approx=True,
    reset_after_output=False,
    filter_unistride=1,
    filter_random_fraction=1.0,
)

sim = picmi.Simulation(
    solver=picmi.ElectromagneticSolver(grid=grid, method="Yee"),
    max_steps=max_steps,
    time_step_size=7.8125e-15,
    particle_shape=1,
    warpx_particle_pusher_algo="Boris",
)
sim.add_species(electron, layout=None)
sim.add_applied_field(drive)
sim.add_diagnostic(rad)

if __name__ == "__main__":
    sim.step()
