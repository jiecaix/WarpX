#!/usr/bin/env python3
"""Measure on-axis cyclotron emission for negative Bz."""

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
    initial_distribution=picmi.ParticleListDistribution(
        ux=0.1 * picmi.constants.c, weight=1.0
    ),
    warpx_do_not_deposit=True,
    warpx_do_not_gather=True,
)

# The first and last pushes each contribute half a time bin.
max_steps = 1025
rad = picmi.ReducedDiagnostic(
    diag_type="TimeDomainRadiation",
    name="rad",
    period=f"{max_steps}:{max_steps}",
    precision=17,
    species=[electron],
    n_time=1025,
    time_min=0.0,
    time_max=4.0e-12,
    n_theta=1,
    theta_min=0.0,
    theta_max=0.0,
    n_phi=1,
    phi_min=0.0,
    phi_max=0.0,
    radius=1.0,
    far_field_approx=True,
    reset_after_output=False,
    filter_unistride=1,
    filter_random_fraction=1.0,
)

sim = picmi.Simulation(
    solver=picmi.ElectromagneticSolver(grid=grid, method="Yee"),
    max_steps=max_steps,
    time_step_size=3.90625e-15,
    particle_shape=1,
    warpx_particle_pusher_algo="Boris",
)
sim.add_species(electron, layout=None)
sim.add_applied_field(picmi.ConstantAppliedField(Bz=-35.902042585837))
sim.add_diagnostic(rad)

if __name__ == "__main__":
    sim.step()
