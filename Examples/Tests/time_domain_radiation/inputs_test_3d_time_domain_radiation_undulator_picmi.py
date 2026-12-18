#!/usr/bin/env python3
"""Follow a weighted electron through a planar magnetic undulator."""

from pywarpx import picmi

grid = picmi.Cartesian3DGrid(
    number_of_cells=[8, 8, 96],
    lower_bound=[-20.0e-6, -20.0e-6, -200.0e-6],
    upper_bound=[20.0e-6, 20.0e-6, 220.0e-6],
    lower_boundary_conditions=["periodic"] * 3,
    upper_boundary_conditions=["periodic"] * 3,
    lower_boundary_conditions_particles=["periodic"] * 3,
    upper_boundary_conditions_particles=["periodic"] * 3,
    # Keep the same AMReX domain decomposition as the text input.
    warpx_max_grid_size=None,
)
beam = picmi.Species(
    particle_type="electron",
    name="beam",
    initial_distribution=picmi.ParticleListDistribution(
        z=-120.0e-6, uz=picmi.constants.c, weight=1.0e7
    ),
)
undulator = picmi.AnalyticAppliedField(
    Bx_expression="0.0",
    By_expression="Bu*cos(k_u*z)",
    Bz_expression="0.0",
    Bu=1.0,
    # Use the same parser as the text input to avoid rounding k_u in Python.
    k_u="2.0*pi/100.0e-6",
)
max_steps = 384
rad = picmi.ReducedDiagnostic(
    diag_type="TimeDomainRadiation",
    name="rad",
    period=max_steps,
    species=[beam],
    n_time=400,
    time_min=1.5e-13,
    time_max=8.0e-13,
    n_theta=41,
    theta_min=0.0,
    theta_max=1.2,
    n_phi=1,
    phi_min=0.0,
    phi_max=0.0,
    radius=1.0,
    far_field_approx=True,
    filter_unistride=1,
    filter_random_fraction=1.0,
    filter_function="sqrt(1.0 + ux*ux + uy*uy + uz*uz) > gamma_min",
    gamma_min=1.0,
)

sim = picmi.Simulation(
    solver=picmi.ElectromagneticSolver(grid=grid, method="Yee"),
    max_steps=max_steps,
    time_step_size=2.5e-15,
    particle_shape=1,
    warpx_random_seed=42,
    warpx_serialize_initial_conditions=True,
)
sim.add_species(beam, layout=None)
sim.add_applied_field(undulator)
sim.add_diagnostic(rad)

if __name__ == "__main__":
    sim.step()
