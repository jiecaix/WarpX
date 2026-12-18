#!/usr/bin/env python3
"""Sample the angular radiation pattern of one electron in a 1 T field."""

from math import pi

from pywarpx import picmi

grid = picmi.Cartesian3DGrid(
    number_of_cells=[8, 8, 8],
    lower_bound=[-1.0e-3] * 3,
    upper_bound=[1.0e-3] * 3,
    lower_boundary_conditions=["periodic"] * 3,
    upper_boundary_conditions=["periodic"] * 3,
    lower_boundary_conditions_particles=["periodic"] * 3,
    upper_boundary_conditions_particles=["periodic"] * 3,
)
# PICMI expects proper velocity in m/s. The text input uses units of c.
electron = picmi.Species(
    particle_type="electron",
    name="electron",
    initial_distribution=picmi.ParticleListDistribution(
        ux=0.3 * picmi.constants.c, weight=1.0
    ),
)
max_steps = 4
rad = picmi.ReducedDiagnostic(
    diag_type="TimeDomainRadiation",
    name="rad",
    period=max_steps,
    species=electron,
    n_time=8,
    time_min=-2.0e-12,
    time_max=6.0e-12,
    n_theta=3,
    theta_min=0.2,
    theta_max=2.8,
    n_phi=4,
    phi_min=0.0,
    phi_max=1.5 * pi,
    radius=1.0,
    far_field_approx=True,
)

sim = picmi.Simulation(
    solver=picmi.ElectromagneticSolver(grid=grid, method="Yee"),
    max_steps=max_steps,
    time_step_size=1.0e-12,
    particle_shape=1,
)
sim.add_species(electron, layout=None)
sim.add_applied_field(picmi.ConstantAppliedField(Bz=1.0))
sim.add_diagnostic(rad)

if __name__ == "__main__":
    sim.step()
