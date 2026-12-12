"""Conservation of total energy in a closed, periodic, warm plasma.

Setup:  warm electrons with a sinusoidal initial electric field, so that energy
        is exchanged between particles and field during the plasma oscillation.
Expect: kinetic energy + field energy stays constant.

The solvers differ in how well they conserve energy, so there are two tolerances:
  * energy-conserving solvers (ec, ec2, emc2, electrostatic_1d_implicit): 1e-5
  * the other solvers (explicit electrostatic_1d, fourier_boris): 5e-2
The measured drift is at least 10 times smaller than these tolerances.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types

from tests.helpers import ALL_SOLVERS, get_fields_1d, get_particles

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

temperature = 1e-6 * mass * light_velocity**2
density = 1e18  # cm^-3
debye_length = np.sqrt(temperature / (4 * np.pi * density * charge**2))
plasma_period = np.sqrt(np.pi * mass / (density * charge**2))
box_length = 128 * debye_length
nx = 128
wave_number = 2 * np.pi / box_length
field_amplitude = 0.01 * 4 * np.pi * box_length * abs(charge) * density
time_step = plasma_period / 64
periods = 5

TOLERANCE = {
    "electrostatic_1d": 5e-2,
    "electrostatic_1d_implicit": 1e-5,
    "ec": 1e-5,
    "ec2": 1e-5,
    "emc2": 1e-5,
    "fourier_boris": 5e-2,
}


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


@cfunc(types.field_loop)
def set_initial_field(ind, r, E, B, data_double, data_int):
    E[0] = field_amplitude * np.sin(wave_number * r[0])


def energies(sim):
    """Return the kinetic and field energy per unit area (erg / cm^2)."""
    _, p, w = get_particles(sim, "electron")
    gamma = np.sqrt(1 + np.sum(p**2, axis = 1) / (mass * light_velocity)**2)
    kinetic = np.sum(w * (gamma - 1)) * mass * light_velocity**2
    _, E, B = get_fields_1d(sim, nx)
    field = np.sum(E**2 + B**2) * (box_length / nx) / (8 * np.pi)
    return kinetic, field


def energy_history(solver):
    """Return total energy and field energy, both divided by the initial total energy."""
    sim = pipic.init(solver = solver, nx = nx, xmin = -box_length / 2, xmax = box_length / 2)
    sim.set_rng_seed(1)
    sim.add_particles(
        name = "electron",
        number = 200 * nx,
        charge = charge,
        mass = mass,
        temperature = temperature,
        density = density_profile.address,
    )
    sim.field_loop(handler = set_initial_field.address)

    kinetic, field = energies(sim)
    initial_total = kinetic + field
    total, field_part = [1.0], [field / initial_total]
    samples = periods * 8  # 8 samples per plasma period
    for _ in range(samples):
        sim.advance(time_step = time_step, number_of_iterations = 8, use_omp = False)
        kinetic, field = energies(sim)
        total.append((kinetic + field) / initial_total)
        field_part.append(field / initial_total)
    return np.array(total), np.array(field_part)


class TestEnergyConservation(unittest.TestCase):
    def test_total_energy_is_conserved_while_energy_is_exchanged(self):
        for solver in ALL_SOLVERS:
            with self.subTest(solver = solver):
                total, field_part = energy_history(solver)
                self.assertLess(np.max(np.abs(total - 1)), TOLERANCE[solver])
                # a conservation test is only meaningful if a sizeable energy fraction is exchanged
                self.assertGreater(field_part.max() - field_part.min(), 0.1)


if __name__ == "__main__":
    unittest.main()
