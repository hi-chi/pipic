"""Gyration of a particle in a uniform magnetic field.

Setup:  cold electrons at very low density (negligible self-field) in a uniform
        magnetic field B_z, started with momentum along x.
Expect: the momentum vector rotates about B_z at the relativistic gyrofrequency
        Omega = |q| * B / (gamma * m * c). Its magnitude is conserved, and after
        one full gyro-period it returns to its initial value.
        For the Boris-type solvers the remaining phase error decreases by a factor
        of 4 each time the time step is halved (second-order accuracy).
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types

from tests.helpers import ELECTROMAGNETIC_SOLVERS, get_particles, set_momentum

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

box_length = 100.0  # cm
nx = 16
density = 1.0  # cm^-3, low enough for the self-field to be negligible
magnetic_field = 10.0  # G


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


@cfunc(types.field_loop)
def set_uniform_field(ind, r, E, B, data_double, data_int):
    B[2] = magnetic_field


def gyration_frequency(momentum_over_mc):
    gamma = np.sqrt(1 + momentum_over_mc**2)
    return abs(charge) * magnetic_field / (gamma * mass * light_velocity)


def rotate_momentum(solver, momentum_over_mc, steps_per_period, periods_to_run):
    """Advance for a fraction of a gyro-period and return the momentum of one particle."""
    sim = pipic.init(solver = solver, nx = nx, xmin = 0.0, xmax = box_length)
    sim.add_particles(
        name = "electron",
        number = 20,
        charge = charge,
        mass = mass,
        temperature = 0.0,
        density = density_profile.address,
    )
    sim.field_loop(handler = set_uniform_field.address)
    p0 = momentum_over_mc * mass * light_velocity
    set_momentum(sim, "electron", (p0, 0.0, 0.0))

    period = 2 * np.pi / gyration_frequency(momentum_over_mc)
    time_step = period / steps_per_period
    sim.advance(
        time_step = time_step,
        number_of_iterations = round(periods_to_run * steps_per_period),
        use_omp = False,
    )
    _, p, _ = get_particles(sim, "electron")
    return p[0] / p0


class TestMagneticGyration(unittest.TestCase):
    steps_per_period = 128  # corresponds to Omega * time_step = 0.05

    def test_momentum_rotates_in_the_expected_direction_and_keeps_its_magnitude(self):
        for solver in ELECTROMAGNETIC_SOLVERS:
            for momentum_over_mc in [0.01, 0.5]:
                with self.subTest(solver = solver, p = momentum_over_mc):
                    # a negative charge in B_z > 0 turns p_x into +p_y
                    quarter_turn = rotate_momentum(solver, momentum_over_mc, self.steps_per_period, 0.25)
                    np.testing.assert_allclose(quarter_turn, [0.0, 1.0, 0.0], atol = 5e-3)
                    self.assertAlmostEqual(np.linalg.norm(quarter_turn), 1.0, delta = 1e-6)

    def test_momentum_returns_to_its_initial_value_after_one_gyro_period(self):
        for solver in ELECTROMAGNETIC_SOLVERS:
            for momentum_over_mc in [0.01, 0.5]:
                with self.subTest(solver = solver, p = momentum_over_mc):
                    full_turn = rotate_momentum(solver, momentum_over_mc, self.steps_per_period, 1.0)
                    np.testing.assert_allclose(full_turn, [1.0, 0.0, 0.0], atol = 5e-3)

    def test_phase_error_decreases_by_four_when_time_step_is_halved(self):
        for solver in ["ec", "ec2", "fourier_boris"]:
            with self.subTest(solver = solver):
                coarse = abs(rotate_momentum(solver, 0.5, self.steps_per_period, 1.0)[1])
                fine = abs(rotate_momentum(solver, 0.5, 2 * self.steps_per_period, 1.0)[1])
                self.assertAlmostEqual(coarse / fine, 4.0, delta = 0.5)


if __name__ == "__main__":
    unittest.main()
