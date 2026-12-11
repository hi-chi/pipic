"""Free streaming of particles in the absence of forces.

Setup:  cold electrons at very low density (their self-field is negligible) with a
        uniform momentum, moving through a periodic box.
Expect: momentum stays unchanged, total weight is conserved, and every particle
        moves with the velocity given by its momentum (wrapped into the box).

The electromagnetic solvers use the relativistic velocity v = p / (m * gamma).
The electrostatic solvers are non-relativistic and use v = p / m.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types

from tests.helpers import (
    ALL_SOLVERS,
    ELECTROMAGNETIC_SOLVERS,
    ELECTROSTATIC_SOLVERS,
    get_particles,
    set_momentum,
)

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

box_length = 1.0  # cm
nx = 32
density = 1e2  # cm^-3, low enough for the self-field to be negligible
time_step = box_length / (16 * light_velocity)
iterations = 320  # the fastest particles cross the box about 9 times


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


def advance_free_particles(solver, momentum):
    """Return the initial and final (r, p, w) after the particles have moved freely."""
    sim = pipic.init(solver = solver, nx = nx, xmin = 0.0, xmax = box_length)
    sim.set_rng_seed(1)
    sim.add_particles(
        name = "electron",
        number = 200,
        charge = charge,
        mass = mass,
        temperature = 0.0,
        density = density_profile.address,
    )
    set_momentum(sim, "electron", momentum)
    initial = get_particles(sim, "electron")
    sim.advance(time_step = time_step, number_of_iterations = iterations, use_omp = False)
    return initial, get_particles(sim, "electron")


def expected_velocity_x(solver, momentum):
    if solver in ELECTROSTATIC_SOLVERS:
        return momentum[0] / mass
    gamma = np.sqrt(1 + np.sum(np.square(momentum)) / (mass * light_velocity)**2)
    return momentum[0] / (mass * gamma)


class TestFreeStreaming(unittest.TestCase):
    def check_solver(self, solver, momentum):
        (r0, p0, w0), (r1, p1, w1) = advance_free_particles(solver, momentum)
        distance = expected_velocity_x(solver, momentum) * time_step * iterations

        # particles are not returned in a fixed order, so compare sorted positions
        x_expected = np.sort((r0[:, 0] + distance) % box_length)
        x_measured = np.sort(r1[:, 0] % box_length)
        np.testing.assert_allclose(x_measured, x_expected, rtol = 0, atol = 1e-4 * box_length)
        np.testing.assert_allclose(p1, np.tile(momentum, (len(p1), 1)), rtol = 1e-6, atol = 0)
        self.assertAlmostEqual(w1.sum() / w0.sum(), 1.0, places = 12)

    def test_all_solvers_move_particles_with_velocity_from_momentum(self):
        momentum = np.array([0.1 * mass * light_velocity, 0.0, 0.0])
        for solver in ALL_SOLVERS:
            with self.subTest(solver = solver):
                self.check_solver(solver, momentum)

    def test_electromagnetic_solvers_use_relativistic_velocity_at_high_momentum(self):
        momentum = np.array([0.3, 0.2, 0.1]) * mass * light_velocity
        for solver in ELECTROMAGNETIC_SOLVERS:
            with self.subTest(solver = solver):
                self.check_solver(solver, momentum)


if __name__ == "__main__":
    unittest.main()
