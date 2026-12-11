"""Propagation of a plane electromagnetic wave in vacuum.

Setup:  a linearly polarised wave E_y = B_z = A * sin(k * x) in a periodic box
        without particles.
Expect: the wave travels at the speed of light, E_y = A * sin(k * (x - c * t)),
        keeps its amplitude and polarisation, and its energy is conserved.
        Electromagnetic solvers only; the electrostatic solvers have no B field.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types

from tests.helpers import ELECTROMAGNETIC_SOLVERS, get_fields_1d

light_velocity = consts.light_velocity

box_length = 1.0  # cm
nx = 64
wave_number = 2 * np.pi / box_length
amplitude = 1.0  # statV/cm
time_step = 0.5 * (box_length / nx) / light_velocity
steps_per_transit = round(box_length / (light_velocity * time_step))


@cfunc(types.field_loop)
def set_initial_wave(ind, r, E, B, data_double, data_int):
    E[1] = amplitude * np.sin(wave_number * r[0])
    B[2] = amplitude * np.sin(wave_number * r[0])


def field_energy(E, B):
    return np.sum(E**2 + B**2) * (box_length / nx) / (8 * np.pi)


class TestVacuumWave(unittest.TestCase):
    def check_solver(self, solver):
        sim = pipic.init(solver = solver, nx = nx, xmin = 0.0, xmax = box_length)
        sim.field_loop(handler = set_initial_wave.address)
        x, E, B = get_fields_1d(sim, nx)
        initial_mode = 2 / nx * np.sum(E[:, 1] * np.exp(-1j * wave_number * x))
        initial_energy = field_energy(E, B)

        for quarter in range(1, 5):
            steps = steps_per_transit // 4
            sim.advance(time_step = time_step, number_of_iterations = steps, use_omp = False)
            x, E, B = get_fields_1d(sim, nx)
            mode = 2 / nx * np.sum(E[:, 1] * np.exp(-1j * wave_number * x))
            distance = light_velocity * time_step * steps * quarter

            # E_y ~ sin(k * (x - c * t)) means that the mode's phase is -k * c * t
            expected_mode = initial_mode * np.exp(-1j * wave_number * distance)
            self.assertAlmostEqual(abs(mode - expected_mode), 0.0, delta = 1e-6 * amplitude)
            self.assertAlmostEqual(field_energy(E, B) / initial_energy, 1.0, delta = 1e-6)
            np.testing.assert_allclose(E[:, 1], B[:, 2], atol = 1e-6 * amplitude)
            np.testing.assert_allclose(E[:, [0, 2]], 0.0, atol = 1e-6 * amplitude)
            np.testing.assert_allclose(B[:, [0, 1]], 0.0, atol = 1e-6 * amplitude)

    def test_wave_travels_at_light_velocity_without_changing_its_energy(self):
        for solver in ELECTROMAGNETIC_SOLVERS:
            with self.subTest(solver = solver):
                self.check_solver(solver)


if __name__ == "__main__":
    unittest.main()
