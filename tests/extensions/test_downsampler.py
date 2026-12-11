"""Particle merging (extension downsampler_gonoskov2022).

Setup:  a warm 2D electron plasma with 100 macroparticles per cell, which the
        extension reduces to a few macroparticles per cell (cap = 15).
        The extension acts at every time step, so steps of zero length are used.
        The second step removes the particles that were emptied in the first one.
Expect: the number of macroparticles decreases by a large factor while total
        weight, total kinetic energy and total momentum stay the same.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types
from pipic.extensions import downsampler_gonoskov2022

from tests.helpers import get_particles

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

temperature = 1e-6 * mass * light_velocity**2
density = 1e18  # cm^-3
box_length = 1e-4  # cm
nx = ny = 8
particles_per_cell = 100


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


def moments(sim):
    """Return number of macroparticles, total weight, kinetic energy, momentum and sum of |p| * w."""
    _, p, w = get_particles(sim, "electron")
    active = w > 0
    p, w = p[active], w[active]
    gamma = np.sqrt(1 + np.sum(p**2, axis = 1) / (mass * light_velocity)**2)
    return (
        len(w),
        w.sum(),
        np.sum(w * (gamma - 1)) * mass * light_velocity**2,
        np.sum(w[:, None] * p, axis = 0),
        np.sum(w * np.linalg.norm(p, axis = 1)),
    )


class TestDownsampler(unittest.TestCase):
    def test_merging_reduces_particle_number_and_preserves_weight_energy_and_momentum(self):
        sim = pipic.init(
            solver = "ec", nx = nx, xmin = 0.0, xmax = box_length, ny = ny, ymin = 0.0, ymax = box_length
        )
        sim.set_rng_seed(1)
        sim.add_particles(
            name = "electron",
            number = nx * ny * particles_per_cell,
            charge = charge,
            mass = mass,
            temperature = temperature,
            density = density_profile.address,
        )
        sim.add_handler(
            name = downsampler_gonoskov2022.name,
            subject = "cells",
            handler = downsampler_gonoskov2022.handler(
                sim.ensemble_data(), sim.get_type_index("electron"), cap = 15
            ),
        )
        number0, weight0, energy0, momentum0, momentum_scale = moments(sim)

        for _ in range(2):
            sim.advance(time_step = 0.0, number_of_iterations = 1, use_omp = False)
        number1, weight1, energy1, momentum1, _ = moments(sim)

        self.assertLess(number1, number0 / 4)
        self.assertAlmostEqual(weight1 / weight0, 1.0, delta = 1e-10)
        self.assertAlmostEqual(energy1 / energy0, 1.0, delta = 1e-8)
        np.testing.assert_allclose(momentum1, momentum0, rtol = 0, atol = 1e-10 * momentum_scale)


if __name__ == "__main__":
    unittest.main()
