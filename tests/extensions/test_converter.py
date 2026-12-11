"""Particle-type converter (extension x_converter_c).

Setup:  two electron types, "electron" and "electron1", and a conversion layer
        for "electron1". The extension acts at every time step, so a step of zero
        length is enough to test it without moving the particles.
Expect: all "electron1" weight inside the layer is moved to "electron" with its
        momentum preserved. Everything outside the layer stays "electron1".
        The total weight of both types is conserved.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types
from pipic.extensions import x_converter_c

from tests.helpers import get_particles, set_momentum

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

box_length = 1.0  # cm
nx = 16
density = 1e2  # cm^-3
layer_location = -0.25  # cm
layer_thickness = 0.125  # cm


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


def in_layer(x):
    return np.abs(x - layer_location) < 0.5 * layer_thickness


class TestConverter(unittest.TestCase):
    def test_particles_in_the_layer_change_type_and_keep_their_state(self):
        sim = pipic.init(solver = "ec", nx = nx, xmin = -box_length / 2, xmax = box_length / 2)
        sim.set_rng_seed(1)
        for name in ["electron", "electron1"]:
            sim.add_particles(
                name = name,
                number = 500,
                charge = charge,
                mass = mass,
                temperature = 0.0,
                density = density_profile.address,
            )
        sim.add_handler(
            name = x_converter_c.name,
            subject = "electron1",
            handler = x_converter_c.handler(
                location = layer_location,
                thickness = layer_thickness,
                typeTo = sim.get_type_index("electron"),
            ),
        )
        # only the converted particles carry momentum, which identifies them afterwards
        momentum = np.array([0.1, 0.02, 0.0]) * mass * light_velocity
        set_momentum(sim, "electron1", momentum)

        r_before, _, w_before = get_particles(sim, "electron1")
        weight_in_layer = w_before[in_layer(r_before[:, 0])].sum()
        weight_outside = w_before[~in_layer(r_before[:, 0])].sum()
        electron_weight_before = get_particles(sim, "electron")[2].sum()
        self.assertGreater(weight_in_layer, 0)
        self.assertGreater(weight_outside, 0)

        sim.advance(time_step = 0.0, number_of_iterations = 1, use_omp = False)

        r_new, p_new, w_new = get_particles(sim, "electron")
        r_old, _, w_old = get_particles(sim, "electron1")
        converted = np.linalg.norm(p_new, axis = 1) > 0
        relative = 1e-12
        self.assertAlmostEqual(w_new[converted].sum() / weight_in_layer, 1.0, delta = relative)
        self.assertTrue(np.all(in_layer(r_new[converted, 0])))
        np.testing.assert_allclose(p_new[converted], np.tile(momentum, (converted.sum(), 1)), rtol = relative)
        self.assertAlmostEqual(w_new.sum() / electron_weight_before - 1, weight_in_layer / electron_weight_before, delta = relative)
        self.assertAlmostEqual(w_old.sum() / weight_outside, 1.0, delta = relative)
        self.assertFalse(np.any(in_layer(r_old[w_old > 0, 0])))


if __name__ == "__main__":
    unittest.main()
