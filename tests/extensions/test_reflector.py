"""Reflecting layer (extensions x_reflector_c and x_reflector_py).

Setup:  cold electrons that all move in +x, with a thin reflecting layer in the
        middle of the box. The extension acts at every time step, so a step of
        zero length is enough to test it without moving the particles.
Expect: inside the layer p_x changes sign, p_y and p_z do not change. Particles
        outside the layer are not touched and no particle is lost.
        Particles that already move in -x are not affected at all.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types
from pipic.extensions import x_reflector_c, x_reflector_py

from tests.helpers import get_particles, set_momentum

mass = consts.electron_mass
charge = consts.electron_charge
light_velocity = consts.light_velocity

box_length = 1.0  # cm
nx = 16
density = 1e2  # cm^-3
layer_location = 0.1  # cm
layer_thickness = 0.2  # cm


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


def reflector_handler(extension):
    if extension is x_reflector_c:
        return dict(handler = x_reflector_c.handler(location = layer_location, thickness = layer_thickness))
    return dict(
        handler = x_reflector_py.handler(location = layer_location, thickness = layer_thickness),
        data_double = x_reflector_py.data_double(),
    )


def apply_reflector(extension, momentum):
    """Give all electrons the same momentum, let the extension act once, and return (r, p, w)."""
    sim = pipic.init(solver = "ec", nx = nx, xmin = -box_length / 2, xmax = box_length / 2)
    sim.set_rng_seed(1)
    sim.add_particles(
        name = "electron",
        number = 500,
        charge = charge,
        mass = mass,
        temperature = 0.0,
        density = density_profile.address,
    )
    sim.add_handler(name = extension.name, subject = "electron", **reflector_handler(extension))
    set_momentum(sim, "electron", momentum)
    initial_weight = get_particles(sim, "electron")[2].sum()
    sim.advance(time_step = 0.0, number_of_iterations = 1, use_omp = False)
    r, p, w = get_particles(sim, "electron")
    return r, p, w, initial_weight


class TestReflector(unittest.TestCase):
    extensions = [x_reflector_c, x_reflector_py]

    def test_only_particles_in_the_layer_that_move_in_plus_x_are_reflected(self):
        momentum = np.array([0.3, 0.2, 0.1]) * mass * light_velocity
        for extension in self.extensions:
            with self.subTest(extension = extension.name):
                r, p, w, initial_weight = apply_reflector(extension, momentum)
                x = r[:, 0]
                inside = np.abs(x - layer_location) < 0.5 * layer_thickness

                self.assertGreater(inside.sum(), 0)
                self.assertGreater((~inside).sum(), 0)
                np.testing.assert_allclose(p[inside, 0], -momentum[0], rtol = 1e-12)
                np.testing.assert_allclose(p[~inside, 0], momentum[0], rtol = 1e-12)
                np.testing.assert_allclose(p[:, 1], momentum[1], rtol = 1e-12)
                np.testing.assert_allclose(p[:, 2], momentum[2], rtol = 1e-12)
                self.assertAlmostEqual(w.sum() / initial_weight, 1.0, places = 12)

    def test_particles_moving_in_minus_x_pass_the_layer_unchanged(self):
        momentum = np.array([-0.3, 0.2, 0.1]) * mass * light_velocity
        for extension in self.extensions:
            with self.subTest(extension = extension.name):
                _, p, _, _ = apply_reflector(extension, momentum)
                np.testing.assert_allclose(p, np.tile(momentum, (len(p), 1)), rtol = 1e-12)


if __name__ == "__main__":
    unittest.main()
