"""Small-amplitude oscillation of a cold electron plasma.

Setup:  cold, uniform electrons with a sinusoidal initial electric field
        E_x = E_0 * sin(k * x) in a periodic box.
Expect: the field mode oscillates as E_0 * cos(omega_p * t) with the plasma
        frequency omega_p = sqrt(4 * pi * n * e^2 / m), without growth or damping.

The frequency is measured from the last zero crossing of the oscillation, which
is the most precise estimate over the few periods that are simulated.
"""
import unittest

import numpy as np
import pipic
from numba import cfunc
from pipic import consts, types

from tests.helpers import ALL_SOLVERS, get_fields_1d

mass = consts.electron_mass
charge = consts.electron_charge

density = 1e18  # cm^-3
plasma_frequency = np.sqrt(4 * np.pi * density * charge**2 / mass)
plasma_period = 2 * np.pi / plasma_frequency
box_length = 2e-5  # cm
nx = 64
wave_number = 2 * np.pi / box_length
field_amplitude = 4 * np.pi * density * abs(charge) * 0.05 / wave_number  # 5% density modulation
time_step = plasma_period / 64
periods = 3


@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return density


@cfunc(types.field_loop)
def set_initial_field(ind, r, E, B, data_double, data_int):
    E[0] = field_amplitude * np.sin(wave_number * r[0])


def mode_amplitude(sim):
    """Complex amplitude of the E_x Fourier mode that was initially excited."""
    x, E, _ = get_fields_1d(sim, nx)
    return 2 / nx * np.sum(E[:, 0] * np.exp(-1j * wave_number * x))


def oscillation_history(solver):
    """Return times and E_x mode amplitude divided by its initial value."""
    sim = pipic.init(solver = solver, nx = nx, xmin = -box_length / 2, xmax = box_length / 2)
    sim.set_rng_seed(1)
    sim.add_particles(
        name = "electron",
        number = 200 * nx,
        charge = charge,
        mass = mass,
        temperature = 0.0,
        density = density_profile.address,
    )
    sim.field_loop(handler = set_initial_field.address)

    initial_amplitude = mode_amplitude(sim)
    steps = round(periods * plasma_period / time_step)
    times = time_step * np.arange(steps + 1)
    ratio = np.ones(steps + 1)
    for step in range(1, steps + 1):
        sim.advance(time_step = time_step, number_of_iterations = 1, use_omp = False)
        ratio[step] = (mode_amplitude(sim) / initial_amplitude).real
    return times, ratio


def measure_frequency(times, ratio):
    """Frequency from the last zero crossing, where cos(omega * t) = 0 at omega * t = pi / 2 + j * pi."""
    crossings = np.where(ratio[:-1] * ratio[1:] < 0)[0]
    last = crossings[-1]
    fraction = ratio[last] / (ratio[last] - ratio[last + 1])
    crossing_time = times[last] + fraction * (times[last + 1] - times[last])
    return (np.pi / 2 + np.pi * (len(crossings) - 1)) / crossing_time


class TestPlasmaOscillation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.histories = {solver: oscillation_history(solver) for solver in ALL_SOLVERS}

    def test_oscillation_frequency_matches_plasma_frequency(self):
        for solver in ALL_SOLVERS:
            with self.subTest(solver = solver):
                times, ratio = self.histories[solver]
                frequency = measure_frequency(times, ratio)
                self.assertAlmostEqual(frequency / plasma_frequency, 1.0, delta = 0.01)

    def test_oscillation_amplitude_neither_grows_nor_decays(self):
        for solver in ALL_SOLVERS:
            with self.subTest(solver = solver):
                _, ratio = self.histories[solver]
                self.assertAlmostEqual(ratio.max(), 1.0, delta = 0.02)
                self.assertAlmostEqual(ratio.min(), -1.0, delta = 0.02)


if __name__ == "__main__":
    unittest.main()
