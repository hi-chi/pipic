"""Small diagnostics shared by the physics and extension tests.

All quantities are in CGS units, as in the rest of pi-PIC.
"""
import numpy as np
from numba import carray, cfunc
from pipic import types
from pipic.ctypes import addressof


@cfunc(types.particle_loop)
def _record_particle(r, p, w, id, data_double, data_int):
    count = carray(data_int, (1,), dtype=np.intc)
    data = carray(data_double, (1 << 24,), dtype=np.double)
    k = count[0]
    data[7 * k + 0] = r[0]
    data[7 * k + 1] = r[1]
    data[7 * k + 2] = r[2]
    data[7 * k + 3] = p[0]
    data[7 * k + 4] = p[1]
    data[7 * k + 5] = p[2]
    data[7 * k + 6] = w[0]
    count[0] = k + 1


@cfunc(types.particle_loop)
def _assign_momentum(r, p, w, id, data_double, data_int):
    p[0] = data_double[0]
    p[1] = data_double[1]
    p[2] = data_double[2]


@cfunc(types.field_loop)
def _record_field(ind, r, E, B, data_double, data_int):
    data = carray(data_double, (1 << 20,), dtype=np.double)
    k = 7 * ind[0]
    data[k + 0] = r[0]
    data[k + 1] = E[0]
    data[k + 2] = E[1]
    data[k + 3] = E[2]
    data[k + 4] = B[0]
    data[k + 5] = B[1]
    data[k + 6] = B[2]


ELECTROSTATIC_SOLVERS = ["electrostatic_1d", "electrostatic_1d_implicit"]
ELECTROMAGNETIC_SOLVERS = ["ec", "ec2", "emc2", "fourier_boris"]
ALL_SOLVERS = ELECTROSTATIC_SOLVERS + ELECTROMAGNETIC_SOLVERS


def get_particles(sim, name):
    """Return (r, p, w) of one particle type; r and p have shape (N, 3), w has shape (N,)."""
    capacity = sim.get_number_of_particles()
    data = np.zeros(shape = (capacity, 7), dtype = np.double)
    count = np.zeros(shape = (1,), dtype = np.intc)
    sim.particle_loop(
        name = name,
        handler = _record_particle.address,
        data_double = addressof(data),
        data_int = addressof(count),
    )
    n = count[0]
    return data[:n, 0:3].copy(), data[:n, 3:6].copy(), data[:n, 6].copy()


def set_momentum(sim, name, momentum):
    """Give every particle of one type the same momentum (px, py, pz)."""
    data = np.array(momentum, dtype = np.double)
    sim.particle_loop(name = name, handler = _assign_momentum.address, data_double = addressof(data))


def get_fields_1d(sim, nx):
    """Return x, E and B on the nx grid nodes of a 1D simulation (E and B have shape (nx, 3))."""
    data = np.zeros(shape = (nx, 7), dtype = np.double)
    sim.field_loop(handler = _record_field.address, data_double = addressof(data))
    return data[:, 0].copy(), data[:, 1:4].copy(), data[:, 4:7].copy()
