"""Invalid solver and particle-type names must raise without killing Python.

Run each case in a subprocess so a regression to exit() or an OpenMP abort
fails the test rather than terminating the whole test runner.
"""
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

PARTICLE_SETUP = """
import numpy as np
from numba import cfunc
from pipic import consts, types
from pipic.ctypes import addressof

@cfunc(types.add_particles)
def density_profile(r, data_double, data_int):
    return 1.0

@cfunc(types.particle_loop)
def count_particles(r, p, w, id, data_double, data_int):
    data_double[0] += 1

sim = pipic.init(solver = "ec", nx = 16, xmin = 0.0, xmax = 1.0)
sim.add_particles(
    name = "electron",
    number = 32,
    charge = consts.electron_charge,
    mass = consts.electron_mass,
    temperature = 0.0,
    density = density_profile.address,
)
"""


class TestErrorPaths(unittest.TestCase):
    def run_in_subprocess(self, code, setup = ""):
        script = (
            "import pipic\nimport unittest\ncheck = unittest.TestCase()\n"
            + textwrap.dedent(setup)
            + textwrap.dedent(code)
            + '\nprint("Python continued after the error", flush = True)\n'
        )
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "2"
        with tempfile.TemporaryDirectory() as tmpdir:
            result = subprocess.run(
                [sys.executable, "-c", script],
                cwd = tmpdir,
                env = env,
                capture_output = True,
                text = True,
                timeout = 60,
            )
        details = f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        self.assertEqual(result.returncode, 0, msg = details)
        self.assertIn("Python continued after the error", result.stdout, msg = details)

    def test_unknown_solver_raises_value_error_and_allows_valid_initialization(self):
        self.run_in_subprocess("""
            with check.assertRaisesRegex(ValueError, "unknown solver 'missing_solver'"):
                pipic.init(solver = "missing_solver", nx = 16, xmin = 0.0, xmax = 1.0)
            sim = pipic.init(solver = "ec", nx = 16, xmin = 0.0, xmax = 1.0)
            check.assertEqual(sim.get_number_of_particles(), 0)
        """)

    def test_unknown_particle_type_raises_value_error_and_preserves_simulation(self):
        self.run_in_subprocess("""
            with check.assertRaisesRegex(ValueError, "unknown particle type name 'missing_type'"):
                sim.get_type_index("missing_type")
            check.assertEqual(sim.get_type_index("electron"), 0)
            check.assertGreater(sim.get_number_of_particles(), 0)
        """, setup = PARTICLE_SETUP)

    def test_unknown_particle_loop_type_is_rejected_before_serial_or_parallel_work(self):
        for use_omp in [False, True]:
            with self.subTest(use_omp = use_omp):
                self.run_in_subprocess(f"""
                    count = np.zeros(shape = (1,), dtype = np.double)
                    with check.assertRaisesRegex(ValueError, "unknown particle type name 'missing_type'"):
                        sim.particle_loop(
                            name = "missing_type",
                            handler = count_particles.address,
                            data_double = addressof(count),
                            use_omp = {use_omp},
                        )
                    check.assertEqual(count[0], 0)
                    for name in ["electron", "all"]:
                        count.fill(0)
                        sim.particle_loop(
                            name = name,
                            handler = count_particles.address,
                            data_double = addressof(count),
                            use_omp = False,
                        )
                        check.assertEqual(count[0], sim.get_number_of_particles())
                """, setup = PARTICLE_SETUP)


if __name__ == "__main__":
    unittest.main()
