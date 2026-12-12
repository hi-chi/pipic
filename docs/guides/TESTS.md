# Unit test guide
The following document provides a guide for unit testing $\pi$-PIC in order to maintain correctness during development.

## How to run
In order to be able to run the tests, the project must first be built (because the binaries must be compiled). To do this, simply start by installing the local project
```
pip install .
```
after which unit tests can be run by writing
```
python -m unittest
```
while standing in the project root folder. This utilises the [unittest](https://docs.python.org/3/library/unittest.html) package, which is part of Python's standard library.

The above command will automatically run python tests from reachable subpackages (any directory with an `__init__.py`), such as `tests/`, with files matching the pattern `test*.py`.

## Creating unit tests
Tests are made by creating a class that inherits from `unittest.TestCase`. Each member function that matches the pattern `test*()` will be run, and is considered to be _one_ test. For more detailed guides, see links below.

## Test layout
```
tests/
├── test_pipic.py        runs the scripts in examples/ (execution checks, see below)
├── test_error_paths.py   invalid solver/type names raise ValueError without terminating Python
├── helpers.py           small diagnostics shared by the tests below (read particles and fields)
├── physics/             controlled benchmarks with known analytical answers
│   ├── test_free_streaming.py        particles move at v = p / (m * gamma) without forces
│   ├── test_magnetic_gyration.py     gyrofrequency, momentum magnitude, second-order accuracy
│   ├── test_plasma_oscillation.py    frequency omega_p of a cold plasma, for all solvers
│   ├── test_vacuum_wave.py           speed of light, amplitude and energy of a plane wave
│   └── test_energy_conservation.py   kinetic + field energy in a warm plasma
└── extensions/          what each built-in extension does to the particles
    ├── test_reflector.py             x_reflector_c and x_reflector_py
    ├── test_converter.py             x_converter_c
    └── test_downsampler.py           downsampler_gonoskov2022
```
Each file starts with a short description of its setup and what is expected.
The tests use fixed random seeds and serial execution (`use_omp = False`). Tolerances
are set at least a factor of 10 above the error measured for the current solvers,
so a failure indicates a real change in behaviour rather than noise.

## Physical tests and execution checks
The tests in `tests/physics/` and `tests/extensions/` check numbers: they compare
the simulated result against an analytical or conserved quantity.
Note that the electrostatic solvers are non-relativistic ($v = p/m$) and have no
magnetic field, so they are only included where that is meaningful.

The tests in `tests/test_pipic.py` run the standalone scripts in `examples/` directly with
`--steps 1 --no-plot`, in a temporary working directory. These are basic execution
checks (often called "smoke tests"): they check that a short simulation completes
without errors, but do not check numerical accuracy or physical consistency.
Keep testable example scripts self-contained and ensure their `--no-plot` path
still performs the simulation and diagnostics without importing Matplotlib.

The error-path tests run in subprocesses and require both a caught `ValueError`
and successful execution afterwards. They cover unknown solver names,
`get_type_index` with an unknown particle type, and unknown types passed to
`particle_loop` with `use_omp = False` and `True`. Other C++ error paths are not
covered by this guarantee.

## Adding a physical test
1. Choose a case with a known answer (an analytical result or a conserved quantity).
2. Keep the system small; use a low density when self-fields should be negligible
   and a step of length zero when only an extension should act.
3. Use `helpers.get_particles`, `helpers.set_momentum` and `helpers.get_fields_1d`
   to read and prepare the state, with `use_omp = False` and a fixed seed.
4. Derive the tolerance from the numerical method (or measure it and keep a margin) and
   write it down in the test.

## Links
For guides, see _e.g._:
- https://www.browserstack.com/guide/unit-testing-python
