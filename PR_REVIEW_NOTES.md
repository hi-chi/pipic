# PR review notes

This document maps the original review to the changes made in this branch.
Original issue text is quoted below; its line numbers and descriptions refer to
the repository before these changes, not necessarily the current checkout.

This is a local, untracked handover document. It has not been staged or committed
and will not accompany a push unless explicitly added to Git.

## Summary

| Original concern | Status | Main locations |
|---|---|---|
| C++ errors terminate Python | Partly addressed; unknown solver/type names now raise `ValueError` | [pipic.h](src/pipic.h), [ensemble.h](src/ensemble.h), [error-path tests](tests/test_error_paths.py) |
| Execution-only tests | Quantitative benchmarks added; execution checks retained | [physics tests](tests/physics/), [extension tests](tests/extensions/) |
| Duplicate test/example scripts | Consolidated; one distinct test-only control retained | [test runner](tests/test_pipic.py), [examples](examples/), [remaining control](tests/test_scripts/test_extensions/absorbing_boundaries/test_absorbing_boundaries_with_plasma_no_ba.py) |
| Stale CMake build | Deferred for maintainer review | [CMakeLists.txt](src/CMakeLists.txt) |
| Platform metadata | Corrected and support limitations stated | [pyproject.toml](pyproject.toml), [README](README.md) |
| Mixed documentation and orphaned pages | Layout explained; formats and existing Sphinx navigation retained | [CONTRIBUTING](CONTRIBUTING.md), [Sphinx index](docs/index.rts) |
| Version inconsistencies | Sphinx version now derived from Git; local release notes updated | [conf.py](docs/conf.py), [release notes](docs/RELEASES.md) |
| Missing contribution guidance | Added | [CONTRIBUTING](CONTRIBUTING.md) |
| Hard-coded solver dispatch | Limitation documented; architecture unchanged | [solver guide](docs/guides/SOLVERS.rts), [CONTRIBUTING](CONTRIBUTING.md) |
| Unenforced Ruff | Enforced for the Python package, not examples/tests/C++ | [CI](.github/workflows/ci.yml), [development guide](docs/guides/DEVELOPMENT.md) |
| Output artifact and legacy callback names | Artifact removed; deprecated aliases preserved for compatibility | [example data](examples/data/), [callback types](pipic/types/callbacks.py) |

## 1. C++ error paths terminate the Python process (`exit(0)` / `exit(-1)`)

### Original issue

> **Fatal errors call `exit()`:** `src/pipic.h:51` (unknown solver name) and `src/ensemble.h:34,48` (unassigned `randGen`) call `exit(0)`; `src/ensemble.h:857` (unknown particle type in `getTypeIndex`) calls `exit(-1)`. Calling `exit()` inside a Python extension abruptly kills the host Python interpreter or Jupyter kernel with no Python exception or traceback. Worse, `exit(0)` returns exit status `0` (success), which silently misleads shell scripts and CI checks (including `tests/test_pipic.py`, which only asserts `returncode == 0`).

**Partly addressed.** Unknown solver names in [pipic.h](src/pipic.h) and unknown
particle types in [ensemble.h](src/ensemble.h) now throw `std::invalid_argument`,
which pybind11 translates to Python `ValueError`. Existing error logging remains.
Particle-loop type validation was moved before the OpenMP region: allowing a C++
exception to escape a parallel region would not safely return it to Python.

[Regression tests](tests/test_error_paths.py) cover invalid solver initialization,
`get_type_index`, and `particle_loop` with both OpenMP settings. Each runs in a
subprocess and checks that Python catches `ValueError` and continues to use the
simulation or initialize a valid one. A completion marker catches the former
`exit(0)` behaviour, which a return-code check alone missed. The tests failed
against the old binary and passed after rebuilding.

**Intentionally deferred:** the RNG consistency checks in
[ensemble.h](src/ensemble.h) and [services.h](src/services.h) still terminate the
process. They require separate consideration of thread-local RNG setup and
parallel execution, not a blanket replacement of `exit()` with `throw`.
Other termination paths in [fourier_solver.h](src/fourier_solver.h),
[downsampler](src/extensions/downsampler_gonoskov2022/downsampler_gonoskov2022.cpp),
and [focused pulse](src/extensions/focused_pulse/focused_pulse.cpp), as well as
printed-error/silent-return paths, were outside the agreed fix.

## 2. Test suite lacks quantitative assertions and duplicates `examples/`

### Original issue: execution-only checks

> **1-step smoke checks only:** `tests/test_pipic.py:44` hard-codes `PIC_ADVANCEMENTS_PER_TEST = 1` and only verifies `result.returncode == 0` (`tests/test_pipic.py:69`). There are no assertions on numerical outputs, conservation laws, or solver accuracy, so numerical regressions pass CI undetected.

**Addressed by adding a separate quantitative layer**, not by removing the
existing short example execution checks:

- [Free streaming](tests/physics/test_free_streaming.py): periodic particle
  motion, momentum and weight; non-relativistic velocity for the electrostatic
  solvers and relativistic velocity for electromagnetic solvers.
- [Magnetic gyration](tests/physics/test_magnetic_gyration.py): rotation direction,
  momentum magnitude, gyro-period, and timestep refinement for applicable
  Boris-type methods.
- [Cold plasma oscillation](tests/physics/test_plasma_oscillation.py): signed
  field-mode frequency and amplitude for all six solvers.
- [Vacuum wave](tests/physics/test_vacuum_wave.py): phase propagation, polarization,
  amplitude and field energy for the four electromagnetic solvers.
- [Closed-system energy](tests/physics/test_energy_conservation.py): kinetic plus
  field energy over five plasma periods, with nontrivial exchange and
  solver-specific tolerances.
- [Extension checks](tests/extensions/): reflector activation and unaffected
  controls, weighted species conversion, and downsampling with weight, energy
  and momentum preservation.

The tests use small controlled setups, CGS quantities, serial execution and
fixed seeds where applicable. These are regression benchmarks, not comprehensive
solver certification or proof of cross-platform reproducibility.
[Shared diagnostics](tests/helpers.py) avoid duplicating whole examples.
See the [test guide](docs/guides/TESTS.md) for the layout and execution commands.

**Limitations:** quantitative absorber and moving-window checks are deferred.
Focused-pulse, laser-solid and QED examples retain execution checks only.
Downsampler CIC preservation is not asserted. The energy benchmark permits
5% drift for explicit `electrostatic_1d` and `fourier_boris`, and `1e-5` for the
other four solvers; these thresholds should receive scientific review.

### Original issue: duplicated scripts

> **Duplicated scripts:** `tests/test_scripts/examples/`, `tests/test_scripts/test_extensions/`, and `tests/test_scripts/test_solvers/` mirror scripts already in `examples/`. Maintaining parallel copies creates ongoing drift between examples and tests.

**Addressed.** Removed 18 duplicate test scripts and the separate solver-selection
example. [The runner](tests/test_pipic.py) now executes standalone
[examples](examples/) with `--steps 1 --no-plot` in temporary working directories.
[Runtime options](examples/runtime_options.py) provide the shared CLI;
[basic_example.py](examples/basic_example.py) accepts `--solver`.

The [no-absorber plasma control](tests/test_scripts/test_extensions/absorbing_boundaries/test_absorbing_boundaries_with_plasma_no_ba.py)
was retained because it is distinct. New quantitative benchmarks are intentionally
separate controlled tests, not copies of application scripts.
The cap applies to outer script iterations, which need not equal actual PIC
advances. Default interactive plotting remains available.

## 3. Build system and platform metadata inconsistencies

### Original issue: CMake

> **Broken/stale `src/CMakeLists.txt`:** `setup.py` builds `_pipic` and all `src/extensions/*`, whereas `src/CMakeLists.txt` sets `cmake_minimum_required(VERSION 3.5)` (rejected by CMake 4.x), calls `add_subdirectory(pybind11)` (which does not exist in `src/`), and omits all extensions. Despite this, `README.md` still directs users to CMake installation instructions.

**Deferred by agreement.** [The CMake file](src/CMakeLists.txt) and CMake
installation instructions remain unchanged. The validated build path is
the setuptools/pip build defined in [setup.py](setup.py), not CMake.
The PR should not claim to resolve this item.

### Original issue: platform support

> **Inaccurate platform metadata:** `pyproject.toml:20` lists `Operating System :: OS Independent`, while `.github/workflows/ci.yml` only tests Linux and macOS, `cibuildwheel` skips `*-macosx_x86_64`, and macOS `numba` is restricted to `arm64`. Windows and Intel macOS support status is not stated in `README.md`.

**Addressed as metadata/documentation, not new platform support.**
[pyproject.toml](pyproject.toml) now names Linux and macOS and includes Intel macOS
Numba dependency markers. [README](README.md) and both installation guides
([Markdown](docs/guides/INSTALLATION.md), [Sphinx](docs/guides/INSTALLATION.rts))
describe Linux x86_64/Apple Silicon wheels, lack of native Windows/Intel macOS CI
coverage and wheels, WSL, and the possibility of Intel Mac source builds.
No Windows or Intel macOS certification was performed locally.

## 4. Fragmented documentation and out-of-sync versions

### Original issue: formats and navigation

> **Mixed doc formats and orphaned Sphinx pages:** `docs/` mixes Markdown guides (`docs/guides/*.md`) and Sphinx sources using a non-standard `.rts` extension (`docs/conf.py:33`, `source_suffix = '.rts'`), with duplicate guides (`INSTALLATION.md` vs. `INSTALLATION.rts`). `docs/index.rts` only lists three guides (`INSTALLATION`, `GETTING_STARTED`, `CODE_ARCHITECTURE`), leaving `ENSEMBLE.rts`, `EXTENSIONS.rts`, `PYTHON_INTERFACE.rts`, `SOLVERS.rts`, and all `.md` guides excluded from the Sphinx build.

**Partly addressed, deliberately minimally.** [CONTRIBUTING](CONTRIBUTING.md)
explains the split between GitHub-facing Markdown and Sphinx reference sources.
Paired installation and extension guides now cross-link, with instructions to
keep shared content aligned.

The `.rts` suffix, both formats, and the three-entry
[Sphinx toctree](docs/index.rts) remain. Other Sphinx sources may be processed
without being reachable through that toctree; Markdown is not configured as
Sphinx input. This PR clarifies the arrangement rather than fixing all navigation
or eliminating duplicated documentation.

### Original issue: versions

> **Out-of-sync version metadata:** `docs/conf.py:18-19` hard-codes `release = '1.0'` and `version = '1.0.0'` even though `pyproject.toml` uses `setuptools_scm`. Meanwhile, git is tagged at `v1.3` and `README.md` highlights `v1.3`, while GitHub Releases stops at `v1.2`.

**Sphinx version fixed; release publishing remains a maintainer task.**
[conf.py](docs/conf.py) derives its version from Git through `setuptools_scm`;
[documentation dependencies](docs/requirements.txt) include that package.
[Local release notes](docs/RELEASES.md) describe v1.3.
No GitHub Release or new Git tag was created, and the current remote Releases
state was not rechecked during the local audit. README's v1.3 section is a
historical release highlight, not the dynamically generated package version.

### Original issue: contributor workflow

> **Missing contributor workflow documentation:** There is no `CONTRIBUTING.md`. `docs/guides/DEVELOPMENT.md` is a generic tooling overview—and references `.clang-format` and `.clang-tidy` files that do not exist in the repo—rather than documenting how to add, test, or document a solver or extension.

**Addressed.** Added [CONTRIBUTING](CONTRIBUTING.md), linked from
[README](README.md), covering editable installation, checks, solver registration,
extension integration, documentation and PRs. Corrected
[DEVELOPMENT](docs/guides/DEVELOPMENT.md) to state that clang-format/clang-tidy
configuration and C++ lint enforcement are absent.
[Extension-development guidance](docs/guides/EXTENSION_DEVELOPMENT.md) was aligned
with the current API.

## 5. Extensibility and repository hygiene

### Original issue: solver dispatch

> **Hard-coded solver dispatch:** Extensions can be developed and compiled out-of-tree via function handles, whereas solvers are hard-coded as a chain of `if (solverName == ...)` in `src/pipic.h:45-50`, requiring modifications to core headers to add a solver.

**Documented, not redesigned.** [The solver guide](docs/guides/SOLVERS.rts) and
[CONTRIBUTING](CONTRIBUTING.md) explain the required central registration.
No plugin registry or out-of-tree solver loading was introduced.

### Original issue: linting

> **Unenforced linting:** `ruff` is configured in `pyproject.toml` (with `examples/` and `tests/` excluded), noted as unenforced in `docs/guides/DEVELOPMENT.md`, and never run in `.github/workflows/ci.yml`.

**Addressed within the existing scope.** [CI](.github/workflows/ci.yml) runs
Ruff 0.4.8 against `pipic`, and [DEVELOPMENT](docs/guides/DEVELOPMENT.md) documents
the command. Examples, tests and C++ remain outside this CI lint scope.
This does not introduce repository-wide autoformatting.

### Original issue: artifacts and names

> **Leftover artifacts and legacy names:** `examples/res_.npy` is a binary output artifact tracked in git, and `pipic/types/callbacks.py` (along with `handler_callback`) still uses the legacy `callbacks` naming after the other `*_callback` names were deprecated.

**Addressed with compatibility preserved.** The old artifact path was removed;
the deliberately retained [laser-solid reference array](examples/data/laser_solid_interaction_reference.npy)
is named as reference data and is the explicit NumPy-data exception in
[.gitignore](.gitignore).

[Callback types](pipic/types/callbacks.py) expose `cell_handler`, while
`handler_callback` remains a deprecated alias with a `FutureWarning`, including
through [types](pipic/types/__init__.py) and [tools](pipic/tools.py).
The module name `callbacks.py` is retained; no breaking module rename was made.
[The alias test](tests/test_pipic.py) checks compatibility and warnings.

## Additional small fixes and validation

- Fixed a missing comma in [extensions.__all__](pipic/extensions/__init__.py),
  which previously broke `from pipic.extensions import *`.
- Added generated simulation logs to [.gitignore](.gitignore).
- At the time this note was written, these two audit fixes were still uncommitted.
- The editable setuptools build succeeded after the C++ changes.
- Latest complete local run: **43 tests passed in about 92 seconds**.
- `ruff check pipic` passed.
- Sphinx HTML build completed with an inline-strong markup warning in
  [PYTHON_INTERFACE.rts](docs/guides/PYTHON_INTERFACE.rts). It was not a
  warning-free build.
- These are local Linux results, not a substitute for the PR's Linux/macOS CI.

## Suggested review order and follow-up

1. Review the small exception/OpenMP changes in [pipic.h](src/pipic.h) and
   [ensemble.h](src/ensemble.h), together with [their tests](tests/test_error_paths.py).
2. Review the physical assumptions, diagnostic normalization, time horizons and
   tolerances in [physics](tests/physics/) and [extension](tests/extensions/) tests.
3. Review [the example runner](tests/test_pipic.py),
   [runtime options](examples/runtime_options.py), and example changes/deletions.
4. Review documentation, metadata and CI changes using the mapping above.

An exploratory run reported `emc2` crashes for a low-density gyration setup with
strong uniform magnetic fields (roughly 200 G and above in that particular
configuration). The committed benchmark uses 10 G. This is a separate,
unresolved observation, not an established universal field threshold or a
diagnosed root cause; it merits an isolated reproducer and maintainer investigation.

The retained execution checks and new benchmarks do not exhaust the possible
numerical regressions. CMake repair, remaining fatal error paths, comprehensive
Sphinx navigation and additional application-level benchmarks remain follow-ups.
