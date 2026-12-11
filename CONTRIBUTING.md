# Contributing to π-PIC

This guide describes the repository workflow; see the
[installation guide](docs/guides/INSTALLATION.rts) for compiler and system
dependencies.

## Set up and check your changes

From the repository root, create a focused branch and install the project in
editable mode:

```bash
python -m pip install -e ".[test]"
```

Run the test suite and the same Ruff check used by CI:

```bash
python -m unittest
python -m pip install ruff==0.4.8
python -m ruff check pipic
```

Ruff currently checks the `pipic` package; it does not check `src/`, `examples/`,
or `tests/`. If you change the Sphinx documentation, build it locally with:

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -b html docs docs/_build/html
```

## Adding a solver

1. Implement the solver using the interfaces described in the
   [solver guide](docs/guides/SOLVERS.rts).
2. Register its name in the central constructor in `src/pipic.h`.
3. Add the solver name to `SOLVERS` in `tests/test_pipic.py` and verify it with
   `examples/basic_example.py`, which accepts `--solver` for smoke tests.
4. Update the solver guide with its selection name, requirements, and limitations.

## Adding a built-in extension

1. Add the implementation under `pipic/extensions/` for Python or
   `src/extensions/<name>/` for C++.
2. Register the extension in `pipic/extensions/__init__.py`. The package build
   discovers C++ extension source directories under `src/extensions/`.
3. Add the runnable extension example under `examples/`. Scripts named
   `*_test.py` or `test_*.py` are smoke-tested directly from that directory;
   use `--steps` to keep test runs short and `--no-plot` to skip image output.
   Add a numerical check of what the extension does in `tests/extensions/`.
4. Document the extension's purpose, parameters, and usage in
   `docs/guides/EXTENSIONS.rts`; update `docs/EXTENSIONS.md` when appropriate.
   See the [extension development guide](docs/guides/EXTENSION_DEVELOPMENT.md)
   for the handler interface.

For an extension that remains out-of-tree, follow the applicable interface
documentation without registering it in the built-in package.

## Documentation layout

Sphinx publishes the `.rts` reference pages; Markdown guides are primarily
for readers browsing the repository on GitHub. Add developer workflow guides
as Markdown under `docs/guides/`, and add Sphinx reference pages as `.rts`
files linked from the relevant toctree. `INSTALLATION` and `EXTENSIONS` have
both formats, so keep each pair aligned when changing their shared content.

## Pull requests

Keep each pull request focused. Describe what changed, why it changed, and the
tests or documentation build you ran. Do not include generated build products.
