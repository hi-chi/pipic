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

The simulation tests run the standalone scripts in `examples/` directly with
`--steps 1 --no-plot`, in a temporary working directory. These are basic execution
checks (often called "smoke tests"): they check that a short simulation completes
without errors, but do not check numerical accuracy or physical consistency.
Keep testable example scripts self-contained and ensure their `--no-plot` path
still performs the simulation and diagnostics without importing Matplotlib.

## Links
For guides, see _e.g._:
- https://www.browserstack.com/guide/unit-testing-python
