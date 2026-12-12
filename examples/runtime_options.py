import argparse


def parse_run_options(default_solver=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, help="Limit the number of simulation steps.")
    parser.add_argument("--no-plot", action="store_true", help="Skip plotting and image output.")
    if default_solver is not None:
        parser.add_argument("--solver", default=default_solver, help="Solver to use.")
    options = parser.parse_args()
    if options.steps is not None and options.steps < 1:
        parser.error("--steps must be a positive integer")
    return options


def get_pic_steps(default_steps, requested_steps):
    return default_steps if requested_steps is None else min(default_steps, requested_steps)
