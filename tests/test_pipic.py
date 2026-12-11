import unittest
import subprocess
import sys
import os
import tempfile
import shutil
import warnings
from pipic import tools, types

TEST_SCRIPTS_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), 'test_scripts'))
EXAMPLES_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'examples'))
NO_ABSORBER_TEST = os.path.join(
    TEST_SCRIPTS_DIR,
    'test_extensions',
    'absorbing_boundaries',
    'test_absorbing_boundaries_with_plasma_no_ba.py',
)

EXAMPLE_FILES = [
    'basic_example.py',
    'basic_example_3d.py',
    'energy_conservation.py',
    'laser_solid_interaction.py',
    'plasma_oscillation.py',
]

def collect_extension_example_files(root_dir):
    """Return runnable extension examples from the canonical examples directory."""
    items = []
    for entry in sorted(os.scandir(root_dir), key=lambda e: e.name):
        if entry.is_file() and entry.name.endswith('_test.py'):
            items.append(entry.path)
        elif entry.is_file() and entry.name.startswith('test_') and entry.name.endswith('.py'):
            items.append(entry.path)
    return items


EXTENSION_EXAMPLE_FILES = collect_extension_example_files(EXAMPLES_DIR)

SOLVERS = [
    'electrostatic_1d',
    'electrostatic_1d_implicit',
    'ec',
    'ec2',
    'emc2',
    'fourier_boris',
]

PIC_ADVANCEMENTS_PER_TEST = 1


def make_script_test(filepath, test_prefix, extra_args=None, source_dir=EXAMPLES_DIR):
    """Return a test method that runs *filepath* and requires clean completion."""
    filename = os.path.basename(filepath)

    def test_method(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            # Copy all files from the script's source directory so relative
            # data files are available, then run in the clean temp dir.
            for f in os.listdir(source_dir):
                src = os.path.join(source_dir, f)
                if os.path.isfile(src):
                    shutil.copy2(src, tmpdir)
            command = [
                sys.executable,
                filepath,
                "--steps",
                str(PIC_ADVANCEMENTS_PER_TEST),
                "--no-plot",
            ]
            if extra_args:
                command.extend(extra_args)
            env = os.environ.copy()
            env["MPLBACKEND"] = "Agg"
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                cwd=tmpdir,
                env=env,
            )
            self.assertEqual(
                result.returncode, 0,
                msg=f"{filename} exited with code {result.returncode}:\n{result.stderr}",
            )
            print(result.returncode)
        # tmpdir and all created files are deleted here

    stem = os.path.splitext(filename)[0]
    test_method.__name__ = f'{test_prefix}{stem}'
    return test_method


class TestPipic(unittest.TestCase):
    def test_dummy(self):
        self.assertEqual(1 + 1, 2)

    def test_import_pipic(self):
        import pipic


class TestCallbackNames(unittest.TestCase):
    def test_handler_callback_is_a_deprecated_alias(self):
        with warnings.catch_warnings(record=True) as type_warnings:
            warnings.simplefilter("always")
            from pipic.types import handler_callback as legacy_type

        with warnings.catch_warnings(record=True) as tools_warnings:
            warnings.simplefilter("always")
            from pipic.tools import handler_callback as legacy_tool_type

        self.assertIs(types.cell_handler, legacy_type)
        self.assertIs(types.cell_handler, legacy_tool_type)
        self.assertTrue(type_warnings)
        self.assertTrue(tools_warnings)
        self.assertTrue(
            all(item.category is FutureWarning for item in type_warnings + tools_warnings)
        )


class TestExamples(unittest.TestCase):
    pass

for _filename in EXAMPLE_FILES:
    _filepath = os.path.join(EXAMPLES_DIR, _filename)
    _test_name = f'test_example_{os.path.splitext(_filename)[0]}'
    setattr(
        TestExamples,
        _test_name,
        make_script_test(_filepath, test_prefix='test_example_'),
    )


class TestExtensions(unittest.TestCase):
    pass


for _filepath in EXTENSION_EXAMPLE_FILES:
    _test_name = f'test_extension_{os.path.splitext(os.path.basename(_filepath))[0]}'
    setattr(
        TestExtensions,
        _test_name,
        make_script_test(_filepath, test_prefix='test_extension_'),
    )

setattr(
    TestExtensions,
    'test_absorbing_boundaries_with_plasma_no_ba',
    make_script_test(
        NO_ABSORBER_TEST,
        test_prefix='test_extension_',
        source_dir=os.path.dirname(NO_ABSORBER_TEST),
    ),
)


class TestSolvers(unittest.TestCase):
    pass


for _solver in SOLVERS:
    _test_name = f'test_solver_{_solver}'
    setattr(
        TestSolvers,
        _test_name,
        make_script_test(
            os.path.join(EXAMPLES_DIR, 'basic_example.py'),
            test_prefix='test_solver_',
            extra_args=['--solver', _solver],
        ),
    )


if __name__ == "__main__":
    unittest.main()
