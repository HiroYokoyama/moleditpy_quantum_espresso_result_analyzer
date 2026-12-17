#!/usr/bin/env python3
"""CI-faithful test runner.

Runs the suite the way CI does: with third-party pytest plugin autoload
disabled. CI installs no Qt binding, so the module-level PySide6 stubs the tests
rely on engage cleanly. Locally, an installed pytest-qt otherwise imports a real
PySide6 during collection, which defeats those stubs and produces spurious
failures/segfaults (real sip QDialog rejecting MagicMock args, etc.). Disabling
autoload keeps local runs matching CI regardless of what is installed.

Usage:
    python run_tests.py                # run the whole suite
    python run_tests.py -k parser      # forward any args to pytest
    python run_tests.py tests/test_parser.py -v
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


#: Options whose value may follow as the next argument, which is no test path.
_VALUE_OPTIONS = {
    "-k", "-m", "-p", "-o", "-c", "-W", "--ignore", "--ignore-glob", "--deselect",
    "--rootdir", "--confcutdir", "--basetemp", "--cov", "--cov-report",
}  # fmt: skip


def pytest_args(argv):
    """*argv* with tests/ added unless it names a test path of its own.

    Without a path pytest collects from the repository root, which includes
    the shared submodule's suite (it needs a real PySide6).
    """
    names_path = False
    previous = ""
    for arg in argv:
        if (
            not arg.startswith("-")
            and previous not in _VALUE_OPTIONS
            and (ROOT / arg.split("::")[0]).exists()
        ):
            names_path = True
        previous = arg
    return list(argv) if names_path else [*argv, "tests/"]


if __name__ == "__main__":
    os.environ["PYTEST_DISABLE_PLUGIN_AUTOLOAD"] = "1"
    raise SystemExit(
        subprocess.call(
            [sys.executable, "-m", "pytest", *pytest_args(sys.argv[1:])], cwd=ROOT
        )
    )
