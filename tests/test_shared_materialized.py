"""The shared periodic modules must be materialized and match the pinned release.

They are not committed here: ``scripts/materialize_shared.py`` copies them out
of the ``_periodic_shared`` submodule. A clone that skipped
``git submodule update --init`` or the materialize step fails here with a clear
message instead of an import error deeper in the suite.
"""

import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PACKAGE_DIR = os.path.join(ROOT, "quantum_espresso_result_analyzer")
SHARED_DIR = os.path.join(ROOT, "_periodic_shared")
REQUIRED = ("cell_model.py", "elements.py", "cell_preview.py")
PINNED = "1.4.0"


def _read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


class TestSharedMaterialized(unittest.TestCase):
    def test_present(self):
        for name in REQUIRED:
            with self.subTest(name=name):
                self.assertTrue(
                    os.path.isfile(os.path.join(PACKAGE_DIR, name)),
                    f"{name} is missing. Run `git submodule update --init` then "
                    "`python scripts/materialize_shared.py`.",
                )

    def test_matches_the_pinned_release(self):
        if not os.path.isdir(os.path.join(SHARED_DIR, "periodic_shared")):
            self.skipTest("the _periodic_shared submodule is not checked out")
        version = _read(os.path.join(SHARED_DIR, "VERSION")).strip()
        self.assertEqual(version, PINNED)
        for name in REQUIRED:
            with self.subTest(name=name):
                canonical = _read(os.path.join(SHARED_DIR, "periodic_shared", name))
                self.assertEqual(_read(os.path.join(PACKAGE_DIR, name)), canonical)
                match = re.search(
                    r'^SHARED_MODULE_VERSION = "([^"]+)"', canonical, re.MULTILINE
                )
                self.assertIsNotNone(match)
                self.assertEqual(match.group(1), PINNED)


if __name__ == "__main__":
    unittest.main()
