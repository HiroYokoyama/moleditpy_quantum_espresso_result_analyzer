"""
tests/test_ui_audit_tools.py

The test tooling, the release workflow, the fixture sanitizer and the
command line: what the 2026-12 audit of the VASP analyzer (a copy of this
one) found in the files the two plugins share.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))


class TestHarnessLeavesNoQtStub(unittest.TestCase):
    """An isolated load must not leave a fake PySide6 behind for later imports."""

    def test_pyside6_restored(self):
        before = sys.modules.get("PySide6")
        gui_harness.load_isolated("tables")
        self.assertIs(sys.modules.get("PySide6"), before)


if __name__ == "__main__":
    unittest.main()
