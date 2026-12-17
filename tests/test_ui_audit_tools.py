"""
tests/test_ui_audit_tools.py

The test tooling, the release workflow, the fixture sanitizer and the
command line: what the 2026-12 audit of the VASP analyzer (a copy of this
one) found in the files the two plugins share.
"""

import importlib.util
import os
import sys
import tempfile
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


def _load_gif_export():
    spec = importlib.util.spec_from_file_location(
        "qe_ui_audit_gif_export",
        os.path.join(_ROOT, "quantum_espresso_result_analyzer", "gif_export.py"),
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _stored_delays(path):
    """Per-frame delays (centiseconds) read from the Graphic Control Extensions."""
    with open(path, "rb") as f:
        raw = f.read()
    delays, i = [], 0
    while True:
        i = raw.find(b"\x21\xf9\x04", i)
        if i < 0:
            return delays
        delays.append(int.from_bytes(raw[i + 4 : i + 6], "little"))
        i += 8


class TestGifFrameDelay(unittest.TestCase):
    """A delay under 2 cs plays at 10 cs in browsers: 51-60 FPS played at 10 FPS."""

    def setUp(self):
        self.gif = _load_gif_export()
        if not self.gif.HAS_PIL:
            self.skipTest("Pillow is not installed")
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def delays(self, fps):
        image = self.gif.Image
        frames = [image.new("RGB", (8, 8), (40 * i, 0, 0)) for i in range(3)]
        path = os.path.join(self.tmp.name, f"{fps}.gif")
        self.gif.encode_frames_to_gif(frames, path, fps, False, False)
        return set(_stored_delays(path))

    def test_delays(self):
        # 1/fps rounded to whole centiseconds, never under 2 cs.
        for fps, centiseconds in ((10, 10), (15, 7), (25, 4), (50, 2), (51, 2), (60, 2)):
            with self.subTest(fps=fps):
                self.assertEqual(self.delays(fps), {centiseconds})


if __name__ == "__main__":
    unittest.main()
