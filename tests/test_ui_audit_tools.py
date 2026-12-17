"""
tests/test_ui_audit_tools.py

The test tooling, the release workflow, the fixture sanitizer and the
command line: what the 2026-12 audit of the VASP analyzer (a copy of this
one) found in the files the two plugins share.
"""

import contextlib
import importlib.util
import io
import json
import os
import subprocess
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


def _load_run_tests():
    spec = importlib.util.spec_from_file_location(
        "qe_ui_audit_run_tests", os.path.join(_ROOT, "run_tests.py")
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestRunTestsKeepsToTests(unittest.TestCase):
    """Any option used to drop tests/, so pytest collected the submodule's suite."""

    def setUp(self):
        self.args = _load_run_tests().pytest_args

    def test_options_only(self):
        self.assertEqual(self.args(["-k", "parser"]), ["-k", "parser", "tests/"])
        self.assertEqual(self.args(["-q"]), ["-q", "tests/"])
        self.assertEqual(self.args([]), ["tests/"])

    def test_option_value_that_is_a_path(self):
        argv = ["--ignore", "tests/test_windows.py", "-q"]
        self.assertEqual(self.args(argv), [*argv, "tests/"])

    def test_explicit_paths_are_kept(self):
        for argv in (["tests/test_cli.py", "-v"], ["tests/test_cli.py::TestParseJson"]):
            with self.subTest(argv=argv):
                self.assertEqual(self.args(argv), argv)


def _run_blocks(path):
    """The text of every ``run:`` script of a workflow file, by its indentation."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().splitlines()
    blocks, current, indent = [], None, 0
    for line in lines:
        stripped = line.lstrip()
        depth = len(line) - len(stripped)
        if current is not None and stripped and depth <= indent:
            blocks.append("\n".join(current))
            current = None
        if current is not None:
            current.append(line)
        elif stripped.startswith(("run:", "- run:")):
            indent = depth
            current = [stripped.split("run:", 1)[1]]
    if current is not None:
        blocks.append("\n".join(current))
    return blocks


class TestWorkflowScriptsTakeNoInputs(unittest.TestCase):
    """A dispatch input expanded with ${{ }} inside a script runs as shell code."""

    def test_no_inputs_in_run_scripts(self):
        folder = os.path.join(_ROOT, ".github", "workflows")
        for name in sorted(os.listdir(folder)):
            for block in _run_blocks(os.path.join(folder, name)):
                with self.subTest(workflow=name):
                    self.assertNotRegex(block, r"\$\{\{\s*(github\.event\.)?inputs\.")
                    self.assertNotRegex(block, r"\$\{\{\s*github\.event\.")

    def test_the_parser_sees_the_release_script(self):
        path = os.path.join(_ROOT, ".github", "workflows", "release.yml")
        self.assertTrue(any("INPUT_VERSION" in b for b in _run_blocks(path)))


CLI = gui_harness.load_isolated("cli")
SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs")


def _cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = CLI.main(list(argv))
    return code, out.getvalue(), err.getvalue()


def _no_constants(name):
    raise ValueError(f"{name} is not JSON")


class TestCliJsonIsStrict(unittest.TestCase):
    """An overflowed eigenvalue (pw.x prints *********) must not become a bare NaN."""

    def test_overflowed_eigenvalue(self):
        with open(os.path.join(SAMPLES, "si_bands.out"), encoding="utf-8") as f:
            text = f.read()
        start = text.index("\n\n", text.index("bands (ev):")) + 2
        end = text.index("\n", start)
        # pw.x writes (2x,8f9.4): the first field becomes nine asterisks.
        text = text[:start] + "  " + "*" * 9 + text[start + 11 : end] + text[end:]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "overflow.out")
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            code, out, err = _cli("parse", "--json", path)
        self.assertEqual(code, 0, err)
        data = json.loads(out, parse_constant=_no_constants)
        self.assertIsNone(data["bands"]["eigenvalues"]["none"][0][0])
        self.assertEqual(data["bands"]["eigenvalues"]["none"][0][1], -0.8744)


class TestCliReportsInsteadOfTraceback(unittest.TestCase):
    def test_unwritable_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            code, _out, err = _cli("parse", os.path.join(SAMPLES, "si_scf.out"), "-o", tmp)
        self.assertEqual(code, 1)
        self.assertIn("cannot write", err)

    def test_reader_went_away(self):
        code = (
            "import sys; sys.path.insert(0, 'tests'); import gui_harness; "
            "M = gui_harness.load_isolated('cli'); "
            "sys.exit(M.main(['parse', '--json', 'tests/sample_outputs/si_scf.out']))"
        )
        read_end, write_end = os.pipe()
        os.close(read_end)
        try:
            result = subprocess.run(
                [sys.executable, "-c", code],
                stdout=write_end,
                stderr=subprocess.PIPE,
                cwd=_ROOT,
                check=False,
                timeout=120,
            )
        finally:
            os.close(write_end)
        self.assertNotIn(b"Traceback", result.stderr)
        self.assertEqual(result.returncode, 1)


class TestCliStatusOnce(unittest.TestCase):
    def test_error_message_is_not_repeated(self):
        code, out, err = _cli("parse", os.path.join(SAMPLES, "si_error.out"))
        self.assertEqual(code, 0, err)
        status = next(line for line in out.splitlines() if line.startswith("Status:"))
        # si_error.out: "Error in routine readpp (1): file ./Si_missing.UPF not found"
        self.assertEqual(status.count("Si_missing.UPF"), 1, status)


if __name__ == "__main__":
    unittest.main()
