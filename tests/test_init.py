"""
tests/test_init.py

Plugin metadata, what initialize() registers, and how the openers tell
Quantum ESPRESSO output from other programs' .out and .log files. PySide6 is
stubbed: the Qt windows themselves are tested elsewhere.
"""

import importlib.util
import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

_SRC_DIR = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def _install_qt_stubs():
    """Minimal PySide6 stand-ins for importing __init__.py, only where PySide6 is absent."""
    widgets = sys.modules.get("PySide6.QtWidgets")
    if widgets is None:
        pyside6 = sys.modules.get("PySide6")
        if pyside6 is None and importlib.util.find_spec("PySide6") is not None:
            return  # the real binding is installed: never shadow it
        if pyside6 is None:
            pyside6 = types.ModuleType("PySide6")
            pyside6.__path__ = []
        widgets = types.ModuleType("PySide6.QtWidgets")
        pyside6.QtWidgets = widgets
        sys.modules.update({"PySide6": pyside6, "PySide6.QtWidgets": widgets})
    for name in ("QMessageBox", "QApplication"):
        if not hasattr(widgets, name):
            setattr(widgets, name, MagicMock())


def _load_init_module():
    """Load the package's __init__.py without its Qt windows.

    The file is loaded as the package ``qe_result_analyzer_init``, whose
    submodules are the source directory's, so relative imports resolve
    there without running the real package's __init__ a second time.
    """
    _install_qt_stubs()
    src = os.path.join(_SRC_DIR, "quantum_espresso_result_analyzer", "__init__.py")
    spec = importlib.util.spec_from_file_location("qe_result_analyzer_init", src)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["qe_result_analyzer_init"] = mod
    spec.loader.exec_module(mod)
    return mod


M = _load_init_module()


class StubContext:
    """The PluginContext calls initialize() makes."""

    def __init__(self, version="5.3.0"):
        self.moleditpy_version = version
        self.openers = {}
        self.drop_handlers = []
        self.reset_handlers = []
        self.menu_actions = {}

    def register_file_opener(self, ext, callback, priority=0):
        self.openers[ext] = (callback, priority)

    def register_drop_handler(self, callback, priority=0):
        self.drop_handlers.append((callback, priority))

    def register_document_reset_handler(self, callback):
        self.reset_handlers.append(callback)

    def add_menu_action(self, path, callback):
        self.menu_actions[path] = callback


def _write(text, suffix=".out"):
    handle = tempfile.NamedTemporaryFile(
        "w", suffix=suffix, delete=False, encoding="utf-8"
    )
    handle.write(text)
    handle.close()
    return handle.name


class TestMetadata(unittest.TestCase):
    def test_metadata(self):
        self.assertEqual(M.PLUGIN_NAME, "Quantum ESPRESSO Result Analyzer")
        self.assertRegex(M.PLUGIN_VERSION, r"^\d+\.\d+\.\d+$")
        self.assertEqual(M.PLUGIN_AUTHOR, "HiroYokoyama")
        self.assertEqual(M.PLUGIN_LICENSE, "LGPL-3.0-or-later")

    def test_description_is_not_marked_under_development(self):
        self.assertNotIn("under development", M.PLUGIN_DESCRIPTION.lower())


class TestDetection(unittest.TestCase):
    def test_every_sample_is_recognised(self):
        for name in os.listdir(_SAMPLES):
            if name.endswith(".out"):
                self.assertTrue(M.is_qe_output(os.path.join(_SAMPLES, name)), name)

    def test_banner_after_mpi_warnings_beyond_4_kb(self):
        path = os.path.join(_SAMPLES, "si_scf.out")
        with open(path, encoding="utf-8") as f:
            start = f.read().index("Program PWSCF")
        self.assertGreater(start, 4096)
        self.assertTrue(M.is_qe_output(path))

    def test_other_programs_are_not_ours(self):
        for text in (
            " Entering Gaussian System, Link 0=g16\n",
            "                                 * O   R   C   A *\n",
            " ******************************************************\n"
            " *         GAMESS VERSION = 30 SEP 2023 (R1)          *\n",
            "",
        ):
            path = _write(text)
            self.addCleanup(os.remove, path)
            self.assertFalse(M.is_qe_output(path))


class TestInitialize(unittest.TestCase):
    def setUp(self):
        self.ctx = StubContext()
        M.initialize(self.ctx)

    def test_openers_and_priority(self):
        self.assertEqual(set(self.ctx.openers), {".out", ".log", ".pwo"})
        for _callback, priority in self.ctx.openers.values():
            # Above the ORCA analyzer (100), which opens any .out unchecked.
            self.assertEqual(priority, 110)
        self.assertEqual(len(self.ctx.drop_handlers), 1)
        self.assertEqual(len(self.ctx.reset_handlers), 1)
        self.assertIn(
            "Extensions/Quantum ESPRESSO Result Analyzer", self.ctx.menu_actions
        )

    def test_opener_declines_someone_elses_file(self):
        path = _write(" Entering Gaussian System, Link 0=g16\n", ".log")
        self.addCleanup(os.remove, path)
        callback = self.ctx.openers[".log"][0]
        with patch.object(M, "_open_qe_file") as opened:
            self.assertIs(callback(path), False)
        opened.assert_not_called()

    def test_opener_raises_on_a_host_that_cannot_decline(self):
        ctx = StubContext(version="5.1.0")
        M.initialize(ctx)
        path = _write("not ours\n")
        self.addCleanup(os.remove, path)
        with self.assertRaises(ValueError):
            ctx.openers[".out"][0](path)

    def test_opener_opens_qe_output(self):
        path = os.path.join(_SAMPLES, "au_scf.out")
        with patch.object(M, "_open_qe_file") as opened:
            self.assertIsNot(self.ctx.openers[".out"][0](path), False)
        opened.assert_called_once_with(path, self.ctx)

    def test_drop_handler(self):
        handler = self.ctx.drop_handlers[0][0]
        other = _write(" Entering Gaussian System\n")
        self.addCleanup(os.remove, other)
        with patch.object(M, "_open_qe_file") as opened:
            self.assertFalse(handler(other))
            self.assertFalse(handler(os.path.join(_SAMPLES, "si_scf.in")))
            self.assertTrue(handler(os.path.join(_SAMPLES, "si_scf.out")))
        self.assertEqual(opened.call_count, 1)

    def test_drop_handler_survives_an_unreadable_file(self):
        handler = self.ctx.drop_handlers[0][0]
        self.assertFalse(handler(os.path.join(_SAMPLES, "missing.out")))

    def test_run_without_initialize_does_nothing(self):
        saved = M._context
        M._context = None
        try:
            self.assertIsNone(M.run(None))
        finally:
            M._context = saved


class TestCanDecline(unittest.TestCase):
    def test_versions(self):
        self.assertTrue(
            M._can_decline(types.SimpleNamespace(moleditpy_version="5.2.0"))
        )
        self.assertTrue(M._can_decline(types.SimpleNamespace(moleditpy_version="6.0")))
        self.assertFalse(
            M._can_decline(types.SimpleNamespace(moleditpy_version="5.1.9"))
        )
        self.assertFalse(M._can_decline(types.SimpleNamespace()))
        self.assertFalse(M._can_decline(types.SimpleNamespace(moleditpy_version="dev")))


class TestDocumentReset(unittest.TestCase):
    """File->New closes the analyzer."""

    def test_reset_closes_the_analyzer(self):
        window = MagicMock()
        ctx = MagicMock()
        ctx.get_window.return_value = window
        M._on_document_reset(ctx)
        window.close.assert_called_once()


class _LoadBusy(RuntimeError):
    """Stands in for loading.LoadBusy."""


class TestOpenerTellsTheHost(unittest.TestCase):
    """With no document, as at its start, no other opener gets a Quantum ESPRESSO file.

    A document that stays is covered in test_new_document.py.
    """

    def setUp(self):
        self.ctx = StubContext()
        M.initialize(self.ctx)
        self.opener = self.ctx.openers[".out"][0]
        self.path = os.path.join(_SAMPLES, "au_scf.out")
        host = MagicMock()
        host.init_manager.current_file_path = None
        host.view_3d_manager.current_mol = None
        host.state_manager.data.atoms = {}
        self.ctx.get_main_window = MagicMock(return_value=host)
        self.ctx.get_window = MagicMock(return_value=None)
        self.ctx.register_window = MagicMock()

    def run_opener(self, load, gui=None):
        loading = types.SimpleNamespace(load_qe_parser=load, LoadBusy=_LoadBusy)
        gui = gui or types.SimpleNamespace(QEResultAnalyzerDialog=MagicMock())
        utils = types.SimpleNamespace(sync_main_window_file=MagicMock())
        pkg = M.__package__
        modules = {f"{pkg}.loading": loading, f"{pkg}.gui": gui, f"{pkg}.utils": utils}
        with patch.dict(sys.modules, modules), patch.object(
            M, "QMessageBox"
        ) as box, patch.object(M, "QApplication"):
            result = self.opener(self.path)
        return result, box, gui

    def test_cancelled_load(self):
        result, _box, gui = self.run_opener(lambda path, parent: None)
        self.assertIsNone(result)
        gui.QEResultAnalyzerDialog.assert_not_called()

    def test_open_during_another_load_is_refused_politely(self):
        def busy(path, parent):
            raise _LoadBusy("Another output file is still loading")

        with self.assertLogs(level="WARNING"):
            result, box, gui = self.run_opener(busy)
        self.assertIsNone(result)
        box.critical.assert_not_called()
        self.assertIn("still loading", box.information.call_args[0][2])
        gui.QEResultAnalyzerDialog.assert_not_called()

    def test_unreadable_file(self):
        def fail(path, parent):
            raise OSError("permission denied")

        result, box, _gui = self.run_opener(fail)
        self.assertIsNone(result)
        box.critical.assert_called_once()

    def test_parser_error_is_reported_not_raised(self):
        """An older host takes an exception for "offer the file to the next opener"."""

        def fail(path, parent):
            raise MemoryError("too large")

        with self.assertLogs(level="ERROR"):
            result, box, _gui = self.run_opener(fail)
        self.assertIsNone(result)
        self.assertIn("too large", box.critical.call_args[0][2])

    def test_window_error_is_reported_not_raised(self):
        gui = types.SimpleNamespace(
            QEResultAnalyzerDialog=MagicMock(side_effect=RuntimeError("no display"))
        )
        with self.assertLogs(level="ERROR"):
            result, box, _gui = self.run_opener(lambda path, parent: MagicMock(), gui)
        self.assertIsNone(result)
        self.assertIn("no display", box.critical.call_args[0][2])

    def test_structure_not_drawn_is_reported(self):
        for drawn in (True, False):
            with self.subTest(drawn=drawn):
                gui = types.SimpleNamespace(QEResultAnalyzerDialog=MagicMock())
                window = gui.QEResultAnalyzerDialog.return_value
                window.load_structure_3d.return_value = drawn
                result, _box, _gui = self.run_opener(lambda path, parent: MagicMock(), gui)
                self.assertIs(result, True)
                self.assertEqual(window.warn_not_drawn.call_count, 0 if drawn else 1)

    def test_previous_window_does_not_redraw_its_structure(self):
        previous = MagicMock()
        self.ctx.get_window = lambda key: previous
        self.run_opener(lambda path, parent: MagicMock())
        self.assertIs(previous._suppress_restore, True)
        previous.close.assert_called_once_with()

    def test_opened_file(self):
        result, _box, gui = self.run_opener(lambda path, parent: MagicMock())
        self.assertIs(result, True)
        gui.QEResultAnalyzerDialog.assert_called_once()


if __name__ == "__main__":
    unittest.main()
