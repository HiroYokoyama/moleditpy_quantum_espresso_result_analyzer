"""Open every post-processing window on the sample files with real Qt, offscreen.

Run as a script (by test_postproc_windows.py, in its own process so the Qt
stubs of the other tests do not interfere). Every combo box, check box,
spin box, list, table row and tab is driven, the mode animation stepped and
a GIF saved. Exceptions raised inside Qt slots, which Qt would only print,
are collected; the script exits 1 if there were any, 77 when PySide6,
matplotlib or numpy is missing.
"""

import logging
import os
import sys
import tempfile
import traceback

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "QtAgg")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLES = os.path.join(REPO, "tests", "sample_outputs", "postproc")

try:
    import matplotlib  # noqa: F401
    import numpy as np
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import (
        QApplication,
        QCheckBox,
        QColorDialog,
        QComboBox,
        QDialog,
        QDoubleSpinBox,
        QFileDialog,
        QListWidget,
        QMessageBox,
        QSpinBox,
        QTableWidget,
        QTabWidget,
        QWidget,
    )
except ImportError:
    sys.exit(77)

sys.path.insert(0, REPO)
from quantum_espresso_result_analyzer import postproc_windows as W  # noqa: E402
from quantum_espresso_result_analyzer.settings import load_section  # noqa: E402

ERRORS = []
CURRENT = [""]


def _hook(exc_type, exc, tb):
    ERRORS.append(f"{CURRENT[0]}: {exc!r}\n" + "".join(traceback.format_tb(tb)[-3:]))


class Plotter:
    """Records the arrows; returns blank frames for the GIF."""

    def __init__(self):
        self.actors = {}
        self.colours = {}

    def add_mesh(self, mesh, name=None, **kwargs):
        self.actors[name] = mesh
        self.colours[name] = kwargs.get("color")

    def remove_actor(self, name):
        self.actors.pop(name, None)

    def render(self):
        pass

    def screenshot(self, *_args, **kwargs):
        channels = 4 if kwargs.get("transparent_background") else 3
        return np.zeros((24, 32, channels), dtype="uint8")


class Hub(QWidget):
    def __init__(self, path):
        super().__init__()
        self.file_path = path
        self.parser = None
        self.context = type("Ctx", (), {})()
        self.context.plotter = Plotter()

    def redraw_structure(self, fit_camera=False):
        self.load_structure_3d(fit_camera=fit_camera)

    def load_structure_3d(self, fit_camera=False, structure=None):
        del fit_camera
        if structure is None:
            return
        elements, coords, _lattice = structure
        assert len(elements) == len(coords), "elements and coordinates differ"
        for xyz in coords:
            assert len(xyz) == 3 and all(abs(v) < 1e4 for v in xyz), xyz


def drive(app, dlg):
    def pump():
        app.processEvents()

    for w in dlg.findChildren(QComboBox):
        for i in range(w.count()):
            w.setCurrentIndex(i)
            pump()
    for w in dlg.findChildren(QCheckBox):
        if w.isEnabled():
            w.toggle()
            pump()
            w.toggle()
    for w in dlg.findChildren(QSpinBox) + dlg.findChildren(QDoubleSpinBox):
        if w.isEnabled():
            for v in (w.maximum(), w.minimum()):
                w.setValue(v)
                pump()
    for w in dlg.findChildren(QListWidget):
        for i in range(w.count()):
            item = w.item(i)
            if item.flags() & Qt.ItemFlag.ItemIsUserCheckable:
                was = item.checkState()
                item.setCheckState(
                    Qt.CheckState.Unchecked
                    if was == Qt.CheckState.Checked
                    else Qt.CheckState.Checked
                )
                pump()
    for w in dlg.findChildren(QTableWidget):
        for r in range(w.rowCount()):
            w.selectRow(r)
            pump()
    for w in dlg.findChildren(QTabWidget):
        for i in range(w.count()):
            w.setCurrentIndex(i)
            pump()
    if hasattr(dlg, "arrow_style") and dlg.can_3d:
        # A chosen colour reaches the arrows and is saved for next time.
        dlg.chk_arrows.setChecked(True)
        QColorDialog.getColor = staticmethod(lambda *a, **k: QColor("#ff0000"))
        dlg.arrow_style.pick_colour()
        plotter = dlg.hub.context.plotter
        drawn = [plotter.colours[n] for n in dlg.arrow_names]
        if not drawn or any(c != "#ff0000" for c in drawn):
            ERRORS.append(
                f"{CURRENT[0]}: arrows drawn in {set(drawn)}, not the chosen colour"
            )
        saved = load_section(
            os.path.join(os.path.dirname(W.__file__), "settings.json"), "mode_arrows"
        )
        if saved.get("colour") != "#ff0000":
            ERRORS.append(f"{CURRENT[0]}: arrow colour not saved: {saved}")
    if hasattr(dlg, "save_gif") and dlg.can_3d:
        dlg.btn_play.setChecked(True)
        for _ in range(20):
            dlg._frame()  # pylint: disable=protected-access
        dlg.btn_play.setChecked(False)
        dlg.save_gif()
    dlg.export_csv()
    dlg.close()
    pump()


class _ErrorLog(logging.Handler):
    """Slots catch their errors and log them: a logged error is a failure too."""

    def emit(self, record):
        ERRORS.append(f"{CURRENT[0]}: logged {record.getMessage()}")


def main():
    sys.excepthook = _hook
    logging.getLogger().addHandler(_ErrorLog(level=logging.ERROR))
    app = QApplication.instance() or QApplication([])
    out = tempfile.mkdtemp()
    # Saved choices (arrow colour, resolution) go beside the module: keep them
    # out of the source tree.
    W.__file__ = os.path.join(out, "postproc_windows.py")
    QMessageBox.warning = staticmethod(
        lambda *a, **k: ERRORS.append(
            f"{CURRENT[0]}: warning {a[2] if len(a) > 2 else ''}"
        )
    )
    QMessageBox.critical = staticmethod(
        lambda *a, **k: ERRORS.append(
            f"{CURRENT[0]}: critical {a[2] if len(a) > 2 else ''}"
        )
    )
    QMessageBox.information = staticmethod(lambda *a, **k: None)
    QFileDialog.getSaveFileName = staticmethod(
        lambda *a, **k: (os.path.join(out, "x.csv"), "")
    )
    QDialog.exec = lambda self: QDialog.DialogCode.Accepted
    opened = 0
    for kind, path in W.postproc.find_files(SAMPLES):
        CURRENT[0] = f"{kind} {os.path.basename(path)}"
        hub = Hub(os.path.join(SAMPLES, "si_pdos_nscf.out"))
        try:
            if W.open_postproc_file(hub, path):
                opened += 1
                drive(app, hub.postproc_windows[-1])
            else:
                ERRORS.append(f"{CURRENT[0]}: did not open")
        except Exception:  # pylint: disable=broad-exception-caught
            _hook(*sys.exc_info())
    print(f"opened {opened} windows, {len(ERRORS)} errors")
    for error in ERRORS:
        print(error)
    return 1 if ERRORS or not opened else 0


if __name__ == "__main__":
    sys.exit(main())
