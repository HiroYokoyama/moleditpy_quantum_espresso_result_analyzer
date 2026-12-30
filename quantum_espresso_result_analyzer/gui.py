"""Main window: file loading, the 3D structure view and the analysis launchers."""

import logging
import os
from datetime import datetime

from PySide6.QtCore import QSize, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QDesktopServices, QIcon
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenuBar,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from . import PLUGIN_VERSION, structure_export
from .fixed_theme import FixedTheme
from .loading import load_qe_parser, loading_in_progress
from .postproc import detect_kind
from .results import dos_available
from .settings import load_section, save_section
from .document import (
    clear_document,
    confirm_new_document,
    is_same_file,
    start_history,
)
from .utils import (
    attach_cell_to,
    cell_property_json,
    determine_bonds_without_dummies,
    draw_cell_box,
    list_qe_output_files,
    normalize_atom_symbol,
    notify,
    supercell,
    sync_main_window_file,
)

try:
    from rdkit import Chem
    from rdkit.Geometry import Point3D
except ImportError:
    Chem = None
    Point3D = None

#: Every file the window opens directly.
OUTPUT_EXTENSIONS = (".out", ".log", ".pwo")

# Tells the Quantum ESPRESSO window apart from the other analyzers at a glance.
THEME_WINDOW = "#f4fbf3"
THEME_PANEL = "#e5f5e2"
THEME_MENU = "#d5edd0"
THEME_ACCENT = "#0066cc"

_LABEL_CSS = "font-size: 9pt; background: transparent; border: none; padding: 0;"
_STATUS_COLOURS = {
    "ok": "#28a745",
    "warn": "#fd7e14",
    "idle": "#6c757d",
    "error": "#dc3545",
}


def accept_drop_as_copy(event) -> bool:
    """Accept a file drag as a copy. False, and refused, if the source cannot copy.

    Never acceptProposedAction(): Shift during a drag from Explorer proposes a
    move, and accepting one tells Explorer the file now lives here, so it removes
    the original. A dropped file is only ever read.
    """
    if not event.possibleActions() & Qt.DropAction.CopyAction:
        event.ignore()
        return False
    event.setDropAction(Qt.DropAction.CopyAction)
    event.accept()
    return True


def is_pw_output(path):
    """Whether *path* is pw.x output, by the check the plugin's openers use.

    Imported when called: the package's __init__ pulls in the whole plugin.
    """
    from . import is_qe_output  # pylint: disable=import-outside-toplevel

    return is_qe_output(path)


def status_kind(status):
    """The colour class of a status text: ok, warn, idle or error."""
    if status.startswith("Terminated normally"):
        return "ok"
    if status.startswith(
        (
            "Running",
            "SCF not converged",
            "Terminated (geometry not converged)",
            "Terminated (SCF not converged",
            "Terminated (stopped",
        )
    ):
        return "warn"
    if status.startswith("No file loaded"):
        return "idle"
    return "error"


class ElidedLabel(QLabel):
    """Label that elides its text with an ellipsis to fit the current width."""

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self._full_text = text
        super().setText(text)

    def setText(self, text):
        """Store the full text and redraw it elided to the current width."""
        self._full_text = text
        self._update_elided_text()

    def resizeEvent(self, event):
        """Re-elide the text when the label is resized."""
        super().resizeEvent(event)
        self._update_elided_text()

    def _update_elided_text(self):
        fm = self.fontMetrics()
        elided = fm.elidedText(
            self._full_text, Qt.TextElideMode.ElideMiddle, self.width()
        )
        super().setText(elided)


class _DirectoryFilePicker(QDialog):
    """Lists the output files in a directory for selection."""

    def __init__(self, parent, directory: str, filenames: list[str]):
        super().__init__(parent)
        self.directory = directory
        self.selected_path = None

        self.setWindowTitle(
            f"Select Quantum ESPRESSO Output: {os.path.basename(directory)} "
            f"({len(filenames)} files)"
        )
        self.resize(500, 380)

        layout = QVBoxLayout(self)
        lbl = QLabel(
            f"<b>{len(filenames)}</b> file(s) found in:<br><small>{directory}</small>"
        )
        lbl.setWordWrap(True)
        layout.addWidget(lbl)

        self._list = QListWidget()
        self._list.setAlternatingRowColors(True)
        for name in filenames:
            item = QListWidgetItem(name)
            item.setData(Qt.ItemDataRole.UserRole, os.path.join(directory, name))
            self._list.addItem(item)
        self._list.itemDoubleClicked.connect(self._accept_item)
        layout.addWidget(self._list)

        btn_box = QHBoxLayout()
        btn_ok = QPushButton("Open")
        btn_ok.setDefault(True)
        btn_ok.clicked.connect(self._accept_selection)
        btn_cancel = QPushButton("Cancel")
        btn_cancel.clicked.connect(self.reject)
        btn_box.addStretch()
        btn_box.addWidget(btn_ok)
        btn_box.addWidget(btn_cancel)
        layout.addLayout(btn_box)

        if filenames:
            self._list.setCurrentRow(0)

    def _accept_item(self, item):
        self.selected_path = item.data(Qt.ItemDataRole.UserRole)
        self.accept()

    def _accept_selection(self):
        item = self._list.currentItem()
        if item:
            self.selected_path = item.data(Qt.ItemDataRole.UserRole)
            self.accept()


class QEResultAnalyzerDialog(QDialog):
    """Main plugin window: loads pw.x output, draws the structure, opens analyses."""

    # pylint: disable=attribute-defined-outside-init
    # Qt pattern: widget attributes are set in init_ui(), called from __init__.

    SUB_DIALOGS = (
        "scf_dlg",
        "traj_dlg",
        "forces_dlg",
        "bands_dlg",
        "dos_dlg",
        "props_dlg",
        "postproc_dlg",
    )

    def __init__(self, parent, parser, file_path, context=None):
        super().__init__(parent)
        self.mw = parent
        self.parser = parser
        self.file_path = file_path
        self.context = context
        self._draw_error = ""
        # True while windows are closed without redrawing the structure behind them.
        self._suppress_restore = False
        self.opening = False  # while the document is cleared for a file
        self.scf_dlg = None
        self.traj_dlg = None
        self.forces_dlg = None
        self.bands_dlg = None
        self.dos_dlg = None
        self.props_dlg = None
        self.postproc_dlg = None
        self.settings_file = os.path.join(os.path.dirname(__file__), "settings.json")
        structure_settings = load_section(self.settings_file, "structure_settings")
        self.attach_cell = bool(structure_settings.get("attach_cell", True))
        # False: a supercell is drawn inside the original cell's box.
        self.supercell_box = bool(structure_settings.get("supercell_box", False))

        # Freed once closed: Qt would otherwise keep it, and its parser, as a
        # child of the main window until MoleditPy exits.
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle(f"Quantum ESPRESSO Result Analyzer (v{PLUGIN_VERSION})")
        self.resize(450, 615)
        self.setAcceptDrops(True)
        self._positioned = False
        self.init_ui()
        self._fixed_theme = FixedTheme(self)

        # Only for a real file: an empty analyzer must not blank out the
        # name of whatever the main window already has open.
        if self.file_path:
            host = context.get_main_window() if context is not None else self.mw
            sync_main_window_file(host, self.file_path, context)

    def showEvent(self, event):
        """Shift the window right of the default centred position on first show."""
        super().showEvent(event)
        if not self._positioned:
            self._positioned = True
            try:
                self.move(self.x() + 600, self.y())
            except (RuntimeError, AttributeError) as e:
                logging.warning(
                    "Could not shift the analyzer window position on first show: %s", e
                )

    def get_icon(self, name):
        """The icon *name* from the package's icon directory."""
        icon_path = os.path.join(os.path.dirname(__file__), "icon", name)
        if os.path.exists(icon_path):
            return QIcon(icon_path)
        return QIcon()

    # Drag and drop: a folder opens the picker, an output file loads directly.

    def _drop_kind(self, path):
        """detect_kind of a dragged file, read once per drag rather than on every mouse move."""
        kinds = getattr(self, "_drag_kinds", None)
        if kinds is None:
            kinds = self._drag_kinds = {}
        if path not in kinds:
            try:
                kinds[path] = detect_kind(path) if os.path.isfile(path) else None
            except OSError as e:
                logging.warning("Drag and drop: reading %s failed: %s", path, e)
                kinds[path] = None
        return kinds[path]

    def dragEnterEvent(self, event):
        """Accept a dragged folder or output file, reject anything else."""
        self._drag_kinds = {}
        self._judge_drag(event)

    def _judge_drag(self, event):
        mime = event.mimeData()
        if mime.hasUrls():
            for url in mime.urls():
                local = url.toLocalFile()
                if os.path.isdir(local) or local.lower().endswith(OUTPUT_EXTENSIONS):
                    accept_drop_as_copy(event)
                    return
                if self._drop_kind(local):
                    accept_drop_as_copy(event)
                    return
        event.ignore()

    def dragMoveEvent(self, event):
        self._judge_drag(event)

    def dropEvent(self, event):
        """Open a dropped folder via the file picker, or load a dropped file."""
        for url in event.mimeData().urls():
            local = url.toLocalFile()
            if os.path.isdir(local):
                open_it = self._open_directory_path
            elif self._drop_kind(local):
                open_it = self._open_postproc_path
            elif local.lower().endswith(OUTPUT_EXTENSIONS) and os.path.isfile(local):
                open_it = self.load_file
            else:
                continue
            # After the drop returns: opening can show a modal picker or message,
            # and the file manager stays frozen until this handler ends.
            if accept_drop_as_copy(event):
                QTimer.singleShot(0, self, lambda p=local, f=open_it: f(p))
            return
        event.ignore()

    def _open_postproc_path(self, path):
        """Open a dropped post-processing file in its own window."""
        from .postproc_windows import open_postproc_file

        open_postproc_file(self, path)

    def _open_directory_path(self, directory: str):
        """Run the Select-from-Directory picker for *directory*."""
        found = list_qe_output_files(directory)
        if not found:
            QMessageBox.information(
                self,
                "No Files Found",
                "No Quantum ESPRESSO output files (*.out, *.log, *.pwo) found in:\n"
                f"{directory}",
            )
            return
        if len(found) == 1:
            self.load_file(os.path.join(directory, found[0]))
            return
        picker = _DirectoryFilePicker(self, directory, found)
        if picker.exec() == QDialog.DialogCode.Accepted and picker.selected_path:
            self.load_file(picker.selected_path)

    def init_ui(self):
        """Build the menu bar, the file panel and the analysis buttons."""
        self.setStyleSheet(
            f"QEResultAnalyzerDialog {{ background-color: {THEME_WINDOW}; }}"
        )
        layout = QVBoxLayout(self)

        menu_bar = QMenuBar(self)
        menu_bar.setStyleSheet(
            f"QMenuBar {{ background-color: {THEME_MENU}; padding: 5px; font-size: 11pt; }}"
        )
        layout.addWidget(menu_bar)

        file_menu = menu_bar.addMenu("&File")
        for text, shortcut, icon, slot in (
            ("&Select File", "Ctrl+O", "menu_open.svg", self.open_file),
            ("Select from &Directory", "Ctrl+D", "menu_open.svg", self.open_directory),
            ("&Reload File", "Ctrl+R", "menu_reload.svg", self.reload_file),
            (
                "Open &Output File",
                "Ctrl+Shift+O",
                "menu_output.svg",
                self.open_output_file,
            ),
        ):
            action = QAction(text, self)
            action.setShortcut(shortcut)
            action.setIcon(self.get_icon(icon))
            action.triggered.connect(slot)
            file_menu.addAction(action)

        self.export_action = QAction("&Export Structure (CIF / POSCAR)...", self)
        self.export_action.setShortcut("Ctrl+E")
        self.export_action.setToolTip("Save the final structure with its cell")
        self.export_action.triggered.connect(self.export_structure)
        file_menu.addAction(self.export_action)

        self.attach_cell_action = QAction("Attach &Unit Cell (PBC)", self)
        self.attach_cell_action.setCheckable(True)
        self.attach_cell_action.setChecked(self.attach_cell)
        self.attach_cell_action.toggled.connect(self._toggle_attach_cell)
        file_menu.addAction(self.attach_cell_action)

        file_menu.addSeparator()
        close_action = QAction("&Close", self)
        close_action.setShortcut("Ctrl+W")
        close_action.setIcon(self.get_icon("menu_close.svg"))
        close_action.triggered.connect(self.close)
        file_menu.addAction(close_action)

        analysis_menu = menu_bar.addMenu("&Analysis")
        for label, slot in (
            # The order pw.x prints them: SCF, eigenvalues, forces, the step.
            ("SCF Trace", self.show_scf_trace),
            ("Bands", self.show_bands),
            ("DOS", self.show_dos),
            ("Forces", self.show_forces),
            ("Optimization / MD", self.show_trajectory),
            (None, None),
            ("Properties", self.show_properties),
            ("Post-processing...", self.show_postproc),
        ):
            if label is None:
                analysis_menu.addSeparator()
                continue
            action = QAction(label, self)
            action.triggered.connect(slot)
            analysis_menu.addAction(action)

        help_menu = menu_bar.addMenu("&Help")
        about_action = QAction("&About Quantum ESPRESSO Result Analyzer", self)
        about_action.triggered.connect(self.show_about)
        help_menu.addAction(about_action)

        file_frame = QWidget()
        file_frame.setStyleSheet(f"""
            QWidget {{
                background-color: {THEME_PANEL};
                border: 2px solid {THEME_ACCENT};
                border-radius: 5px;
                padding: 10px;
            }}
        """)
        file_frame_layout = QHBoxLayout(file_frame)
        file_frame_layout.setContentsMargins(10, 10, 10, 10)

        info = QVBoxLayout()
        lbl_current = QLabel("<b>Current File:</b>")
        lbl_current.setStyleSheet("font-size: 10pt; " + _LABEL_CSS)
        info.addWidget(lbl_current)

        self.lbl_file_path = QLabel(os.path.basename(self.file_path))
        self.lbl_file_path.setStyleSheet(
            f"color: {THEME_ACCENT}; font-weight: bold; " + _LABEL_CSS
        )
        self.lbl_file_path.setWordWrap(True)
        info.addWidget(self.lbl_file_path)

        self.lbl_file_dir = ElidedLabel(os.path.dirname(self.file_path))
        self.lbl_file_dir.setStyleSheet(f"color: {THEME_ACCENT}; " + _LABEL_CSS)
        self.lbl_file_dir.setSizePolicy(
            QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred
        )
        info.addWidget(self.lbl_file_dir)

        self.lbl_status = QLabel("Status: ---")
        self.lbl_status.setWordWrap(True)
        info.addWidget(self.lbl_status)

        self.lbl_updated = QLabel("Updated: ---")
        self.lbl_updated.setStyleSheet("color: #555; " + _LABEL_CSS)
        info.addWidget(self.lbl_updated)

        self.lbl_version = QLabel("Quantum ESPRESSO Version: ---")
        self.lbl_version.setStyleSheet("color: #555; " + _LABEL_CSS)
        info.addWidget(self.lbl_version)

        file_frame_layout.addLayout(info, 1)

        buttons = QVBoxLayout()
        for text, icon, colours, slot, tip in (
            (
                "Select File",
                "menu_open.svg",
                ("#0066cc", "#0052a3", "#003d7a"),
                self.open_file,
                "Select Quantum ESPRESSO Output File\nShift+Click: Select from Directory",
            ),
            (
                "Reload",
                "menu_reload.svg",
                ("#28a745", "#218838", "#1e7e34"),
                self.reload_file,
                "Reload the currently opened output file",
            ),
            (
                "Open Output",
                "menu_output.svg",
                ("#ffaa00", "#ff9900", "#e68a00"),
                self.open_output_file,
                "Open the raw output file in the text viewer",
            ),
        ):
            button = QPushButton(text)
            button.setIcon(self.get_icon(icon))
            button.setStyleSheet(f"""
                QPushButton {{
                    background-color: {colours[0]};
                    color: white;
                    font-size: 10pt;
                    font-weight: bold;
                    padding: 8px 15px;
                    border-radius: 5px;
                    border: none;
                    text-align: left;
                }}
                QPushButton:hover {{ background-color: {colours[1]}; }}
                QPushButton:pressed {{ background-color: {colours[2]}; }}
            """)
            button.clicked.connect(slot)
            button.setToolTip(tip)
            buttons.addWidget(button)
        file_frame_layout.addLayout(buttons)
        layout.addWidget(file_frame)

        grid = QGridLayout()
        grid.setSpacing(12)
        layout.addLayout(grid)
        button_style = """
            QPushButton {
                background-color: #ffffff;
                border: 2px solid #cccccc;
                border-radius: 8px;
                padding: 12px 15px;
                font-size: 10pt;
                font-weight: bold;
                text-align: left;
                min-height: 40px;
            }
            QPushButton:hover { background-color: #f0f8ff; border: 2px solid #0066cc; }
            QPushButton:pressed { background-color: #e0e8ff; }
            QPushButton:disabled {
                background-color: #f0f0f0;
                border: 2px solid #dddddd;
                color: #999999;
            }
        """
        for n, (attr, label, icon, slot) in enumerate(
            (
                # The order pw.x prints them, as in the Gaussian analyzer:
                # SCF, eigenvalues, forces, then the optimization or MD step.
                ("btn_scf", "SCF Trace", "icon_scf.svg", self.show_scf_trace),
                ("btn_bands", "Bands", "icon_bands.svg", self.show_bands),
                ("btn_dos", "DOS", "icon_dos.svg", self.show_dos),
                ("btn_forces", "Forces", "icon_forces.svg", self.show_forces),
                (
                    "btn_traj",
                    "Optimization / MD",
                    "icon_traj.svg",
                    self.show_trajectory,
                ),
                ("btn_props", "Properties", "menu_output.svg", self.show_properties),
                (
                    "btn_postproc",
                    "Post-processing",
                    "icon_postproc.svg",
                    self.show_postproc,
                ),
            )
        ):
            button = QPushButton(label)
            button.setIcon(self.get_icon(icon))
            button.setIconSize(QSize(32, 32))
            button.setStyleSheet(button_style)
            button.clicked.connect(slot)
            setattr(self, attr, button)
            grid.addWidget(button, n // 2, n % 2)

        # Supercell: the final structure repeated along a, b and c.
        super_box = QGroupBox("Supercell")
        super_layout = QVBoxLayout(super_box)
        spin_row = QHBoxLayout()
        self.supercell_spins = []
        for axis in "abc":
            spin = QSpinBox()
            spin.setRange(1, 10)
            spin.setValue(1)
            spin.setPrefix(f"{axis} ")
            spin.setToolTip(f"Copies of the cell along {axis}")
            spin_row.addWidget(spin)
            self.supercell_spins.append(spin)
        self.btn_supercell = QPushButton("Show")
        self.btn_supercell.setToolTip(
            "Show the final structure repeated in the 3D view (1 x 1 x 1: the cell itself)"
        )
        self.btn_supercell.clicked.connect(self.show_supercell)
        spin_row.addWidget(self.btn_supercell)
        super_layout.addLayout(spin_row)

        # Second row: the box, then shortcuts (1x1x1 is the cell itself).
        super_btn_row = QHBoxLayout()
        self.supercell_box_button = QPushButton(self._box_label(self.supercell_box))
        self.supercell_box_button.setCheckable(True)
        self.supercell_box_button.setChecked(self.supercell_box)
        self.supercell_box_button.setToolTip(
            "Box: whole - one box around the whole supercell.\n"
            "Box: cell - the box of the original cell."
        )
        self.supercell_box_button.toggled.connect(self._supercell_box_toggled)
        super_btn_row.addWidget(self.supercell_box_button)
        self.supercell_presets = []
        for n in (1, 2, 3):
            preset = QPushButton(f"{n}x{n}x{n}")
            tip = (
                "Back to the cell itself"
                if n == 1
                else f"Show a {n} x {n} x {n} supercell"
            )
            preset.setToolTip(tip)
            preset.clicked.connect(lambda _=False, n=n: self.show_supercell_preset(n))
            super_btn_row.addWidget(preset)
            self.supercell_presets.append(preset)
        super_layout.addLayout(super_btn_row)
        layout.addWidget(super_box)

        layout.addStretch()
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_layout.addWidget(btn_close)
        layout.addLayout(btn_layout)

        self.update_file_info_labels()
        self.update_button_states()

    def close_for_new_data(self, keep=None):
        """Close the analysis windows of data being replaced; False if one refused.

        None of them puts the old structure back first: the caller draws the
        new one. *keep* is a window to leave open.
        """
        self._suppress_restore = True
        try:
            return self.close_all_sub_dialogs(keep)
        finally:
            self._suppress_restore = False

    def close_all_sub_dialogs(self, keep=None):
        """Close every open analysis window but *keep*; False if one refused."""
        for attr in self.SUB_DIALOGS:
            dlg = getattr(self, attr, None)
            if dlg is not None and dlg is not keep:
                try:
                    if dlg.close() is False:
                        return False
                except (RuntimeError, AttributeError) as e:
                    logging.warning("Could not close the %s window: %s", attr, e)
                setattr(self, attr, None)
        remaining = []
        for dlg in list(getattr(self, "postproc_windows", ())):
            try:
                if dlg.close() is False:
                    remaining.append(dlg)
            except (RuntimeError, AttributeError) as e:
                logging.warning("Could not close a post-processing window: %s", e)
        self.postproc_windows = remaining
        return not remaining

    def reject(self):
        """Route Esc through close() so closeEvent cleanup always runs."""
        self.close()

    def closeEvent(self, event):
        """Close every analysis window and deregister this one.

        accept() rather than super().closeEvent(), which would route back
        through reject() -> close() and recurse.
        """
        if not self.close_all_sub_dialogs():
            event.ignore()
            return
        if self.context is not None:
            try:
                self.context.register_window("analyzer", None)
            except (RuntimeError, AttributeError) as exc:
                logging.warning("Could not deregister analyzer window: %s", exc)
        event.accept()

    def show_about(self):
        """Show the About box."""
        QMessageBox.about(
            self,
            "About Quantum ESPRESSO Result Analyzer",
            f"<b>Quantum ESPRESSO Result Analyzer v{PLUGIN_VERSION}</b><br><br>"
            "Analyzer for Quantum ESPRESSO output files.<br><br>"
            "<b>Author:</b> Hiromichi Yokoyama<br>"
            "<b>License:</b> LGPL-3.0-or-later<br>"
            '<b>GitHub:</b> <a href="https://github.com/HiroYokoyama/'
            'moleditpy_quantum_espresso_result_analyzer">'
            "https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer</a>",
        )

    def open_file(self):
        """Prompt for an output file, or run the directory picker on Shift+click."""
        if QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier:
            self.open_directory()
            return
        start_dir = os.path.dirname(self.file_path) if self.file_path else ""
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Quantum ESPRESSO Output",
            start_dir,
            "Quantum ESPRESSO Output (*.out *.log *.pwo);;All Files (*)",
        )
        if path:
            self.load_file(path)

    def _clear_document(self):
        """Empty MoleditPy's document, which closes every analyzer but this one."""
        self.opening = True
        try:
            clear_document(self.mw)
        finally:
            self.opening = False

    def load_file(self, path):
        """Load *path* and refresh the window and the 3D view.

        Anything but pw.x output is refused: a Gaussian .log or a projwfc.x .out
        would otherwise load as an empty "Running" pw.x run.
        """
        try:
            pw_output = is_pw_output(path)
        except OSError as e:
            QMessageBox.critical(self, "Error", f"Failed to load file:\n{e}")
            return
        if not pw_output:
            QMessageBox.warning(
                self,
                "Not pw.x Output",
                f"{os.path.basename(path)} is not Quantum ESPRESSO pw.x output.\n"
                "Post-processing outputs open from Analysis > Post-processing.",
            )
            return
        if loading_in_progress():  # reached while another load pumps events
            QMessageBox.information(
                self,
                "Still Loading",
                f"Another output file is still loading; open {os.path.basename(path)} "
                "again when it has finished.",
            )
            return
        try:
            new_parser = load_qe_parser(path, self)
            if new_parser is None:  # cancelled by the user
                notify(self, "Loading cancelled", 3000)
                return
            new_document = not is_same_file(path, self.file_path)
            if new_document and not confirm_new_document(self.mw):
                return
            # Only now: a cancelled or failed load keeps the open file's windows.
            if not self.close_for_new_data():
                self.redraw_structure()  # the file stays: so does its structure
                return
            if new_document:
                self._clear_document()
            self.parser = new_parser
            self.file_path = path
            sync_main_window_file(self.mw, path, self.context)
            self.update_file_info_labels()
            drawn = self.load_structure_3d(fit_camera=True)
            if new_document:
                start_history(self.mw)
            self.update_button_states()
            if drawn:
                notify(self, f"Successfully loaded: {os.path.basename(path)}", 5000)
            else:
                self.warn_not_drawn()
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.error("Loading %s failed: %s", path, e, exc_info=True)
            QMessageBox.critical(self, "Error", f"Failed to load file:\n{e}")

    def update_file_info_labels(self):
        """Show the file, its status, when it changed and the program version.

        The same four lines as the ORCA Result Analyzer; energies, the Fermi
        level and the rest are in Properties.
        """
        data = self.parser.data if self.parser else {}
        self.lbl_file_path.setText(os.path.basename(self.file_path))
        self.lbl_file_path.setToolTip(self.file_path)
        self.lbl_file_dir.setText(os.path.dirname(self.file_path))
        self.lbl_file_dir.setToolTip(self.file_path)

        mtime_str = "---"
        if self.file_path and os.path.exists(self.file_path):
            try:
                dt = datetime.fromtimestamp(os.path.getmtime(self.file_path))
                mtime_str = dt.strftime("%Y-%m-%d %H:%M:%S")
            except OSError as e:
                logging.warning(
                    "Could not read the modification time of %s: %s", self.file_path, e
                )
        self.lbl_updated.setText(f"Updated: {mtime_str}")
        self.lbl_version.setText(
            f"Quantum ESPRESSO Version: {data.get('version') or 'Unknown'}"
        )

        if not self.file_path:
            status = "No file loaded"
        else:
            status = data.get("termination_status") or "Running"
        self.lbl_status.setText(f"Status: {status}")
        colour = _STATUS_COLOURS[status_kind(status)]
        self.lbl_status.setStyleSheet(
            f"color: {colour}; font-weight: bold; " + _LABEL_CSS
        )

    def reload_file(self):
        """Re-parse the currently loaded file."""
        if self.file_path and os.path.exists(self.file_path):
            self.load_file(self.file_path)
        else:
            QMessageBox.warning(
                self, "Error", "No file currently loaded or file not found."
            )

    def open_output_file(self):
        """Open the loaded output in the system's default text viewer."""
        if self.file_path and os.path.exists(self.file_path):
            QDesktopServices.openUrl(QUrl.fromLocalFile(self.file_path))
        else:
            QMessageBox.warning(
                self, "Error", "No output file path available or file does not exist."
            )

    def open_directory(self):
        """Pick a directory and choose one of its output files."""
        start_dir = os.path.dirname(self.file_path) if self.file_path else ""
        chosen_dir = QFileDialog.getExistingDirectory(
            self, "Select from Directory", start_dir
        )
        if chosen_dir:
            self._open_directory_path(chosen_dir)

    def update_button_states(self):
        """Enable each analysis button only when its data was found."""
        data = self.parser.data
        for spin in getattr(self, "supercell_spins", []):
            spin.setValue(1)  # a newly loaded file is shown as its cell
        steps = data.get("scan_steps") or []
        checks = (
            (
                self.btn_traj,
                len(steps) > 1,
                "Only one structure: no optimization or MD steps",
            ),
            (
                self.btn_forces,
                any(s.get("gradients") for s in steps),
                "No forces printed (tprnfor)",
            ),
            (self.btn_scf, bool(data.get("scf_traces")), "No SCF iteration data found"),
            (self.btn_bands, bool(data.get("bands")), "No eigenvalues printed"),
            (
                self.btn_dos,
                dos_available(data),
                "No eigenvalues with k-point weights (a bands run has none)",
            ),
            (self.btn_props, bool(data.get("version")), "No pw.x output loaded"),
            (self.btn_postproc, bool(self.file_path), "No output loaded"),
        )
        for button, enabled, reason in checks:
            button.setEnabled(enabled)
            button.setToolTip("" if enabled else reason)
        has_cell = bool(data.get("atoms")) and cell_property_json(
            data.get("lattice") or []
        ) is not None
        for widget in [
            *self.supercell_spins,
            *self.supercell_presets,
            self.supercell_box_button,
            self.btn_supercell,
        ]:
            widget.setEnabled(has_cell)
        if hasattr(self, "export_action"):
            self.export_action.setEnabled(has_cell)

    def export_structure(self):
        """Save the final structure with its cell as CIF or POSCAR."""
        data = self.parser.data if self.parser else {}
        if not data.get("atoms") or len(data.get("lattice") or []) != 3:
            QMessageBox.information(
                self, "Export Structure", "No structure with a cell is loaded."
            )
            return
        title = os.path.splitext(os.path.basename(self.file_path or ""))[0]
        structure_export.ask_and_save(
            self, self.file_path, data, title or "structure", data.get("free_axes")
        )

    def show_supercell_preset(self, n):
        """Set the repeats to n x n x n and show that supercell (1: the cell itself)."""
        for spin in self.supercell_spins:
            spin.setValue(n)
        self.show_supercell()

    def _repeats(self):
        """The a x b x c repeats the supercell boxes ask for."""
        return tuple(spin.value() for spin in getattr(self, "supercell_spins", []))

    def _supercell_structure(self, repeats):
        """(atoms, coords, box lattice, cell lattice) of the final structure repeated *repeats* times.

        The box is what the 3D view draws; the cell, the repeated lattice, is
        what the molecule carries as its moleditpy_cell record.
        """
        data = self.parser.data
        cell = supercell(
            data.get("atoms") or [],
            data.get("coords") or [],
            data.get("lattice") or [],
            repeats,
            isolated=bool(data.get("isolated_molecule")),
        )
        return (
            [site.element for site in cell.atoms],
            [[float(v) for v in site.cart] for site in cell.atoms],
            # By default the box stays the original cell: the repeats show inside it.
            [
                [float(v) for v in row]
                for row in (
                    cell.lattice if self.supercell_box else data.get("lattice") or []
                )
            ],
            [[float(v) for v in row] for row in cell.lattice],
        )

    def show_supercell(self):
        """Show the final structure repeated a x b x c times, in the original cell box."""
        repeats = self._repeats()
        if not repeats or repeats == (1, 1, 1):
            self.load_structure_3d(fit_camera=True)
            return
        try:
            structure = self._supercell_structure(repeats)
        except (ImportError, ValueError) as e:
            QMessageBox.warning(self, "Supercell", str(e))
            return
        self.load_structure_3d(fit_camera=True, structure=structure)

    def redraw_structure(self, fit_camera=False):
        """Draw the final structure again as the supercell boxes show it.

        Used where the view is redrawn for another reason (the unit-cell
        option, closing the Optimization / MD window), so the 3D view and
        the a, b, c boxes never disagree.
        """
        repeats = self._repeats()
        structure = None
        if repeats and repeats != (1, 1, 1):
            try:
                structure = self._supercell_structure(repeats)
            except (ImportError, ValueError) as e:
                logging.warning(
                    "Redrawing the %s supercell of %s failed: %s",
                    "x".join(map(str, repeats)),
                    self.file_path,
                    e,
                )
                notify(self, f"Supercell not shown: {e}", 8000)
                for spin in self.supercell_spins:
                    spin.setValue(1)
        self.load_structure_3d(structure=structure, fit_camera=fit_camera)

    def _toggle_attach_cell(self, checked):
        """Persist the unit-cell option and redraw the structure with it applied."""
        self.attach_cell = bool(checked)
        self._save_structure_settings()
        if self.traj_dlg is not None:
            self.traj_dlg.attach_cell = self.attach_cell
        # A window that steps through the run keeps the step it shows.
        if self.forces_dlg is not None:
            self.forces_dlg.on_trajectory_change(self.forces_dlg.current_step_idx)
        elif self.traj_dlg is not None:
            self.traj_dlg.on_step_changed(self.traj_dlg.slider.value())
        else:
            modes = [
                window
                for window in getattr(self, "postproc_windows", ())
                if getattr(window, "can_3d", False)
            ]
            if modes:
                modes[-1].show_static()
            else:
                self.redraw_structure()

    @staticmethod
    def _box_label(whole):
        """Text of the box button: the box it draws now."""
        return "Box: whole" if whole else "Box: cell"

    def _supercell_box_toggled(self, checked):
        """Persist the supercell box option and redraw with it applied."""
        self.supercell_box = bool(checked)
        self.supercell_box_button.setText(self._box_label(self.supercell_box))
        self._save_structure_settings()
        self.redraw_structure()

    def _save_structure_settings(self):
        """Persist both structure options: the section is replaced as a whole."""
        save_section(
            self.settings_file,
            "structure_settings",
            {"attach_cell": self.attach_cell, "supercell_box": self.supercell_box},
        )

    def build_molecule(self, structure=None):
        """The final structure as an RDKit molecule, with its cell attached, or None.

        *structure* is (atoms, coords, box lattice[, cell lattice]) to draw
        instead, e.g. a supercell; the cell lattice, when given, is the record.
        """
        data = self.parser.data
        if structure is None:
            structure = (data.get("atoms"), data.get("coords"), data.get("lattice"))
        atoms, coords, lattice = (
            part if part is not None else [] for part in structure[:3]
        )
        if len(structure) > 3 and structure[3] is not None:
            lattice = structure[3]
        if not atoms or len(atoms) != len(coords) or Chem is None:
            return None
        mol = Chem.RWMol()  # pylint: disable=no-member
        conf = Chem.Conformer(len(atoms))  # pylint: disable=no-member
        for i, sym in enumerate(atoms):
            idx = mol.AddAtom(Chem.Atom(normalize_atom_symbol(sym)))  # pylint: disable=no-member
            x, y, z = coords[i]
            conf.SetAtomPosition(idx, Point3D(x, y, z))
        mol.AddConformer(conf)
        # Bond orders of a bulk solid from one cell's atoms are meaningless.
        determine_bonds_without_dummies(
            mol, charge=0, bond_orders=bool(self.parser.data.get("isolated_molecule"))
        )
        final_mol = mol.GetMol()
        attach_cell_to(final_mol, lattice, self.attach_cell)
        return final_mol

    def load_structure_3d(self, fit_camera=False, structure=None):
        """Draw the final structure (or *structure*, see build_molecule) in 3D; False if drawing failed."""
        self._draw_error = ""
        try:
            final_mol = self.build_molecule(structure)
            if final_mol is None:
                # A loaded file without a structure (an error run, say) must not
                # leave the previous file's molecule and cell under its name.
                # Not for the empty window, which must not blank out the host.
                if self.file_path and Chem is not None:
                    self.clear_structure_3d()
                data = self.parser.data
                atoms, coords = (structure or (data.get("atoms"), data.get("coords")))[:2]
                if atoms:
                    self._draw_error = (
                        "RDKit is not installed"
                        if Chem is None
                        else f"{len(atoms)} atoms but {len(coords or [])} positions"
                    )
                    return False
                return True
            if hasattr(self.mw, "current_mol"):
                self.mw.current_mol = final_mol
            self.context.draw_molecule_3d(final_mol)
            if hasattr(self.mw, "ui_manager"):
                self.mw.is_xyz_derived = True
                if hasattr(self.context, "enter_3d_viewer_mode"):
                    self.context.enter_3d_viewer_mode()
                else:
                    self.context.set_3d_features_enabled(True)
            # Before the camera fit, so the view takes in the whole cell.
            lattice = structure[2] if structure else self.parser.data.get("lattice")
            draw_cell_box(self.context, lattice, self.mw)
            if fit_camera:
                self.context.reset_3d_camera()
            plotter = getattr(
                getattr(self.mw, "view_3d_manager", None), "plotter", None
            )
            if plotter is not None:
                plotter.render()
            return True
        # C++ library boundary: RDKit/VTK/pyvista exceptions do not map to Python types
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.error(
                "Drawing the structure of %s failed: %s",
                self.file_path,
                e,
                exc_info=True,
            )
            self._draw_error = str(e)
            notify(self, f"Could not draw the structure: {e}", 8000)
            return False

    def warn_not_drawn(self):
        """Tell the user the loaded structure could not be drawn, and why."""
        QMessageBox.warning(
            self,
            "Structure Not Drawn",
            f"{os.path.basename(self.file_path)} was loaded, but its structure "
            f"could not be drawn:\n{self._draw_error}",
        )

    def clear_structure_3d(self):
        """Remove the molecule and the cell box from the main 3D view."""
        if hasattr(self.mw, "current_mol"):
            self.mw.current_mol = None
        # MoleditPy's draw_molecule_3d(None) clears the scene and the molecule.
        self.context.draw_molecule_3d(None)
        draw_cell_box(self.context, None, self.mw)

    def show_scf_trace(self):
        """Open the SCF Trace window."""
        traces = self.parser.data.get("scf_traces") or []
        if not traces:
            QMessageBox.information(self, "SCF Trace", "No SCF iteration data found.")
            return
        try:
            from .scf_analysis import SCFTraceDialog

            if self.scf_dlg is not None:
                self.scf_dlg.close()
            self.scf_dlg = SCFTraceDialog(self, traces)
            self._free_on_close("scf_dlg", self.scf_dlg)
            self.scf_dlg.show()
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.error("Opening the SCF Trace window failed: %s", e, exc_info=True)
            QMessageBox.critical(self, "Error", f"Could not open SCF Trace:\n{e}")

    def _free_on_close(self, attr, dlg):
        """Have Qt delete *dlg* once closed, and forget it in *attr* when it is gone."""
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.destroyed.connect(lambda *_a, d=dlg: self._forget(attr, d))

    def _forget(self, attr, dlg):
        """Drop *attr* if it still holds *dlg*, a window Qt has deleted."""
        if getattr(self, attr, None) is dlg:
            setattr(self, attr, None)

    def _show(self, attr, factory, title):
        """Close the window stored in *attr*, open a new one from *factory*."""
        try:
            old = getattr(self, attr, None)
            if old is not None and old.close() is False:
                # It refused to close (a GIF being written): keep it, do not orphan it.
                old.raise_()
                old.activateWindow()
                return
            dlg = factory()
            setattr(self, attr, dlg)
            self._free_on_close(attr, dlg)
            dlg.show()
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.error("Opening the %s window failed: %s", title, e, exc_info=True)
            QMessageBox.critical(self, "Error", f"Could not open {title}:\n{e}")

    def show_trajectory(self):
        """Open the Optimization / MD window on the ionic steps."""
        steps = self.parser.data.get("scan_steps") or []
        if len(steps) < 2:
            QMessageBox.information(
                self, "Optimization / MD", "No optimization or MD steps found."
            )
            return

        def factory():
            from .traj_analysis import TrajectoryResultDialog

            md = (self.parser.data.get("calculation") or "").endswith("md")
            return TrajectoryResultDialog(
                self.mw,
                steps,
                charge=0,
                title="Molecular Dynamics" if md else "Optimization",
                base_dir=os.path.dirname(self.file_path) if self.file_path else None,
                output_path=self.file_path,
                context=self.context,
                isolated=bool(self.parser.data.get("isolated_molecule")),
                attach_cell=self.attach_cell,
                # Closing it puts the final structure back, not the slider's step.
                restore_structure=self.redraw_structure,
                free_axes=self.parser.data.get("free_axes"),
                # Parented to this window, like the others, for its theme and lifetime.
                parent=self,
            )

        self._show("traj_dlg", factory, "Optimization / MD")

    def show_forces(self):
        """Open the Forces window (table, 3D arrows, convergence graph)."""
        steps = self.parser.data.get("scan_steps") or []
        if not any(s.get("gradients") for s in steps):
            QMessageBox.information(self, "Forces", "No forces found in this output.")
            return

        def factory():
            from .force_analysis import ForceViewerDialog

            return ForceViewerDialog(
                self, self.parser.data.get("gradients", []), parser=self.parser
            )

        self._show("forces_dlg", factory, "Forces")

    def show_bands(self):
        """Open the Bands window on the eigenvalues pw.x printed."""
        if not self.parser.data.get("bands"):
            QMessageBox.information(
                self, "Bands", "No eigenvalues found in this output."
            )
            return

        def factory():
            from .bands_analysis import BandsDialog

            return BandsDialog(self, self.parser.data, self.file_path)

        self._show("bands_dlg", factory, "Bands")

    def show_properties(self):
        """Open the Properties window: summary, energy terms, k points, timing."""

        def factory():
            from .property_analysis import PropertiesDialog

            return PropertiesDialog(self, self.parser.data)

        self._show("props_dlg", factory, "Properties")

    def show_postproc(self):
        """List the post-processing files beside the output (projwfc.x, matdyn.x, ...)."""

        def factory():
            from .postproc_windows import PostProcessingDialog

            return PostProcessingDialog(self, os.path.dirname(self.file_path))

        self._show("postproc_dlg", factory, "Post-processing")

    def show_dos(self):
        """Open the DOS window, built from the eigenvalues and k-point weights."""
        if not dos_available(self.parser.data):
            QMessageBox.information(
                self, "DOS", "No eigenvalues with k-point weights found in this output."
            )
            return

        def factory():
            from .dos_analysis import DOSDialog

            return DOSDialog(self, self.parser.data)

        self._show("dos_dlg", factory, "DOS")
