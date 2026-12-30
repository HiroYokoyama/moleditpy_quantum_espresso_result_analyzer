"""Plugin entry points and metadata for the Quantum ESPRESSO Result Analyzer plugin."""

PLUGIN_NAME = "Quantum ESPRESSO Result Analyzer"
PLUGIN_VERSION = "1.3.3"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Analyzer for Quantum ESPRESSO pw.x output files "
    "(.out, .log, .pwo): structure and cell, optimization and MD steps, "
    "forces, stress, cell changes, SCF trace, bands, DOS, energy terms; "
    "post-processing: PDOS and fat bands (projwfc.x), dos.x, bands.x, "
    "phonons and modes (matdyn.x), IR / Raman modes (ph.x, dynmat.x), "
    "epsilon.x."
)
PLUGIN_TAGS = ["Analysis", "DFT", "File"]
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_DEPENDENCIES = ["rdkit", "PySide6-Essentials", "matplotlib", "Pillow"]
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_LICENSE = "LGPL-3.0-or-later"

import logging
import re

from PySide6.QtWidgets import QApplication, QMessageBox

_context = None  # Stored from initialize() so run() can use the registry API

#: Every file extension the openers and the drop handler take.
OUTPUT_EXTENSIONS = (".out", ".log", ".pwo")

_PWSCF_HEADER = re.compile(r"^\s*Program PWSCF v\.", re.MULTILINE)

#: How far into a file the banner is looked for. MPI can print a hundred lines of
#: warnings first, which already pushes it past 4 KB.
HEADER_CHARS = 65536

_UTF16_BOMS = (b"\xff\xfe", b"\xfe\xff")


def _open_qe_file(path, context):
    """Parse and display a Quantum ESPRESSO output file; True once it is shown.

    False if the document that is open stays, else None.
    """
    QApplication.processEvents()
    mw = context.get_main_window()

    from .loading import LoadBusy, load_qe_parser

    try:
        parser = load_qe_parser(path, mw)
    except LoadBusy as e:
        logging.warning("Opening %s refused: %s", path, e)
        QMessageBox.information(mw, "Still Loading", str(e))
        return None
    except (OSError, ValueError) as e:
        QMessageBox.critical(mw, "Error Reading File", f"Could not read file:\n{e}")
        return None
    # Plugin boundary: an older host takes what escapes for "not this plugin's file"
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.error("Parsing %s failed: %s", path, e, exc_info=True)
        QMessageBox.critical(mw, "Error Reading File", f"Could not parse file:\n{e}")
        return None
    if parser is None:  # cancelled by the user
        return None

    from .document import (
        clear_document,
        confirm_new_document,
        is_same_file,
        start_history,
    )

    existing = context.get_window("analyzer")
    # Reading the file shown again is no new document.
    new_document = not is_same_file(path, getattr(existing, "file_path", None))
    if new_document and not confirm_new_document(mw):
        return False
    if existing is not None:
        try:
            # The new file's structure is drawn next: not the old one once more.
            existing._suppress_restore = True
            if existing.close() is False:
                existing._suppress_restore = False
                return False
        except (RuntimeError, AttributeError) as e:
            logging.warning("Could not close the previous analyzer window: %s", e)

    try:
        from .utils import sync_main_window_file

        if new_document:
            clear_document(mw)
        sync_main_window_file(mw, path, context)

        from .gui import QEResultAnalyzerDialog

        win = QEResultAnalyzerDialog(mw, parser, path, context)
        context.register_window("analyzer", win)

        win.show()
        win.raise_()
        win.activateWindow()

        QApplication.processEvents()
        drawn = win.load_structure_3d(fit_camera=True)
        if new_document:
            start_history(mw)
        if not drawn:
            win.warn_not_drawn()
        QApplication.processEvents()
    # Plugin boundary, as above
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.error("Opening the analyzer window for %s failed: %s", path, e, exc_info=True)
        QMessageBox.critical(mw, "Error", f"Could not open the analyzer window:\n{e}")
        return None
    return True


def _open_qe_analyzer_empty(context):
    """Open the analyzer window with no file loaded, or raise the open one."""
    QApplication.processEvents()
    mw = context.get_main_window()

    existing = context.get_window("analyzer")
    if existing is not None:
        try:
            existing.show()
            existing.raise_()
            existing.activateWindow()
            return
        except (RuntimeError, AttributeError) as e:
            logging.warning("Could not re-raise the existing analyzer window: %s", e)

    from .gui import QEResultAnalyzerDialog
    from .parser import QEParser

    win = QEResultAnalyzerDialog(mw, QEParser(), "", context)
    context.register_window("analyzer", win)

    win.show()
    win.raise_()
    win.activateWindow()
    QApplication.processEvents()


def _on_document_reset(context):
    """Close the analyzer window on File->New, so it no longer shows the old file."""
    win = context.get_window("analyzer")
    # Not while that window clears the document for the file it is opening.
    if win is not None and getattr(win, "opening", False) is not True:
        try:
            win._suppress_restore = True
            win.close()
        except (RuntimeError, AttributeError) as e:
            logging.warning(
                "Could not close the analyzer window on document reset: %s", e
            )


def is_qe_output(path):
    """Whether the start of *path* identifies it as pw.x output.

    Decoded by its byte-order mark as loading.read_qe_text does: Windows
    PowerShell's ``pw.x > out`` writes UTF-16 with a BOM.
    """
    with open(path, "rb") as f:
        # Two bytes a character covers HEADER_CHARS of UTF-16 too.
        raw = f.read(2 * HEADER_CHARS)
    if raw.startswith(_UTF16_BOMS):
        header = raw.decode("utf-16", errors="ignore")
    else:
        header = raw.decode("utf-8-sig", errors="ignore")
    # "^" in MULTILINE mode starts a line only after "\n", not a lone "\r".
    return _PWSCF_HEADER.search(header.replace("\r", "\n")) is not None


def _can_decline(context):
    """Whether the host lets an opener decline with False (MoleditPy 5.2.0).

    An older host takes False as handled, so there the file is passed on by raising.
    """
    version = getattr(context, "moleditpy_version", "")
    try:
        return tuple(int(part) for part in version.split(".")[:2]) >= (5, 2)
    except (AttributeError, ValueError):
        return False


def _open_for_host(path, context):
    """Open *path* for MoleditPy, which names its document after any opened file.

    A file that was not opened must not rename a document that stays. With no document,
    None counts as handled: at its start, MoleditPy would hand a declined file to the
    next opener, and the ORCA analyzer takes any .out without looking.
    """
    from .document import has_document

    opened = _open_qe_file(path, context)
    if opened or not has_document(context.get_main_window()):
        return None if opened is False else opened
    if _can_decline(context):
        return False
    raise ValueError(f"{path} was not opened: the open document stays")


def initialize(context):
    """Initialize the Quantum ESPRESSO Result Analyzer plugin.

    .out and .log are shared with other programs' results, so the openers look
    at the file and decline anything else: the host then offers it to the next
    opener, which is how a Gaussian .log still reaches the Gaussian analyzer.
    """
    global _context
    _context = context

    def open_qe_file(path):
        if not is_qe_output(path):
            if _can_decline(context):
                return False
            raise ValueError(f"{path} is not Quantum ESPRESSO output")
        return _open_for_host(path, context)

    def handle_drop(path):
        if path.lower().endswith(OUTPUT_EXTENSIONS):
            try:
                if is_qe_output(path):
                    _open_qe_file(path, context)
                    return True
            except (OSError, ValueError) as e:
                logging.warning(
                    "Could not read dropped file %s to check for a "
                    "Quantum ESPRESSO header: %s",
                    path,
                    e,
                )
        return False

    for extension in OUTPUT_EXTENSIONS:
        context.register_file_opener(extension, open_qe_file, priority=110)
    context.register_drop_handler(handle_drop, priority=110)
    context.register_document_reset_handler(lambda: _on_document_reset(context))

    context.add_menu_action(
        "Extensions/Quantum ESPRESSO Result Analyzer",
        lambda: _open_qe_analyzer_empty(context),
    )


def run(mw):  # pylint: disable=unused-argument  # host calls run(mw); reopens via module context
    """Legacy run() entry: open the analyzer without a file."""
    context = _context
    if context is None:
        return

    _open_qe_analyzer_empty(context)
