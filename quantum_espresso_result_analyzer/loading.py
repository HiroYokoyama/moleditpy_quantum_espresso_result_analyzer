"""Reading and parsing pw.x output off the GUI thread, behind a progress dialog.

A worker thread reads the file and builds the parser while the GUI thread
keeps the progress dialog painted and its Cancel button live. The worker
touches no Qt object and the GUI thread touches no parser until the worker
has finished, so a parser is never used by two threads at once.
"""

import logging
import os
import queue
import threading

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QProgressDialog

from .parser import ParseCancelled, QEParser

#: Tried in order for BOM-less files. UTF-16 is deliberately absent: almost any
#: even-length byte string decodes as UTF-16, so a cp1252 file would come back
#: as CJK garbage instead of reaching the 8-bit codecs. latin-1 never fails, so
#: it must stay last.
ENCODINGS = ("utf-8", "cp1252", "latin-1")

_UTF16_BOMS = (b"\xff\xfe", b"\xfe\xff")

#: Reading counts as this fraction of the whole load in the progress bar.
_READ_FRACTION = 0.25

#: Don't flash a dialog for a small file that loads instantly (ms).
_MIN_DURATION_MS = 300

#: How long the GUI thread waits for the worker between event pumps (s).
_POLL_SECONDS = 0.03

#: Held while a load runs: a drop or a Reload handled while the GUI thread
#: pumps events must not start a second load inside the first.
_LOAD_LOCK = threading.Lock()


def read_qe_text(path: str) -> str:
    """Return the text of *path*, trying several encodings.

    UTF-16 is used only when the file starts with its byte-order mark.
    Undecodable bytes are replaced rather than failing the load; I/O errors
    propagate.
    """
    with open(path, "rb") as f:
        raw = f.read()
    if raw.startswith(_UTF16_BOMS):
        text = raw.decode("utf-16", errors="replace")
        return text.replace("\r\n", "\n").replace("\r", "\n")
    for enc in ENCODINGS:
        try:
            text = raw.decode(enc)
        except UnicodeError:
            continue
        return text.replace("\r\n", "\n").replace("\r", "\n")
    return raw.decode("utf-8", errors="replace")


class LoadBusy(RuntimeError):
    """Raised when a load is asked for while another one is still running."""


def loading_in_progress():
    """Whether a file is being loaded right now."""
    return _LOAD_LOCK.locked()


class LoadProgress:
    """Modal progress dialog for one file load; used on the GUI thread only."""

    def __init__(self, parent, path):
        # An Event, so the worker sees Cancel the moment the slot runs.
        self.cancel_event = threading.Event()
        self._dlg = QProgressDialog(
            f"Reading {os.path.basename(path)}...", "Cancel", 0, 100, parent
        )
        self._dlg.setWindowTitle("Loading Quantum ESPRESSO Output")
        self._dlg.setWindowModality(Qt.WindowModality.WindowModal)
        self._dlg.setMinimumDuration(_MIN_DURATION_MS)
        self._dlg.setAutoClose(False)
        self._dlg.setAutoReset(False)
        # A signal, not wasCanceled(): polling a permissive test stub would
        # read as cancelled and abort every load.
        try:
            self._dlg.canceled.connect(self._on_cancel)
        except (AttributeError, TypeError) as exc:
            logging.debug("LoadProgress: cancel not wired: %s", exc)
        self._dlg.setValue(0)
        QApplication.processEvents()

    @property
    def cancelled(self):
        """Whether the user cancelled the progress dialog."""
        return self.cancel_event.is_set()

    def _on_cancel(self):
        """Record that the dialog's Cancel button was clicked."""
        self.cancel_event.set()

    def show(self, fraction, label):
        """Show one progress update, unless the dialog was cancelled or closed."""
        # Qt hides and resets a cancelled dialog; a later setValue would bring it back.
        if self.cancelled or self._dlg is None:
            return
        try:
            self._dlg.setLabelText(label)
            self._dlg.setValue(int(fraction * 100))
        except RuntimeError as exc:  # its parent window was deleted meanwhile
            logging.warning(
                "LoadProgress: updating the dialog to %r failed: %s", label, exc
            )
            self._dlg = None

    @staticmethod
    def pump():
        """Let Qt repaint and deliver input, the Cancel click among it."""
        QApplication.processEvents()

    def close(self):
        """Hide and dispose of the progress dialog; later calls do nothing."""
        dlg, self._dlg = self._dlg, None
        if dlg is None:
            return
        try:
            dlg.hide()
            dlg.close()
            dlg.deleteLater()
        except (AttributeError, RuntimeError) as exc:
            logging.debug("LoadProgress: hide/close/delete failed: %s", exc)


class LoadWorker:
    """Reads and parses one file; meant to run on a thread of its own.

    It shares only thread-safe state with the GUI thread: the ``cancel``
    event, which the parse checks between its steps and inside the long
    ones, and the ``updates`` queue of ``(fraction, label)`` reports. Its
    ``parser`` and ``error`` are read only once it has finished.
    """

    def __init__(self, path, cancel=None):
        self.path = path
        self.cancel = cancel if cancel is not None else threading.Event()
        self.updates = queue.Queue()
        self.parser = None
        self.error = None

    def on_parse_step(self, done, total, label):
        """Queue the progress of parse_all; raise ParseCancelled once cancelled."""
        if self.cancel.is_set():
            raise ParseCancelled(label)
        frac = _READ_FRACTION + (1.0 - _READ_FRACTION) * (done / max(total, 1))
        self.updates.put((frac, label if done >= total else f"{label}..."))

    def run(self):
        """Read and parse the file, keeping the parser or the error for the caller."""
        try:
            content = read_qe_text(self.path)
            if self.cancel.is_set():
                return
            self.updates.put(
                (_READ_FRACTION, f"Parsing {os.path.basename(self.path)}...")
            )
            parser = QEParser()
            parser.load_from_memory(content, self.path, progress=self.on_parse_step)
            self.parser = parser
        except ParseCancelled:
            self.parser = None
        # Handed to the GUI thread, which re-raises it to the caller unchanged.
        except BaseException as exc:  # noqa: BLE001  # pylint: disable=broad-exception-caught
            self.error = exc


def _show_updates(worker, progress):
    """Show every progress report the worker queued since the last call."""
    while True:
        try:
            fraction, label = worker.updates.get_nowait()
        except queue.Empty:
            return
        progress.show(fraction, label)


def run_load(worker, progress, start_thread=True):
    """Run *worker* while keeping *progress* live; its parser, or None if cancelled.

    With *start_thread* false the worker runs on the calling thread first,
    which lets tests drive the same hand-over without a second thread.
    """
    if progress.cancelled:
        worker.cancel.set()
    thread = None
    if start_thread:
        thread = threading.Thread(target=worker.run, name="qe-output-load", daemon=True)
        thread.start()
    else:
        worker.run()
    try:
        while True:
            # Read before draining, so the last reports are shown before leaving.
            alive = thread is not None and thread.is_alive()
            _show_updates(worker, progress)
            progress.pump()
            if progress.cancelled:
                worker.cancel.set()
            if not alive:
                break
            thread.join(_POLL_SECONDS)
    except BaseException:
        # Never leave a worker running behind the caller's back.
        worker.cancel.set()
        if thread is not None:
            thread.join()
        raise
    if worker.error is not None:
        raise worker.error
    if worker.cancel.is_set():
        return None
    return worker.parser


def load_qe_parser(path, parent):
    """Read and parse *path* on a worker thread behind a progress dialog.

    Blocks the caller, not the event loop: returns a loaded
    :class:`QEParser`, or ``None`` if the user cancelled. Errors raised
    while reading or parsing are re-raised here for the caller to report;
    :class:`LoadBusy` is raised if another load is still running.
    """
    if not _LOAD_LOCK.acquire(blocking=False):  # pylint: disable=consider-using-with
        raise LoadBusy(
            f"Another output file is still loading; open {os.path.basename(path)} "
            "again when it has finished."
        )
    try:
        progress = LoadProgress(parent, path)
        try:
            return run_load(LoadWorker(path, progress.cancel_event), progress)
        finally:
            progress.close()
    finally:
        _LOAD_LOCK.release()
