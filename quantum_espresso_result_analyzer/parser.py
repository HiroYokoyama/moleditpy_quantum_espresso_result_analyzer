"""QEParser: reads pw.x output into one ``data`` dict, step by step.

The parse steps follow GaussianParser: each fills part of ``self.data`` and
every window reads from that dict. Steps grow into topic mixins as the windows
that need them are added; see docs/DESIGN.md.
"""

import re

__all__ = ["ParseCancelled", "QEParser"]

_VERSION = re.compile(r"^\s*Program PWSCF v\.(\S+)\s+starts", re.MULTILINE)
_ERROR_BAR = "%%%%%%%%%%"
_ERROR_ROUTINE = re.compile(r"Error in routine\s+(\S+)\s*\((-?\d+)\):")


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


class QEParser:
    """Parser for pw.x output files."""

    def __init__(self):
        self.filename = ""
        self.raw_content = ""
        self.lines = []
        self._reset_data()

    def _reset_data(self):
        """Discard every result derived from the previous input."""
        self.data = {
            "program": None,
            "version": None,
            "termination_status": "Running",
            "error": None,  # {"routine", "code", "message"} when pw.x stopped on one
            "atoms": [],
            "coords": [],
            "lattice": [],  # 3x3 cell, Angstrom
            "charge": 0,
            "scf_traces": [],
            "scan_steps": [],
            "gradients": [],
        }

    #: (method name, label) in execution order.
    PARSE_STEPS = (("parse_basic", "Reading job information"),)

    def load_from_memory(self, content, filename="", progress=None):
        """Store the output text and run parse_all on it."""
        self._reset_data()
        self.filename = filename
        self.raw_content = content
        self.lines = content.splitlines()
        self.parse_all(progress=progress)

    def parse_all(self, progress=None):
        """Run every parse step.

        *progress* is called as ``progress(done, total, label)`` before each
        step and once when finished; it may raise ``ParseCancelled`` to abort.
        """
        total = len(self.PARSE_STEPS)
        for done, (method, label) in enumerate(self.PARSE_STEPS):
            if progress is not None:
                progress(done, total, label)
            getattr(self, method)()
        if progress is not None:
            progress(total, total, "Finished")

    def parse_basic(self):
        """Program, version and how the run ended."""
        match = _VERSION.search(self.raw_content)
        if match:
            self.data["program"] = "PWSCF"
            self.data["version"] = match.group(1)
        error = self._error_block()
        if error is not None:
            self.data["error"] = error
            text = f"{error['routine']}: {error['message']}".strip(": ")
            self.data["termination_status"] = f"Error termination ({text})"
        elif any(line.strip() == "JOB DONE." for line in self.lines[-50:]):
            self.data["termination_status"] = "Terminated normally"

    def _error_block(self):
        """The routine, code and message of the last error pw.x printed, or None."""
        found = None
        for i, line in enumerate(self.lines):
            match = _ERROR_ROUTINE.search(line)
            if not match or i == 0 or _ERROR_BAR not in self.lines[i - 1]:
                continue
            message = []
            for follow in self.lines[i + 1 :]:
                if _ERROR_BAR in follow:
                    break
                if follow.strip():
                    message.append(follow.strip())
            found = {
                "routine": match.group(1),
                "code": int(match.group(2)),
                "message": " ".join(message),
            }
        return found
