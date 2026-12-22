"""QEParser: reads pw.x output into one ``data`` dict, step by step.

The parse steps follow GaussianParser: each fills part of ``self.data`` and
every window reads from that dict. The steps live in topic mixins.
"""

import re

from .parser_electronic import _ElectronicParsingMixin
from .parser_steps import _StepsParsingMixin
from .parser_structure import _StructureParsingMixin

__all__ = ["ParseCancelled", "QEParser"]

#: Before 6.2 the banner carries the svn revision: "v.6.1 (svn rev. 13369) starts".
_VERSION = re.compile(
    r"^\s*Program PWSCF v\.(\S+)(?:\s+\(svn rev\.\s*\d+\))?\s+starts", re.MULTILINE
)
#: pw.x names its input but does not echo it; "standard input" means stdin.
_SCF_DONE = re.compile(r"^!\s+total energy")
_INPUT_FILE = re.compile(r"^\s*Reading input from (.+?)\s*$", re.MULTILINE)
_ERROR_BAR = "%%%%%%%%%%"
#: The banner each pw.x run starts with; a file may hold several runs.
_BANNER = "Program PWSCF v."
#: A relax that stopped without converging the geometry.
_GEOMETRY_FAILED = (
    "The maximum number of steps has been reached.",
    "bfgs failed",
    "Maximum number of iterations reached",  # vcsmd (damped cell dynamics)
)
_GEOMETRY_DONE = (
    "bfgs converged",
    "Damped Dynamics: convergence achieved",
    "FIRE: convergence achieved",
    "convergence achieved, Efinal=",  # vcsmd (damped cell dynamics)
)
#: What pw.x prints when it stops early on purpose, and the status it means:
#: max_seconds, or the exit file (prefix.EXIT) or a signal.
_STOPPED = (
    ("Maximum CPU time exceeded", "Terminated (stopped at max_seconds)"),
    ("Program stopped by user request", "Terminated (stopped by user request)"),
)
_ERROR_ROUTINE = re.compile(r"Error in routine\s+(\S+)\s*\((-?\d+)\):")
_NUM_TEXT = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
#: conv_thr as pw.x prints it at the start, and as a relax tightens it.
_SCF_THRESHOLD = re.compile(
    rf"^\s*(?:(?:scf )?convergence threshold|new conv_thr)\s*=\s*({_NUM_TEXT})"
)
_SCF_ACCURACY = re.compile(rf"^\s*estimated scf accuracy\s+<\s+({_NUM_TEXT})\s+Ry")


def _printed_bounds(text):
    """(low, high): the range a number printed with *text*'s digits stands for.

    pw.x rounds what it prints ("1.0E-08", "0.00000010"), so a comparison
    of two printed values only says something when their ranges do not touch.
    """
    match = re.match(r"[-+]?\d*\.?(\d*)(?:[EeDd]([-+]?\d+))?$", text)
    value = float(text.replace("D", "E").replace("d", "e"))
    if not match:
        return value, value
    half = 0.5 * 10.0 ** (int(match.group(2) or 0) - len(match.group(1)))
    return value - half, value + half


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


class QEParser(_StructureParsingMixin, _ElectronicParsingMixin, _StepsParsingMixin):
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
            "input_file": None,  # as pw.x names it, e.g. "si.in"
            "termination_status": "Running",
            "unconverged_scf": [],  # 1-based SCF cycles that ended above conv_thr
            "error": None,  # {"routine", "code", "message"} when pw.x stopped on one
            "calculation": None,
            "atoms": [],
            "coords": [],  # Angstrom
            "lattice": [],  # 3x3 cell, Angstrom
            "alat_bohr": None,
            "species": {},  # atom label -> element, from the pseudopotential table
            "isolated_molecule": False,
            "structures": [],  # every structure printed, first to last
            # Per atom, which of x, y, z may move (if_pos); None when all may.
            "free_axes": None,
            "scf_traces": [],
            "energies_ry": [],  # every converged ("!") total energy
            "final_energy_ry": None,
            "final_energy_ev": None,
            "makov_payne_energy_ry": None,  # "Total+Makov-Payne energy" of the last SCF
            "optimized_energy_ry": None,  # "Final energy" / "Final enthalpy"
            "optimized_quantity": None,  # "energy" or "enthalpy"
            "bfgs": None,  # {"scf_cycles", "steps"} when BFGS converged
            "fermi_energy_ev": None,
            "fermi_energies_ev": None,  # [up, down] of a spin-polarized metal
            "homo_ev": None,
            "lumo_ev": None,
            "scan_steps": [],  # one per converged SCF: structure, energy (Eh), forces
            "gradients": [],  # last step, minus the force in Ry/Bohr
            "forces_ry": [],
            "total_force_ry": None,
            "pressure_kbar": None,
            "stress_kbar": None,
            "energy_components": [],
            "settings": [],
            "noncollinear": False,  # one electron per band, not two
            "total_magnetization": None,  # noncollinear: the vector's length
            "total_magnetization_vector": None,  # [mx, my, mz], noncollinear
            "absolute_magnetization": None,
            "site_moments": [],  # noncollinear sites add "vector"; magnetization = |m|
            "site_moments_warning": None,  # why the moments can be stale
            "wall_time": None,
            "bands": None,
            "kpoint_list": [],  # [{"k": [kx, ky, kz] (2pi/alat), "weight"}]
            "converged": False,  # a relax or vc-relax that reached its thresholds
            "symmetry": None,
            "timing": [],  # [{"routine", "cpu", "wall", "calls", "group"}]
        }

    #: (progress, done, total, label) of the step parse_all is running, or None.
    _running_step = None

    #: (method name, label) in execution order.
    PARSE_STEPS = (
        ("parse_basic", "Reading job information"),
        ("parse_calculation", "Reading the calculation type"),
        ("parse_structure", "Reading structures"),
        ("parse_scf_traces", "Reading SCF iterations"),
        ("parse_energies", "Reading energies"),
        ("parse_steps", "Reading ionic steps and forces"),
        ("parse_energy_terms", "Reading energy terms"),
        ("parse_settings", "Reading run settings"),
        ("parse_bands", "Reading eigenvalues"),
    )

    def load_from_memory(self, content, filename="", progress=None):
        """Store the output text and run parse_all on it."""
        self._reset_data()
        self.filename = filename
        if content and not content.endswith(("\n", "\r")):
            # pw.x ends every line: an unended last line is still being
            # written, and a number in it may be cut short.
            content = content[: max(content.rfind("\n"), content.rfind("\r")) + 1]
        self.raw_content = content
        self.lines = content.splitlines()
        self._keep_last_run()
        self.parse_all(progress=progress)

    def _keep_last_run(self):
        """Keep only the last pw.x run of a file that holds several.

        A job script may append runs to one output file; every step reads
        the current (last) run only, even when it is still at its start.
        ``raw_content`` and ``lines`` both start at that run's banner.
        """
        starts = [i for i, line in enumerate(self.lines) if _BANNER in line]
        if len(starts) < 2:
            return
        self.lines = self.lines[starts[-1] :]
        self.raw_content = "\n".join(self.lines) + "\n"

    def parse_all(self, progress=None):
        """Run every parse step.

        *progress* is called as ``progress(done, total, label)`` before each
        step and once when finished; it may raise ``ParseCancelled`` to abort.
        """
        total = len(self.PARSE_STEPS)
        try:
            for done, (method, label) in enumerate(self.PARSE_STEPS):
                if progress is not None:
                    progress(done, total, label)
                    self._running_step = (progress, done, total, label)
                getattr(self, method)()
        finally:
            self._running_step = None
        if progress is not None:
            progress(total, total, "Finished")

    def _step_fraction(self, fraction):
        """Report how much of a long step is done; the callback may cancel it."""
        if self._running_step is not None:
            progress, done, total, label = self._running_step
            progress(done + fraction, total, label)

    def parse_basic(self):
        """Program, version and how the run ended."""
        match = _VERSION.search(self.raw_content)
        if match:
            self.data["program"] = "PWSCF"
            self.data["version"] = match.group(1)
        match = _INPUT_FILE.search(self.raw_content)
        if match and match.group(1) != "standard input":
            self.data["input_file"] = match.group(1)
        error = self._error_block()
        stopped = self._stop_status()
        if error is not None:
            self.data["error"] = error
            text = f"{error['routine']}: {error['message']}".strip(": ")
            self.data["termination_status"] = f"Error termination ({text})"
        elif stopped is not None:
            self.data["termination_status"] = stopped
        elif self._last_scf_unconverged():
            self.data["termination_status"] = "SCF not converged"
        elif any(line.strip() == "JOB DONE." for line in reversed(self.lines)):
            # Anywhere in the run: MPI and the compiler's runtime can print a
            # line per process after it.
            missed, count = self._scf_missed_threshold()
            self.data["unconverged_scf"] = missed
            if missed and missed[-1] == count:
                self.data["termination_status"] = "Terminated (SCF not converged)"
            elif missed:
                self.data["termination_status"] = (
                    f"Terminated (SCF not converged in {len(missed)} of {count} steps)"
                )
            elif self._geometry_unconverged():
                self.data["termination_status"] = "Terminated (geometry not converged)"
            else:
                self.data["termination_status"] = "Terminated normally"
        self.data["converged"] = self._geometry_converged()
        self.data["noncollinear"] = (
            "Noncollinear calculation" in self.raw_content
            or "Non magnetic calculation with spin-orbit" in self.raw_content
        )

    def _stop_status(self):
        """The status of a run pw.x stopped early on purpose, or None.

        pw.x then saves a restart and still ends with "JOB DONE.", leaving an
        SCF or an ionic run unfinished.
        """
        for line in self.lines:
            for text, status in _STOPPED:
                if text in line:
                    return status
        return None

    def _last_scf_unconverged(self):
        """Whether the last SCF of the run ended with "convergence NOT achieved".

        An earlier SCF that did not converge (scf_must_converge=.false.) is
        not the run's outcome when a later one converged.
        """
        not_converged = converged = -1
        for i, line in enumerate(self.lines):
            if "convergence NOT achieved" in line:
                not_converged = i
            elif "convergence has been achieved" in line or line.startswith("!"):
                converged = i
        return not_converged > converged

    def _scf_missed_threshold(self):
        """(missed, count): the 1-based SCF cycles that ended above conv_thr.

        With scf_must_converge = .false. pw.x stops an SCF at electron_maxstep
        and still prints "convergence has been achieved" (QE 7.x), so the
        only sign is the final estimated accuracy, which pw.x compares with
        conv_thr. Hybrid-functional runs tune the inner threshold themselves
        and report their own outcome, so they are left out.
        """
        if "EXX-fraction" in self.raw_content:
            return [], 0
        missed = []
        threshold = None
        count = 0
        for i, line in enumerate(self.lines):
            match = _SCF_THRESHOLD.match(line)
            if match:
                threshold = match.group(1)
                continue
            # GC-SCF also prints "!    total charge of GC-SCF" after each SCF.
            if not _SCF_DONE.match(line):
                continue
            count += 1
            if threshold is None:
                continue
            for after in self.lines[i + 1 : i + 6]:
                match = _SCF_ACCURACY.match(after)
                if match:
                    low = _printed_bounds(match.group(1))[0]
                    if low >= _printed_bounds(threshold)[1]:
                        missed.append(count)
                    break
        return missed, count

    def _geometry_converged(self):
        """Whether a relax or vc-relax reached its thresholds (BFGS or damped)."""
        if self._ionic_kind() not in ("relax", "vc-relax"):
            return False
        return any(done in self.raw_content for done in _GEOMETRY_DONE)

    def _geometry_unconverged(self):
        """Whether a relax stopped at nstep or on a BFGS failure, unconverged."""
        text = self.raw_content
        if any(done in text for done in _GEOMETRY_DONE):
            return False
        if self._ionic_kind() not in ("relax", "vc-relax"):
            return False  # md also stops at "The maximum number of steps"
        return any(failed in text for failed in _GEOMETRY_FAILED)

    def _error_block(self):
        """The routine, code and message of the last error pw.x printed, or None."""
        found = None
        for i, line in enumerate(self.lines):
            match = _ERROR_ROUTINE.search(line)
            if not match or i == 0 or _ERROR_BAR not in self.lines[i - 1]:
                continue
            message = []
            for j in range(i + 1, len(self.lines)):
                follow = self.lines[j]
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
