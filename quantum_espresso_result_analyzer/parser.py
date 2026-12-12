"""QEParser: reads pw.x output into one ``data`` dict, step by step.

The parse steps follow GaussianParser: each fills part of ``self.data`` and
every window reads from that dict. The steps live in topic mixins.
"""

import re

from .parser_electronic import _ElectronicParsingMixin
from .parser_steps import _StepsParsingMixin
from .parser_structure import _StructureParsingMixin

__all__ = ["ParseCancelled", "QEParser"]

_VERSION = re.compile(r"^\s*Program PWSCF v\.(\S+)\s+starts", re.MULTILINE)
#: pw.x names its input but does not echo it; "standard input" means stdin.
_INPUT_FILE = re.compile(r"^\s*Reading input from (.+?)\s*$", re.MULTILINE)
_ERROR_BAR = "%%%%%%%%%%"
#: The banner each pw.x run starts with; a file may hold several runs.
_BANNER = "Program PWSCF v."
#: A relax that stopped without converging the geometry.
_GEOMETRY_FAILED = ("The maximum number of steps has been reached.", "bfgs failed")
_ERROR_ROUTINE = re.compile(r"Error in routine\s+(\S+)\s*\((-?\d+)\):")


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
            "error": None,  # {"routine", "code", "message"} when pw.x stopped on one
            "calculation": None,
            "atoms": [],
            "coords": [],  # Angstrom
            "lattice": [],  # 3x3 cell, Angstrom
            "alat_bohr": None,
            "species": {},  # atom label -> element, from the pseudopotential table
            "isolated_molecule": False,
            "structures": [],  # every structure printed, first to last
            "scf_traces": [],
            "energies_ry": [],  # every converged ("!") total energy
            "final_energy_ry": None,
            "final_energy_ev": None,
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
            "total_magnetization": None,
            "absolute_magnetization": None,
            "site_moments": [],
            "wall_time": None,
            "bands": None,
            "kpoint_list": [],  # [{"k": [kx, ky, kz] (2pi/alat), "weight"}]
            "symmetry": None,
            "timing": [],  # [{"routine", "cpu", "wall", "calls", "group"}]
        }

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
        match = _INPUT_FILE.search(self.raw_content)
        if match and match.group(1) != "standard input":
            self.data["input_file"] = match.group(1)
        error = self._error_block()
        if error is not None:
            self.data["error"] = error
            text = f"{error['routine']}: {error['message']}".strip(": ")
            self.data["termination_status"] = f"Error termination ({text})"
        elif self._last_scf_unconverged():
            self.data["termination_status"] = "SCF not converged"
        elif any(line.strip() == "JOB DONE." for line in self.lines[-50:]):
            if self._geometry_unconverged():
                self.data["termination_status"] = "Terminated (geometry not converged)"
            else:
                self.data["termination_status"] = "Terminated normally"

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

    def _geometry_unconverged(self):
        """Whether a relax stopped at nstep or on a BFGS failure, unconverged."""
        if "bfgs converged" in self.raw_content:
            return False
        if "Geometry Optimization" not in self.raw_content:
            return False  # md also stops at "The maximum number of steps"
        return any(text in self.raw_content for text in _GEOMETRY_FAILED)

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
