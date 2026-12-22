"""Electronic parsing: SCF iterations, total energies and the Fermi level or HOMO/LUMO."""

import math
import os
import re

from .constants import RY_TO_EV
from .klabels import input_candidates

_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_ITERATION = re.compile(r"^\s*iteration #\s*(\d+)")
#: The energies are F17.8: from 1e6 Ry on, they touch the "=".
_TOTAL = re.compile(rf"^\s*total energy\s+=\s*({_NUM})\s+Ry")
_FINAL = re.compile(rf"^!+\s+total energy\s+=\s*({_NUM})\s+Ry")
_ACCURACY = re.compile(rf"^\s*estimated scf accuracy\s+<\s+({_NUM})\s+Ry")
_MAGNET = re.compile(
    rf"^\s*(total|absolute) magnetization\s+=\s+({_NUM})\s+Bohr mag/cell"
)
#: Noncollinear runs print the total magnetization as a vector.
_MAGNET_VECTOR = re.compile(
    rf"^\s*total magnetization\s+=\s+({_NUM})\s+({_NUM})\s+({_NUM})\s+Bohr mag/cell"
)
#: calculation = 'nscf' in the &CONTROL namelist of an input file.
_INPUT_CALCULATION = re.compile(
    r"^\s*calculation\s*=\s*['\"]([A-Za-z-]+)['\"]", re.IGNORECASE | re.MULTILINE
)
_FERMI = re.compile(rf"the Fermi energy is\s+({_NUM})\s+ev")
_FERMI_SPIN = re.compile(
    rf"the spin up/dw Fermi energies are\s+({_NUM})\s+({_NUM})\s+ev"
)
_HOMO = re.compile(rf"highest occupied level \(ev\):\s+({_NUM})")
_HOMO_LUMO = re.compile(
    rf"highest occupied, lowest unoccupied level \(ev\):\s+({_NUM})\s+({_NUM})"
)
_OPT_FINAL = re.compile(rf"^\s*Final (energy|enthalpy)\s+=\s+({_NUM})\s+Ry")
_MAKOV_PAYNE = re.compile(rf"^!\s*Total\+Makov-Payne energy\s*=\s*({_NUM})\s+Ry")
_BFGS_DONE = re.compile(r"bfgs converged in\s+(\d+) scf cycles and\s+(\d+) bfgs steps")
_NSTEP = re.compile(r"^\s*nstep\s*=\s*\d+", re.MULTILINE)
_FORCE_THRESH = re.compile(rf"^\s*force convergence thresh\.\s*=\s*({_NUM})")
#: The sections of MD (Verlet, thermostats) and of over-damped Langevin MD.
_MD_SECTIONS = ("Molecular Dynamics Calculation", "Langevin Dynamics Calculation")
#: The sections of BFGS, damped dynamics and FIRE, and the block they end with.
_RELAX_SECTIONS = (
    "Geometry Optimization",
    "Damped Dynamics Calculation",
    "Minimization using the FIRE algorithm",
    "Begin final coordinates",
)
#: Verlet's step line, which a restarted MD prints without the section above
#: (verlet skips md_init when the md restart file exists).
_VERLET_STEP = re.compile(
    r"Entering Dynamics:\s+iteration\s*=\s*\d+\s*\n\s*time\s*=\s*\S+\s+pico-seconds"
)
#: Step lines of FIRE and BFGS, which a restarted relax prints without its section.
_RELAX_STEPS = ("Entering FIRE :", "number of bfgs steps")
#: The step line of vcsmd (variable-cell MD and damped cell dynamics):
#: "Entering Dynamics;  it =     1   time =  0.00000 pico-seconds".
_VCSMD_STEP = "Entering Dynamics;"
#: Header lines only a variable-cell run prints.
_CELL_HEADER = (
    "press convergence thresh",
    "cell mass",
    "Wentzcovitch",
    "Parrinello-Rahman",
)


def _f(text):
    """A Fortran number, D exponent included."""
    return float(text.replace("D", "E").replace("d", "e"))


def converged_energy_lines(lines):
    """(line index, Ry) of each converged ionic-step total energy.

    These are the ``!`` lines; with a hybrid functional pw.x also marks the
    end of each outer EXX loop with ``!!``, and then only the ``!!`` lines
    are converged ionic-step energies (the ``!`` ones are inner SCFs).
    """
    found = []
    for i, line in enumerate(lines):
        if line.startswith("!"):
            match = _FINAL.match(line)
            if match:
                found.append((i, line.startswith("!!"), _f(match.group(1))))
    if any(double for _, double, _ in found):
        return [(i, e) for i, double, e in found if double]
    if found and any("EXX-fraction" in line for line in lines):
        # A hybrid run still in its first outer EXX loop: its "!" lines are
        # inner SCFs of one step, and the latest is the best estimate yet.
        i, _, e = found[-1]
        return [(i, e)]
    return [(i, e) for i, _, e in found]


class _ElectronicParsingMixin:
    """Fills scf_traces, the energies and the calculation type."""

    def parse_scf_traces(self):
        """One block per SCF run, with every iteration's energy and accuracy."""
        traces = []
        current = None
        last = None
        closed = False  # the last iteration's "!" line has been read
        for line in self.lines:
            if "Self-consistent Calculation" in line:
                current = {"step": f"SCF {len(traces) + 1}", "iterations": []}
                traces.append(current)
                last = None
                closed = False
                continue
            if current is None:
                continue
            match = _ITERATION.match(line)
            if match:
                last = {"iter": int(match.group(1)), "energy": None, "accuracy": None}
                current["iterations"].append(last)
                closed = False
                continue
            match = _TOTAL.match(line) or _FINAL.match(line)
            if match and last is not None:
                # After its "!" line, later energies (the EXX refinement, the
                # "!!" line) belong to no iteration of this SCF.
                if not closed:
                    last["energy"] = _f(match.group(1))
                    if _FINAL.match(line):
                        current["converged_energy"] = last["energy"]
                        closed = True
                continue
            match = _ACCURACY.match(line)
            if match and last is not None:
                last["accuracy"] = _f(match.group(1))
                continue
            match = _MAGNET.match(line)
            if match and last is not None:
                key = (
                    "magnetization"
                    if match.group(1) == "total"
                    else "abs_magnetization"
                )
                last[key] = _f(match.group(2))
                continue
            match = _MAGNET_VECTOR.match(line)
            if match and last is not None:
                # The vector's length, as the final total magnetization.
                last["magnetization"] = math.sqrt(
                    sum(_f(match.group(k)) ** 2 for k in (1, 2, 3))
                )
                last["magnetization_is_length"] = True
        for trace in traces:
            # The last iteration's energy is printed only once, as the "!" line.
            trace["iterations"] = [
                d for d in trace["iterations"] if d["energy"] is not None
            ]
        kept = [t for t in traces if t["iterations"]]
        for n, trace in enumerate(kept, start=1):
            # Named after filtering, so the names run on without gaps.
            trace["step"] = f"SCF {n}"
        self.data["scf_traces"] = kept

    def parse_energies(self):
        """Final energy, the Fermi level or HOMO/LUMO, and the number of ionic steps."""
        converged = converged_energy_lines(self.lines)
        finals = [energy for _, energy in converged]
        fermi, homo, lumo = None, None, None
        for line in self.lines:
            match = _FERMI.search(line)
            if match:
                fermi = _f(match.group(1))
                continue
            match = _FERMI_SPIN.search(line)
            if match:
                fermi = (_f(match.group(1)), _f(match.group(2)))
                continue
            match = _HOMO_LUMO.search(line)
            if match:
                homo, lumo = _f(match.group(1)), _f(match.group(2))
                continue
            match = _HOMO.search(line)
            if match:
                homo, lumo = _f(match.group(1)), None
        self.data["energies_ry"] = finals
        self.data["final_energy_ry"] = finals[-1] if finals else None
        self.data["final_energy_ev"] = finals[-1] * RY_TO_EV if finals else None
        for line in self.lines[converged[-1][0] + 1 :] if converged else []:
            match = _MAKOV_PAYNE.match(line)
            if match:
                self.data["makov_payne_energy_ry"] = _f(match.group(1))
        if isinstance(fermi, tuple):
            self.data["fermi_energies_ev"] = list(fermi)
        else:
            self.data["fermi_energy_ev"] = fermi
        self.data["homo_ev"] = homo
        self.data["lumo_ev"] = lumo
        for line in self.lines:
            match = _OPT_FINAL.match(line)
            if match:
                self.data["optimized_quantity"] = match.group(1)
                self.data["optimized_energy_ry"] = _f(match.group(2))
        match = _BFGS_DONE.search(self.raw_content)
        if match:
            self.data["bfgs"] = {
                "scf_cycles": int(match.group(1)),
                "steps": int(match.group(2)),
            }

    def parse_calculation(self):
        """The calculation type, from the sections pw.x printed."""
        text = self.raw_content
        kind = self._ionic_kind()
        if kind is None and "Band Structure Calculation" in text:
            # Both print this section; only nscf goes on to report the Fermi
            # level or the highest occupied level after it.
            tail = text.split("End of band structure calculation")[-1]
            levels = ("the Fermi energ", "highest occupied")
            if any(level in tail for level in levels):
                kind = "nscf"
            elif "JOB DONE." in tail:
                kind = "bands"
            else:
                # Still running: an nscf has not printed its level yet, so
                # the input beside the output says which it is.
                kind = self._input_calculation() or "bands"
        elif kind is None:
            # A run stopped before its first SCF has only the header to go by.
            scf = "scf" if "Self-consistent Calculation" in text else None
            kind = self._kind_from_header() or scf
        self.data["calculation"] = kind

    def _input_calculation(self, max_bytes=2_000_000):
        """'bands' or 'nscf' from the input file beside the output, else None."""
        for path in input_candidates(self.filename, self.data.get("input_file")):
            try:
                if not os.path.isfile(path) or os.path.getsize(path) > max_bytes:
                    continue
                with open(path, encoding="utf-8", errors="replace") as f:
                    match = _INPUT_CALCULATION.search(f.read())
            except OSError:
                continue
            if match and match.group(1).lower() in ("bands", "nscf"):
                return match.group(1).lower()
        return None

    def _ionic_kind(self):
        """relax, md or their vc- forms, from the sections an ionic run prints.

        Verlet, thermostat and Langevin MD print their own section; BFGS,
        damped dynamics and FIRE print theirs and end with "Begin final
        coordinates" once converged. A restarted run skips its section, so
        the step lines of Verlet, FIRE and BFGS count too.
        Variable-cell MD and damped cell dynamics (vcsmd) print only
        "Entering Dynamics;", and the thresholds say which it is: MD zeroes
        them. None for a run that is not ionic.
        """
        text = self.raw_content
        if any(section in text for section in _MD_SECTIONS) or _VERLET_STEP.search(text):
            kind = "md"
        elif any(marker in text for marker in _RELAX_SECTIONS + _RELAX_STEPS):
            kind = "relax"
        elif _VCSMD_STEP in text:
            kind = "relax" if self._force_threshold() else "md"
        else:
            return None
        return f"vc-{kind}" if self._cell_moves() else kind

    def _force_threshold(self):
        """The force convergence threshold of the header, or None."""
        for line in self.lines:
            match = _FORCE_THRESH.match(line)
            if match:
                return _f(match.group(1))
        return None

    def _cell_moves(self):
        """Whether the cell is a variable of the run.

        The header says so; an older output without those lines shows it by
        a "new unit-cell volume" outside the final block, where every
        damped-dynamics run prints its (fixed) cell.
        """
        text = self.raw_content
        if any(marker in text for marker in _CELL_HEADER):
            return True
        outside = re.sub(
            r"Begin final coordinates.*?(?:End final coordinates|\Z)", "", text, flags=re.S
        )
        return "new unit-cell volume" in outside

    def _kind_from_header(self):
        """relax, md or their vc- forms for a run with no ionic step yet, else None.

        pw.x prints nstep and the force threshold only for ionic runs (md
        zeroes the thresholds); a variable cell adds the pressure threshold.
        The run may still be in its first SCF, or have been stopped there by
        max_seconds or the exit file, which also ends with "JOB DONE.".
        """
        text = self.raw_content
        if not _NSTEP.search(text):
            return None
        thresh = self._force_threshold()
        if thresh is None:
            return None
        cell = any(marker in text for marker in _CELL_HEADER)
        if thresh > 0:
            return "vc-relax" if cell else "relax"
        return "vc-md" if cell else "md"
