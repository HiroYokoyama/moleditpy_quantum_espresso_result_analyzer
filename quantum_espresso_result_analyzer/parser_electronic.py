"""Electronic parsing: SCF iterations, total energies and the Fermi level or HOMO/LUMO."""

import re

from .constants import RY_TO_EV

_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_ITERATION = re.compile(r"^\s*iteration #\s*(\d+)")
_TOTAL = re.compile(rf"^\s*total energy\s+=\s+({_NUM})\s+Ry")
_FINAL = re.compile(rf"^!+\s+total energy\s+=\s+({_NUM})\s+Ry")
_ACCURACY = re.compile(rf"^\s*estimated scf accuracy\s+<\s+({_NUM})\s+Ry")
_MAGNET = re.compile(
    rf"^\s*(total|absolute) magnetization\s+=\s+({_NUM})\s+Bohr mag/cell"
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
_BFGS_DONE = re.compile(r"bfgs converged in\s+(\d+) scf cycles and\s+(\d+) bfgs steps")


def _f(text):
    """A Fortran number, D exponent included."""
    return float(text.replace("D", "E").replace("d", "e"))


class _ElectronicParsingMixin:
    """Fills scf_traces, the energies and the calculation type."""

    def parse_scf_traces(self):
        """One block per SCF run, with every iteration's energy and accuracy."""
        traces = []
        current = None
        last = None
        for line in self.lines:
            if "Self-consistent Calculation" in line:
                current = {"step": f"SCF {len(traces) + 1}", "iterations": []}
                traces.append(current)
                last = None
                continue
            if current is None:
                continue
            match = _ITERATION.match(line)
            if match:
                last = {"iter": int(match.group(1)), "energy": None, "accuracy": None}
                current["iterations"].append(last)
                continue
            match = _TOTAL.match(line) or _FINAL.match(line)
            if match and last is not None:
                last["energy"] = _f(match.group(1))
                if _FINAL.match(line):
                    current["converged_energy"] = last["energy"]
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
        for trace in traces:
            # The last iteration's energy is printed only once, as the "!" line.
            trace["iterations"] = [
                d for d in trace["iterations"] if d["energy"] is not None
            ]
        self.data["scf_traces"] = [t for t in traces if t["iterations"]]

    def parse_energies(self):
        """Final energy, the Fermi level or HOMO/LUMO, and the number of ionic steps."""
        finals, fermi, homo, lumo = [], None, None, None
        for line in self.lines:
            match = _FINAL.match(line)
            if match:
                finals.append(_f(match.group(1)))
                continue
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
        cell_moves = "new unit-cell volume" in text
        if "Molecular Dynamics Calculation" in text:
            kind = "vc-md" if cell_moves else "md"
        elif "Geometry Optimization" in text or "Begin final coordinates" in text:
            kind = "vc-relax" if cell_moves else "relax"
        elif "Band Structure Calculation" in text:
            # Both print this section; only nscf goes on to report the Fermi
            # level or the highest occupied level after it.
            tail = text.split("End of band structure calculation")[-1]
            levels = ("the Fermi energ", "highest occupied")
            kind = "nscf" if any(level in tail for level in levels) else "bands"
        elif "Self-consistent Calculation" in text:
            kind = "scf"
        else:
            kind = None
        self.data["calculation"] = kind
