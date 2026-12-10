"""Electronic parsing: SCF iterations, total energies and the Fermi level or HOMO/LUMO."""

import re

_ITERATION = re.compile(r"^\s*iteration #\s*(\d+)")
_TOTAL = re.compile(r"^\s*total energy\s+=\s+([-\d.]+)\s+Ry")
_FINAL = re.compile(r"^!+\s+total energy\s+=\s+([-\d.]+)\s+Ry")
_ACCURACY = re.compile(r"^\s*estimated scf accuracy\s+<\s+([-\d.Ee+]+)\s+Ry")
_MAGNET = re.compile(
    r"^\s*(total|absolute) magnetization\s+=\s+([-\d.Ee+]+)\s+Bohr mag/cell"
)
_FERMI = re.compile(r"the Fermi energy is\s+([-\d.]+)\s+ev")
_FERMI_SPIN = re.compile(
    r"the spin up/dw Fermi energies are\s+([-\d.]+)\s+([-\d.]+)\s+ev"
)
_HOMO = re.compile(r"highest occupied level \(ev\):\s+([-\d.]+)")
_HOMO_LUMO = re.compile(
    r"highest occupied, lowest unoccupied level \(ev\):\s+([-\d.]+)\s+([-\d.]+)"
)
_OPT_FINAL = re.compile(r"^\s*Final (energy|enthalpy)\s+=\s+([-\d.]+)\s+Ry")
_BFGS_DONE = re.compile(r"bfgs converged in\s+(\d+) scf cycles and\s+(\d+) bfgs steps")

RY_TO_EV = 13.605693122990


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
                last["energy"] = float(match.group(1))
                if _FINAL.match(line):
                    current["converged_energy"] = last["energy"]
                continue
            match = _ACCURACY.match(line)
            if match and last is not None:
                last["accuracy"] = float(match.group(1))
                continue
            match = _MAGNET.match(line)
            if match and last is not None:
                key = (
                    "magnetization"
                    if match.group(1) == "total"
                    else "abs_magnetization"
                )
                last[key] = float(match.group(2))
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
                finals.append(float(match.group(1)))
                continue
            match = _FERMI.search(line)
            if match:
                fermi = float(match.group(1))
                continue
            match = _FERMI_SPIN.search(line)
            if match:
                fermi = (float(match.group(1)), float(match.group(2)))
                continue
            match = _HOMO_LUMO.search(line)
            if match:
                homo, lumo = float(match.group(1)), float(match.group(2))
                continue
            match = _HOMO.search(line)
            if match:
                homo, lumo = float(match.group(1)), None
        self.data["energies_ry"] = finals
        self.data["final_energy_ry"] = finals[-1] if finals else None
        self.data["final_energy_ev"] = finals[-1] * RY_TO_EV if finals else None
        if isinstance(fermi, tuple):
            self.data["fermi_energies_ev"] = list(fermi)
        else:
            self.data["fermi_energy_ev"] = fermi
        self.data["homo_ev"] = homo
        self.data["lumo_ev"] = lumo
        self.data["optimized_energy_ry"] = None
        self.data["optimized_quantity"] = None
        for line in self.lines:
            match = _OPT_FINAL.match(line)
            if match:
                self.data["optimized_quantity"] = match.group(1)
                self.data["optimized_energy_ry"] = float(match.group(2))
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
            kind = "nscf/bands"
        elif "Self-consistent Calculation" in text:
            kind = "scf"
        else:
            kind = None
        self.data["calculation"] = kind
