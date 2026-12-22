"""Energy terms: the terms pw.x lists after the converged total energy.

Shown as the Energy Terms tab of the Properties window. pw.x prints them in Ry
(one-electron, Hartree, xc, Ewald, smearing -TS, and dispersion, Hubbard or
PAW terms when the run has them); the tab shows Ry and eV.
"""

from .parser_electronic import RY_TO_EV

# electrons.f90: after "!!" a hybrid run lists only these corrections, not the terms of the total.
_EXX_LINES = ("- averaged Fock potential", "+ Fock energy")


def energy_rows(data):
    """[term, Ry, eV] rows, with the total energy (and its Makov-Payne correction) last; empty when none printed."""
    rows = []
    components = data.get("energy_components") or []
    for c in components:
        value = c["value"]
        rows.append([c["label"], f"{value:.8f}", f"{value * RY_TO_EV:.6f}"])
    total = data.get("final_energy_ry")
    if rows and total is not None:
        label = "Total energy"
        if all(c["label"].startswith(_EXX_LINES) for c in components):
            label += " (not their sum: the rows are hybrid-functional corrections)"
        rows.append([label, f"{total:.8f}", f"{total * RY_TO_EV:.6f}"])
        corrected = data.get("makov_payne_energy_ry")
        if corrected is not None:
            label = "Total energy with Makov-Payne correction (charged cell)"
            rows.append([label, f"{corrected:.8f}", f"{corrected * RY_TO_EV:.6f}"])
    return rows
