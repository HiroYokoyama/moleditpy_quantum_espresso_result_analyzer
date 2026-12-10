"""Energy Terms panel: the terms pw.x lists after the converged total energy.

Copied from the Gaussian Result Analyzer's Energy Components panel. pw.x
prints the terms in Ry (one-electron, Hartree, xc, Ewald, smearing -TS, and
dispersion, Hubbard or PAW terms when the run has them); they are shown in Ry
and eV.
"""

from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
)

from .parser_electronic import RY_TO_EV
from .tables import _make_table


class EnergyComponentsDialog(QDialog):
    """Dialog listing the energy terms of the last converged SCF."""

    def __init__(self, parent, data):
        super().__init__(parent)
        self.setWindowTitle("Energy Terms")
        self.resize(480, 360)

        rows = []
        for c in data.get("energy_components", []):
            value = c["value"]
            rows.append([c["label"], f"{value:.8f}", f"{value * RY_TO_EV:.6f}"])
        total = data.get("final_energy_ry")
        if rows and total is not None:
            rows.append(["Total energy", f"{total:.8f}", f"{total * RY_TO_EV:.6f}"])

        layout = QVBoxLayout(self)
        if rows:
            layout.addWidget(_make_table(["Term", "Ry", "eV"], rows))
        else:
            layout.addWidget(QLabel("No energy terms found in this output."))

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
