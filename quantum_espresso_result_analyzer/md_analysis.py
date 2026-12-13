"""MD tab of the Optimization / MD window: temperature and energies against time.

pw.x prints for each MD step the temperature, the kinetic energy of the ions
and the conserved quantity "Ekin + Etot (const)"; with the SCF total energy
(the potential energy) these are the usual checks of a run: whether the
thermostat holds the temperature, and how much the conserved energy drifts.
"""

import csv
import logging

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from .constants import RY_TO_EV
from .results import drift_per_ps, md_rows, mean_of
from .tables import _make_table
from .utils import get_default_export_path, notify

#: (key, column title) in table order.
COLUMNS = (
    ("time_ps", "Time (ps)"),
    ("temperature_k", "Temperature (K)"),
    ("ekin_ry", "Kinetic energy (Ry)"),
    ("energy_ry", "Potential energy (Ry)"),
    ("constant_ry", "Conserved energy (Ry)"),
)

#: Plot choices: (title, keys, as the change from the first step in meV).
PLOTS = (
    ("Temperature (K)", ("temperature_k",), False),
    ("Energies, change from the start (meV)", ("ekin_ry", "energy_ry", "constant_ry"), True),
    ("Conserved energy, change from the start (meV)", ("constant_ry",), True),
    ("Kinetic energy (Ry)", ("ekin_ry",), False),
    ("Potential energy (Ry)", ("energy_ry",), False),
)

_COLOURS = {
    "temperature_k": "#c0392b",
    "ekin_ry": "#d2691e",
    "energy_ry": "#1f4e9c",
    "constant_ry": "#1f7a3a",
}

_SHORT = {
    "ekin_ry": "Kinetic",
    "energy_ry": "Potential",
    "constant_ry": "Conserved",
    "temperature_k": "Temperature",
}


def _fmt(value, digits):
    return "" if value is None else f"{value:.{digits}f}"


def summary_text(rows):
    """One line: mean temperature and the drift of the conserved energy."""
    parts = []
    if rows:
        # The first step has the starting velocities; leave it out of the mean.
        mean_t = mean_of(rows, "temperature_k", skip=1 if len(rows) > 1 else 0)
        if mean_t is not None:
            suffix = " (after step 1)" if len(rows) > 1 else ""
            parts.append(f"Mean temperature {mean_t:.1f} K{suffix}")
    drift = drift_per_ps(rows)
    if drift is not None:
        parts.append(f"conserved-energy drift {drift * RY_TO_EV * 1000:.3f} meV/ps")
    return ", ".join(parts) if parts else "No MD data"


def series(rows, keys, relative):
    """{key: (xs, ys)}: against time when every row has one, else the step."""
    use_time = all(r.get("time_ps") is not None for r in rows)
    out = {}
    for key in keys:
        points = [
            (r["time_ps"] if use_time else r["step"], r[key])
            for r in rows
            if r.get(key) is not None
        ]
        if not points:
            continue
        xs, ys = zip(*points)
        ys = list(ys)
        if relative:
            ys = [(y - ys[0]) * RY_TO_EV * 1000 for y in ys]
        out[key] = (list(xs), ys)
    return out, use_time


class MDPanel(QWidget):
    """Table and plot of the temperature and energies per MD step."""

    def __init__(self, steps, output_path=None, parent=None):
        super().__init__(parent)
        self.output_path = output_path
        self.rows = md_rows(steps)

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Plot:"))
        self.combo = QComboBox()
        for n, (title, keys, _relative) in enumerate(PLOTS):
            if any(r.get(k) is not None for r in self.rows for k in keys):
                self.combo.addItem(title, n)
        self.combo.currentIndexChanged.connect(self.update_plot)
        controls.addWidget(self.combo)
        controls.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        controls.addWidget(btn_csv)
        layout.addLayout(controls)

        self.lbl_summary = QLabel(summary_text(self.rows))
        self.lbl_summary.setToolTip(
            "Drift: least-squares slope of Ekin + Etot (const) against time. "
            "A thermostat exchanges energy with the ions, so it need not be zero then."
        )
        layout.addWidget(self.lbl_summary)

        splitter = QSplitter(Qt.Orientation.Vertical)
        plot_box = QWidget(self)
        plot_layout = QVBoxLayout(plot_box)
        plot_layout.setContentsMargins(0, 0, 0, 0)
        self.figure = Figure(figsize=(6, 3), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.ax = self.figure.add_subplot(111)
        plot_layout.addWidget(NavigationToolbar(self.canvas, self))
        plot_layout.addWidget(self.canvas)
        splitter.addWidget(plot_box)
        table_rows = [
            [r["step"]]
            + [
                _fmt(r["time_ps"], 5),
                _fmt(r["temperature_k"], 2),
                _fmt(r["ekin_ry"], 8),
                _fmt(r["energy_ry"], 8),
                _fmt(r["constant_ry"], 8),
            ]
            for r in self.rows
        ]
        splitter.addWidget(_make_table(["Step"] + [t for _, t in COLUMNS], table_rows))
        layout.addWidget(splitter)
        self.update_plot()

    def update_plot(self, *_args):
        """Draw the chosen quantities against time."""
        choice = self.combo.currentData()
        title, keys, relative = PLOTS[choice if choice is not None else 0]
        lines, use_time = series(self.rows, keys, relative)
        self.ax.clear()
        for key, (xs, ys) in lines.items():
            self.ax.plot(
                xs,
                ys,
                marker="o",
                markersize=3,
                color=_COLOURS[key],
                label=_SHORT[key],
            )
        if len(lines) > 1:
            self.ax.legend(loc="best", fontsize=9)
        self.ax.set_xlabel("Time (ps)" if use_time else "Step")
        self.ax.set_ylabel(title)
        self.ax.ticklabel_format(axis="y", useOffset=False, style="plain")
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def export_csv(self):
        """Write the table to CSV."""
        owner = self.window()
        default_path = get_default_export_path(
            self.output_path or "", suffix="_md", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export MD Data", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(["Step"] + [t for _, t in COLUMNS])
                for r in self.rows:
                    writer.writerow([r["step"]] + [r.get(k) for k, _ in COLUMNS])
            notify(owner, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the MD CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
