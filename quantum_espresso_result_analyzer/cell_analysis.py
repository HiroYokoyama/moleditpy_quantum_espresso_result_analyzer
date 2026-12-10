"""Cell window: how the cell changed over a vc-relax or vc-md run.

One row per ionic step: lattice lengths a, b, c (Angstrom), angles alpha,
beta, gamma (degrees), volume (Angstrom^3) and the pressure pw.x printed for
that step. The plot shows one of those quantities against the step.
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
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from .results import cell_rows
from .tables import _make_table
from .utils import get_default_export_path, notify

#: (key, column title) in table order.
COLUMNS = (
    ("a", "a (Å)"),
    ("b", "b (Å)"),
    ("c", "c (Å)"),
    ("alpha", "α (°)"),
    ("beta", "β (°)"),
    ("gamma", "γ (°)"),
    ("volume", "Volume (Å³)"),
    ("pressure", "Pressure (kbar)"),
)


def _fmt(value, digits):
    return "" if value is None else f"{value:.{digits}f}"


class CellDialog(QDialog):
    """Table and plot of the cell parameters per ionic step."""

    def __init__(self, parent, steps):
        super().__init__(parent)
        self.setWindowTitle("Cell")
        self.resize(820, 640)
        self.rows = cell_rows(steps)

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Plot:"))
        self.combo = QComboBox()
        for key, title in COLUMNS:
            if any(r.get(key) is not None for r in self.rows):
                self.combo.addItem(title, key)
        self.combo.setCurrentIndex(max(0, self.combo.findData("volume")))
        self.combo.currentIndexChanged.connect(self.update_plot)
        controls.addWidget(self.combo)
        controls.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        controls.addWidget(btn_csv)
        layout.addLayout(controls)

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
            + [_fmt(r["a"], 5), _fmt(r["b"], 5), _fmt(r["c"], 5)]
            + [_fmt(r["alpha"], 3), _fmt(r["beta"], 3), _fmt(r["gamma"], 3)]
            + [_fmt(r["volume"], 4), _fmt(r.get("pressure"), 2)]
            for r in self.rows
        ]
        splitter.addWidget(_make_table(["Step"] + [t for _, t in COLUMNS], table_rows))
        layout.addWidget(splitter)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
        self.update_plot()

    def update_plot(self, *_args):
        """Draw the chosen quantity against the step."""
        key = self.combo.currentData() or "volume"
        points = [(r["step"], r[key]) for r in self.rows if r.get(key) is not None]
        self.ax.clear()
        if points:
            xs, ys = zip(*points)
            self.ax.plot(xs, ys, marker="o", color="#1f7a3a")
        self.ax.set_xlabel("Step")
        self.ax.set_ylabel(self.combo.currentText())
        self.ax.ticklabel_format(axis="y", useOffset=False, style="plain")
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def export_csv(self):
        """Write the table to CSV."""
        owner = self.parent()
        default_path = get_default_export_path(
            getattr(owner, "file_path", ""), suffix="_cell", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Cell Parameters", default_path, "CSV Files (*.csv)"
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
            logging.error("Writing the cell CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
