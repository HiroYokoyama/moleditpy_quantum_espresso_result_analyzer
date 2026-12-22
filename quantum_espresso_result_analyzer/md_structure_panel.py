"""Structure tab of the Optimization / MD window: g(r) and the mean squared displacement."""

import csv
import logging

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from . import md_structure
from .utils import get_default_export_path, notify

logger = logging.getLogger(__name__)

RDF = "Radial distribution g(r)"
MSD = "Mean squared displacement"


class StructurePanel(QWidget):  # pylint: disable=too-many-instance-attributes
    """g(r) of a pair of species, or the MSD and diffusion coefficient, of an MD run."""

    def __init__(self, steps, output_path=None, parent=None):  # pylint: disable=too-many-statements
        super().__init__(parent)
        self.steps = steps
        self.output_path = output_path
        self.frames = md_structure.md_frames(steps)
        species = list(dict.fromkeys(self.frames[0][0])) if self.frames else []
        self.result = None
        self._twin = None

        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Plot:"))
        self.combo_kind = QComboBox()
        self.combo_kind.addItems([RDF, MSD])
        row.addWidget(self.combo_kind)
        row.addWidget(QLabel("Pair:"))
        self.combo_a = QComboBox()
        self.combo_b = QComboBox()
        for combo in (self.combo_a, self.combo_b):
            combo.addItem("All")
            combo.addItems(species)
        row.addWidget(self.combo_a)
        row.addWidget(QLabel("-"))
        row.addWidget(self.combo_b)
        row.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        row.addWidget(btn_csv)
        layout.addLayout(row)

        row2 = QHBoxLayout()
        row2.addWidget(QLabel("Skip first steps:"))
        self.spin_skip = QSpinBox()
        self.spin_skip.setRange(0, max(0, len(self.frames) - 2))
        self.spin_skip.setToolTip(
            "Leave out the equilibration at the start of the run."
        )
        row2.addWidget(self.spin_skip)
        row2.addWidget(QLabel("r max (Å):"))
        self.spin_rmax = QDoubleSpinBox()
        self.spin_rmax.setRange(1.0, 20.0)
        self.spin_rmax.setSingleStep(0.5)
        self.spin_rmax.setValue(md_structure.DEFAULT_RDF_RADIUS)
        row2.addWidget(self.spin_rmax)
        row2.addWidget(QLabel("bin (Å):"))
        self.spin_dr = QDoubleSpinBox()
        self.spin_dr.setDecimals(3)
        self.spin_dr.setRange(0.005, 0.5)
        self.spin_dr.setSingleStep(0.01)
        self.spin_dr.setValue(0.02)
        row2.addWidget(self.spin_dr)
        row2.addStretch()
        layout.addLayout(row2)

        self.lbl_summary = QLabel()
        self.lbl_summary.setWordWrap(True)
        layout.addWidget(self.lbl_summary)

        self.figure = Figure(figsize=(6, 3), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.ax = self.figure.add_subplot(111)
        layout.addWidget(NavigationToolbar(self.canvas, self))
        layout.addWidget(self.canvas)

        for widget in (self.combo_kind, self.combo_a, self.combo_b):
            widget.currentIndexChanged.connect(self.update_plot)
        for widget in (self.spin_skip, self.spin_rmax, self.spin_dr):
            # One computation per value entered, not one per key pressed.
            widget.setKeyboardTracking(False)
            widget.valueChanged.connect(self.update_plot)
        # Computed when the tab is first shown, not when the window opens.
        self.computed = False

    def showEvent(self, event):  # pylint: disable=invalid-name
        """Compute the first plot when the tab is first shown."""
        super().showEvent(event)
        if not self.computed:
            self.update_plot()

    def _is_rdf(self):
        return self.combo_kind.currentText() == RDF

    def update_plot(self, *_args):
        """Compute and draw the chosen quantity."""
        self.computed = True
        try:
            self._update_plot()
        # Qt slot: a failing computation (memory, odd cell) must not crash the window.
        except Exception as e:  # pylint: disable=broad-exception-caught
            logger.exception("RDF / MSD failed")
            self.result = None
            self.lbl_summary.setText(f"Could not compute: {e}")

    def _update_plot(self):
        rdf = self._is_rdf()
        for widget in (self.combo_b, self.spin_rmax, self.spin_dr):
            widget.setEnabled(rdf)
        if self._twin is not None:
            self._twin.remove()
            self._twin = None
        self.ax.clear()
        skip = self.spin_skip.value()
        if rdf:
            self._draw_rdf(skip)
        else:
            self._draw_msd(skip)
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def _draw_rdf(self, skip):
        a, b = self.combo_a.currentText(), self.combo_b.currentText()
        self.result = md_structure.rdf(
            self.steps, a, b, self.spin_rmax.value(), self.spin_dr.value(), skip
        )
        if self.result is None:
            if not md_structure.md_frames(self.steps)[skip:]:
                self.lbl_summary.setText("No MD steps left after the skipped ones.")
            else:
                self.lbl_summary.setText("No atoms of that pair.")
            return
        r, g = self.result["r"], self.result["g"]
        self.ax.plot(r, g, color="#1f4e9c", label="g(r)")
        self.ax.set_xlabel("r (Å)")
        self.ax.set_ylabel("g(r)")
        twin = self.ax.twinx()
        twin.plot(r, self.result["n"], color="#c0392b", linestyle="--", label="n(r)")
        twin.set_ylabel(f"Coordination number n(r): {b} around {a}")
        self._twin = twin
        half = md_structure.max_rdf_radius(self.frames[0][2]) if self.frames else 0
        text = f"Averaged over {self.result['frames']} steps"
        if self.result["frames"] >= md_structure.MAX_RDF_FRAMES:
            text += " (spread evenly over the run)"
        text += "."
        if self.result["r_max"] > half:
            text += (
                f" Beyond {half:.2f} Å (half the cell's thinnest width) an atom also "
                "sees its own periodic copies."
            )
        self.lbl_summary.setText(text)

    def _draw_msd(self, skip):
        self.result = md_structure.msd(self.steps, skip)
        if self.result is None:
            self.lbl_summary.setText("Too few MD steps.")
            return
        a = self.combo_a.currentText()
        key = a if a in self.result["msd"] else "All"
        t, values = self.result["t"], self.result["msd"][key]
        self.ax.plot(t, values, color="#1f4e9c", label=f"MSD ({key})")
        fit = md_structure.diffusion_coefficient(t, values)
        if fit is None:
            self.lbl_summary.setText("Too few steps to fit a diffusion coefficient.")
        else:
            d, slope, (t0, t1), intercept = fit
            xs = [t0, t1]
            self.ax.plot(
                xs,
                [intercept + slope * x for x in xs],
                color="#c0392b",
                linewidth=2,
                label="fit",
            )
            self.lbl_summary.setText(
                f"D = {d:.3e} cm²/s ({key}), from the slope over {t0:.3f}-{t1:.3f} ps "
                "(MSD = 6 D t). Every step is a time origin; a solid gives a "
                "plateau, not diffusion, and short runs give a rough D."
            )
        self.ax.set_xlabel("Lag time (ps)")
        self.ax.set_ylabel("MSD (Å²)")
        self.ax.legend(loc="best", fontsize=9)

    def export_csv(self):
        """Write the plotted columns to CSV."""
        if self.result is None:
            return
        rdf = self._is_rdf()
        default_path = get_default_export_path(
            self.output_path or "", suffix="_rdf" if rdf else "_msd", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                if rdf:
                    writer.writerow(["r (Angstrom)", "g(r)", "n(r)"])
                    for row in zip(
                        self.result["r"], self.result["g"], self.result["n"]
                    ):
                        writer.writerow([float(v) for v in row])
                else:
                    keys = list(self.result["msd"])
                    writer.writerow(
                        ["t (ps)"] + [f"MSD {k} (Angstrom^2)" for k in keys]
                    )
                    for i, t in enumerate(self.result["t"]):
                        writer.writerow(
                            [float(t)] + [float(self.result["msd"][k][i]) for k in keys]
                        )
            notify(self.window(), f"Saved {path}")
        except OSError as e:
            logger.error("Writing the CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
