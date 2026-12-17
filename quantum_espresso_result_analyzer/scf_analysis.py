"""SCF Trace window: total energy, estimated scf accuracy or magnetization per iteration."""

import csv
import logging

import matplotlib.pyplot as plt
from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from .utils import get_default_export_path, notify

_MAGNETIZATION = (
    ("magnetization", "Total magnetization (Bohr mag/cell)"),
    ("abs_magnetization", "Absolute magnetization (Bohr mag/cell)"),
)


def magnetization_quantities(scf_traces):
    """[(key, label)] of the magnetization columns; a noncollinear total is the vector's length."""
    vector = any(
        d.get("magnetization_is_length")
        for trace in scf_traces
        for d in trace.get("iterations", [])
    )
    if not vector:
        return list(_MAGNETIZATION)
    return [("magnetization", "|Total magnetization| (Bohr mag/cell)")] + list(
        _MAGNETIZATION[1:]
    )


def has_magnetization(scf_traces):
    """Whether any iteration carries a magnetization (spin-polarized run)."""
    return any(
        d.get("magnetization") is not None
        for trace in scf_traces
        for d in trace.get("iterations", [])
    )


class SCFTraceDialog(QDialog):
    """Plots the total energy or the estimated scf accuracy of each SCF block."""

    def __init__(self, parent, scf_traces):
        super().__init__(parent)
        self.setWindowTitle("SCF Energy Trace")
        self.resize(700, 500)
        self.scf_traces = scf_traces

        layout = QVBoxLayout(self)

        # Controls Group
        ctrl_group = QGroupBox("Selection")
        ctrl_layout = QHBoxLayout(ctrl_group)

        ctrl_layout.addWidget(QLabel("SCF Block:"))
        self.combo_steps = QComboBox()

        # Add "All Blocks" option at the beginning
        self.combo_steps.addItem("All Blocks", -1)

        for idx, trace in enumerate(self.scf_traces):
            label = f"{idx + 1}: {trace.get('step', 'Step')}"
            self.combo_steps.addItem(label, idx)

        self.combo_steps.currentIndexChanged.connect(self.update_plot)
        ctrl_layout.addWidget(self.combo_steps)

        btn_final = QPushButton("Final Step")
        btn_final.clicked.connect(
            lambda: self.combo_steps.setCurrentIndex(self.combo_steps.count() - 1)
        )
        ctrl_layout.addWidget(btn_final)

        # Set "All Blocks" as default
        self.combo_steps.setCurrentIndex(0)

        ctrl_layout.addWidget(QLabel("Show:"))
        self.combo_quantity = QComboBox()
        self.combo_quantity.addItem("Total energy (Ry)", "energy")
        self.combo_quantity.addItem("Estimated scf accuracy (Ry)", "accuracy")
        if has_magnetization(self.scf_traces):
            for key, label in magnetization_quantities(self.scf_traces):
                self.combo_quantity.addItem(label, key)
        self.combo_quantity.currentIndexChanged.connect(self.update_plot)
        ctrl_layout.addWidget(self.combo_quantity)
        ctrl_layout.addStretch()

        btn_export = QPushButton("Export CSV...")
        btn_export.clicked.connect(self.export_csv)
        ctrl_layout.addWidget(btn_export)

        layout.addWidget(ctrl_group)

        # Plotting Area
        self.figure = Figure(figsize=(5, 4), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.ax = self.figure.add_subplot(111)

        # Add Toolbar
        self.toolbar = NavigationToolbar(self.canvas, self)
        layout.addWidget(self.toolbar)

        layout.addWidget(self.canvas, stretch=1)

        # Close Button
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)  # accept() skips closeEvent (Qt >= 6.3)
        layout.addWidget(btn_close)

        self.update_plot()

    def reject(self):
        """Route Esc through close() so closeEvent cleanup always runs."""
        # Esc must run closeEvent cleanup (QDialog.reject only hides)
        self.close()

    def closeEvent(self, event):
        """Close the matplotlib figure to release its resources."""
        try:
            plt.close(self.figure)
        except (AttributeError, ValueError, NotImplementedError) as e:
            logging.debug(
                "SCF: could not close the matplotlib figure on dialog close: %s", e
            )
        # accept() not super().closeEvent(): QDialog.closeEvent calls reject(),
        # which is routed back through close() and would recurse.
        event.accept()

    def update_plot(self):
        """Redraw the SCF energy plot for the selected block (or all blocks)."""
        idx = self.combo_steps.currentData()
        if idx is None:
            return

        self.ax.clear()
        key = self.combo_quantity.currentData() or "energy"
        ylabel = self.combo_quantity.currentText()

        if idx == -1:
            # Concatenate all blocks
            all_iters = []
            all_energies = []
            cumulative_idx = 1
            separators = []

            for trace in self.scf_traces:
                iterations = trace.get("iterations", [])
                if iterations:
                    separators.append(cumulative_idx)
                    for d in iterations:
                        if d.get(key) is not None:
                            all_iters.append(cumulative_idx)
                            all_energies.append(d[key])
                        cumulative_idx += 1

            if all_energies:
                self.ax.plot(
                    all_iters,
                    all_energies,
                    "o-",
                    color="blue",
                    linewidth=1.0,
                    markersize=2,
                )

                # Add vertical separators and labels
                for i, sep in enumerate(separators):
                    if sep > 1:
                        self.ax.axvline(
                            x=sep - 0.5, color="red", linestyle="--", alpha=0.3
                        )

                    # Add text label for the block
                    label = self.scf_traces[i].get("step", f"Step {i + 1}")
                    # Position strictly inside plot at the top
                    self.ax.text(
                        sep + 0.3,
                        0.95,
                        label,
                        transform=self.ax.get_xaxis_transform(),
                        rotation=90,
                        fontsize=7,
                        verticalalignment="top",
                        alpha=0.8,
                        color="darkgray",
                        clip_on=True,
                    )

                self.ax.set_title("Total SCF Convergence Trace (All Blocks)", pad=15)
                self.ax.set_xlabel("Cumulative Iteration")
                self._format_axis(key, ylabel)
            else:
                self.ax.text(0.5, 0.5, "No data available", ha="center", va="center")
        else:
            if idx < 0 or idx >= len(self.scf_traces):
                return

            trace = self.scf_traces[idx]
            iterations = trace.get("iterations", [])

            points = [d for d in iterations if d.get(key) is not None]
            iters = [d["iter"] for d in points]
            energies = [d[key] for d in points]

            if energies:
                self.ax.plot(
                    iters, energies, "o-", color="blue", linewidth=1.5, markersize=4
                )
                self.ax.set_title(f"SCF Trace: {trace.get('step', 'Step')}", pad=15)
                self.ax.set_xlabel("Iteration")
                self._format_axis(key, ylabel)
            else:
                self.ax.text(
                    0.5, 0.5, "No data in this block", ha="center", va="center"
                )

        self.figure.tight_layout()
        self.canvas.draw_idle()

    def _format_axis(self, key, ylabel):
        """Label the y axis; the accuracy spans decades, so it is drawn on a log scale."""
        self.ax.set_ylabel(ylabel)
        self.ax.grid(True, linestyle="--", alpha=0.7)
        if key == "accuracy":
            self.ax.set_yscale("log")
        else:
            self.ax.ticklabel_format(axis="y", useOffset=False, style="plain")

    def export_csv(self):
        """Prompt for a path and write the SCF trace (selected block or all) to CSV."""
        idx = self.combo_steps.currentData()
        if idx is None:
            return

        default_path = get_default_export_path(
            self.parent().file_path, suffix="_scf_trace", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export SCF Trace", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return

        mag = has_magnetization(self.scf_traces)
        quantities = magnetization_quantities(self.scf_traces) if mag else []
        mag_keys = [k for k, _ in quantities]
        mag_headers = [label for _, label in quantities]
        try:
            if idx == -1:
                # Export all
                with open(path, "w", newline="", encoding="utf-8") as f:
                    writer = csv.writer(f)
                    writer.writerow(
                        [
                            "Cumulative Iteration",
                            "Block",
                            "Internal Iter",
                            "Total energy (Ry)",
                            "Estimated scf accuracy (Ry)",
                        ]
                        + mag_headers
                    )
                    cum_idx = 1
                    for i, trace in enumerate(self.scf_traces):
                        label = trace.get("step") or f"Step {i + 1}"
                        for d in trace.get("iterations", []):
                            writer.writerow(
                                [
                                    cum_idx,
                                    label,
                                    d["iter"],
                                    d.get("energy"),
                                    d.get("accuracy"),
                                ]
                                + [d.get(k) for k in mag_keys]
                            )
                            cum_idx += 1
            else:
                trace = self.scf_traces[idx]
                with open(path, "w", newline="", encoding="utf-8") as f:
                    writer = csv.writer(f)
                    writer.writerow(
                        [
                            "Iteration",
                            "Total energy (Ry)",
                            "Estimated scf accuracy (Ry)",
                        ]
                        + mag_headers
                    )
                    for d in trace.get("iterations", []):
                        writer.writerow(
                            [d["iter"], d.get("energy"), d.get("accuracy")]
                            + [d.get(k) for k in mag_keys]
                        )
            notify(self, f"Data exported to {path}", 5000)
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.warning("SCF: exporting the trace to %s failed: %s", path, e)
            QMessageBox.critical(self, "Export Error", f"Failed to export CSV:\n{e}")
