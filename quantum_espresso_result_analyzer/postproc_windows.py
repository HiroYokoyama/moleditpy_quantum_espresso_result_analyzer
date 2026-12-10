"""Windows for the post-processing programs' files (see postproc.py).

The hub's Post-processing button lists what it finds beside the pw.x output;
each kind opens its own window here. Every window plots with matplotlib and
exports what it draws as CSV.
"""

import csv
import logging
import math
import os

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from . import klabels, postproc
from .bands_analysis import path_distances, reference_level
from .utils import get_default_export_path, notify

COLOURS = (
    "#1f77b4",
    "#d62728",
    "#2ca02c",
    "#ff7f0e",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#17becf",
    "#7f7f7f",
    "#bcbd22",
)
GROUPINGS = (
    ("Element + orbital (s, p, d)", "element_l"),
    ("Element", "element"),
    ("Atom + orbital", "atom_l"),
    ("Atom", "atom"),
)


# --------------------------------------------------------------------------
# Shared helpers


def hub_data(hub):
    """The pw.x data of the hub that opened the window, or {}."""
    parser = getattr(hub, "parser", None)
    return getattr(parser, "data", None) or {}


def fermi_level(hub, path):
    """(energy eV, source text) for "zero at E_F" of *path*'s run, or (None, "").

    Found by the run's prefix (dos.x, then pw.x outputs beside it). With no
    prefix to go by, the hub's pw.x output is used when it is in the same
    folder; a file of another run never borrows its level.
    """
    directory = os.path.dirname(path)
    prefix = postproc.prefix_for(path)
    level, source = postproc.fermi_for(directory, prefix)
    if level is not None:
        return level, f"from {os.path.basename(source)}"
    hub_path = getattr(hub, "file_path", "") or ""
    if prefix is None and os.path.dirname(hub_path) == directory:
        level, name = reference_level(hub_data(hub))
        if level is not None:
            return level, f"{name} of {os.path.basename(hub_path)}"
    return None, ""


def path_ticks(kpoints, xs, mode="names", input_labels=None, ibrav=None, axes=None):
    """[(x, label)] at the corners of a k (or q) path."""
    n = min(len(kpoints), len(xs))
    if n < 2:
        return []
    vertices = klabels.path_vertices(kpoints[:n])
    if len(vertices) > max(12, n // 2):
        return []  # a grid, not a path
    if mode == "none":
        return [(xs[i], "") for i in vertices]
    labels = klabels.vertex_labels(kpoints, vertices, mode, input_labels, ibrav, axes)
    return klabels.merged_ticks(xs, labels)


def hub_lattice(hub):
    """(ibrav, axes in alat) of the hub's pw.x run, for the cubic names."""
    data = hub_data(hub)
    return klabels.bravais_index(data), klabels.axes_in_alat(data)


def draw_ticks(ax, ticks, lines=True):
    """Vertical lines and labels at the path corners."""
    if not ticks:
        return
    if lines:
        for x, _label in ticks:
            ax.axvline(x, color="#999999", linewidth=0.8, zorder=0)
    if any(label for _x, label in ticks):
        ax.set_xticks([x for x, _label in ticks])
        ax.set_xticklabels([label for _x, label in ticks])
    ax.set_xlim(ticks[0][0], ticks[-1][0])


class PlotDialog(QDialog):
    """A window with controls on top, a matplotlib figure and Export CSV / Close."""

    export_suffix = "_postproc"

    def __init__(self, parent, path, title):
        super().__init__(parent)
        self.hub = parent
        self.path = path
        self.directory = os.path.dirname(path)
        self.setWindowTitle(f"{title} - {os.path.basename(path)}")
        self.resize(900, 620)
        self.table = ([], [])  # (headers, columns) of what is drawn, for CSV
        self.layout_main = QVBoxLayout(self)
        self.controls = QHBoxLayout()
        self.layout_main.addLayout(self.controls)
        self.lbl_info = QLabel("")
        self.lbl_info.setWordWrap(True)
        self.layout_main.addWidget(self.lbl_info)
        self.figure = Figure(figsize=(7, 4.5), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.layout_main.addWidget(NavigationToolbar(self.canvas, self))
        self.layout_main.addWidget(self.canvas, 1)
        bottom = QHBoxLayout()
        bottom.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        bottom.addWidget(btn_csv)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        bottom.addWidget(btn_close)
        self.layout_main.addLayout(bottom)

    def add_control(self, label, widget):
        if label:
            self.controls.addWidget(QLabel(label))
        self.controls.addWidget(widget)
        return widget

    def combo(self, label, items, slot):
        box = QComboBox()
        for text, value in items:
            box.addItem(text, value)
        box.currentIndexChanged.connect(slot)
        return self.add_control(label, box)

    def check(self, text, checked, slot, enabled=True):
        box = QCheckBox(text)
        box.setChecked(checked and enabled)
        box.setEnabled(enabled)
        box.toggled.connect(slot)
        return self.add_control(None, box)

    def export_csv(self):
        """Write the drawn curves, one column each."""
        headers, columns = self.table
        if not headers:
            return
        default_path = get_default_export_path(
            self.path, suffix=self.export_suffix, extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(headers)
                for i in range(max(len(c) for c in columns)):
                    writer.writerow([c[i] if i < len(c) else "" for c in columns])
            notify(self.hub, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))


def checklist(labels, slot, checked=True):
    """A list of checkable entries, coloured like the curves."""
    widget = QListWidget()
    widget.setMaximumWidth(220)
    widget.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
    for i, label in enumerate(labels):
        item = QListWidgetItem(label)
        item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        item.setCheckState(
            Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        )
        item.setForeground(_qcolor(COLOURS[i % len(COLOURS)]))
        widget.addItem(item)
    widget.itemChanged.connect(slot)
    return widget


def _qcolor(hex_colour):
    from PySide6.QtGui import QColor  # pylint: disable=import-outside-toplevel

    return QColor(hex_colour)


def checked_labels(widget):
    return [
        widget.item(i).text()
        for i in range(widget.count())
        if widget.item(i).checkState() == Qt.CheckState.Checked
    ]


def with_side_list(dialog, side):
    """Put *side* to the left of the figure."""
    row = QHBoxLayout()
    dialog.layout_main.removeWidget(dialog.canvas)
    row.addWidget(side)
    row.addWidget(dialog.canvas, 1)
    dialog.layout_main.insertLayout(3, row, 1)


# --------------------------------------------------------------------------
# Projected DOS (projwfc.x) and DOS (dos.x)


class PDOSDialog(PlotDialog):
    """The total DOS and its projections, grouped by element, atom and l."""

    export_suffix = "_pdos"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Projected DOS")
        self.pdos = postproc.read_pdos(path)
        self.fermi, self.fermi_source = fermi_level(parent, path)
        self.combo_group = self.combo("Group by:", GROUPINGS, self.regroup)
        self.chk_total = self.check("Total DOS", True, self.update_plot)
        self.chk_fill = self.check("Fill", True, self.update_plot)
        self.chk_shift = self.check(
            "Zero at E_F", True, self.update_plot, enabled=self.fermi is not None
        )
        self.controls.addStretch()
        self.groups = {}
        self.list = checklist([], self.update_plot)
        with_side_list(self, self.list)
        self.ax = self.figure.add_subplot(111)
        self.regroup()

    def regroup(self, *_args):
        self.groups = postproc.group_pdos(self.pdos, self.combo_group.currentData())
        self.list.blockSignals(True)
        self.list.clear()
        for i, label in enumerate(self.groups):
            item = QListWidgetItem(label)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked)
            item.setForeground(_qcolor(COLOURS[i % len(COLOURS)]))
            self.list.addItem(item)
        self.list.blockSignals(False)
        self.update_plot()

    def update_plot(self, *_args):
        shift = (
            self.fermi if self.fermi is not None and self.chk_shift.isChecked() else 0.0
        )
        xs = [e - shift for e in self.pdos["energies"]]
        ax = self.ax
        ax.clear()
        headers, columns = ["Energy (eV)"], [self.pdos["energies"]]
        sign = {"none": 1, "up": 1, "down": -1}
        if self.chk_total.isChecked():
            for channel, ys in self.pdos["total"].items():
                ax.plot(
                    xs,
                    [sign[channel] * v for v in ys],
                    color="#333333",
                    linewidth=1.0,
                    label="Total" if channel != "down" else None,
                )
                headers.append("Total" + ("" if channel == "none" else f" {channel}"))
                columns.append(ys)
        shown = set(checked_labels(self.list))
        for i, (label, channels) in enumerate(self.groups.items()):
            if label not in shown:
                continue
            colour = COLOURS[i % len(COLOURS)]
            for channel, ys in channels.items():
                signed = [sign[channel] * v for v in ys]
                ax.plot(
                    xs,
                    signed,
                    color=colour,
                    linewidth=1.2,
                    label=label if channel != "down" else None,
                )
                if self.chk_fill.isChecked():
                    ax.fill_between(xs, signed, color=colour, alpha=0.15)
                headers.append(label + ("" if channel == "none" else f" {channel}"))
                columns.append(ys)
        if self.pdos["spin"]:
            ax.axhline(0, color="#444444", linewidth=0.8)
        if self.fermi is not None:
            ax.axvline(self.fermi - shift, color="#888888", linestyle=":")
            # Empty bands far above E_F (a large nbnd) would squeeze the
            # interesting part; the toolbar still pans out to the rest.
            if xs and xs[-1] > self.fermi - shift + 10:
                ax.set_xlim(xs[0], self.fermi - shift + 10)
        ax.set_xlabel("E - E_F (eV)" if shift else "Energy (eV)")
        ax.set_ylabel(
            "PDOS (states/eV)" + (" (spin down below 0)" if self.pdos["spin"] else "")
        )
        ax.set_title("Projected density of states (projwfc.x)")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(loc="best", fontsize=8)
        self.lbl_info.setText(
            f"{len(self.pdos['projections'])} projections, {len(xs)} energies"
            + (
                f"; E_F {self.fermi:.3f} eV {self.fermi_source}"
                if self.fermi is not None
                else "; no Fermi level found for this run (no dos.x or pw.x output of its prefix here)"
            )
        )
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


class DosxDialog(PlotDialog):
    """dos.x output: the DOS and the integrated DOS on a second axis."""

    export_suffix = "_dosx"

    def __init__(self, parent, path):
        super().__init__(parent, path, "DOS (dos.x)")
        self.data = postproc.read_dosx(path)
        fermi = self.data["fermi"]
        self.chk_int = self.check("Integrated DOS", True, self.update_plot)
        self.chk_shift = self.check(
            "Zero at E_F", True, self.update_plot, enabled=fermi is not None
        )
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.ax2 = None
        self.update_plot()

    def update_plot(self, *_args):
        fermi = self.data["fermi"]
        shift = fermi if fermi is not None and self.chk_shift.isChecked() else 0.0
        xs = [e - shift for e in self.data["energies"]]
        if self.ax2 is not None:
            self.ax2.remove()
            self.ax2 = None
        ax = self.ax
        ax.clear()
        colours = {"none": "#1f4e9c", "up": "#1f4e9c", "down": "#c0392b"}
        headers, columns = ["Energy (eV)"], [self.data["energies"]]
        for channel, ys in self.data["dos"].items():
            signed = [-v for v in ys] if channel == "down" else ys
            ax.plot(
                xs,
                signed,
                color=colours[channel],
                linewidth=1.2,
                label="DOS" if channel == "none" else f"spin {channel}",
            )
            ax.fill_between(xs, signed, color=colours[channel], alpha=0.15)
            headers.append("DOS" if channel == "none" else f"DOS {channel}")
            columns.append(ys)
        headers.append("Integrated DOS")
        columns.append(self.data["integrated"])
        if self.chk_int.isChecked():
            self.ax2 = ax.twinx()
            self.ax2.plot(
                xs,
                self.data["integrated"],
                color="#2ca02c",
                linewidth=1.0,
                linestyle="--",
                label="integrated",
            )
            self.ax2.set_ylabel("Integrated DOS (states)", color="#2ca02c")
        if fermi is not None:
            ax.axvline(fermi - shift, color="#888888", linestyle=":")
            self.lbl_info.setText(f"E_F = {fermi:.3f} eV (from the file header)")
        if len(self.data["dos"]) > 1:
            ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_xlabel("E - E_F (eV)" if shift else "Energy (eV)")
        ax.set_ylabel("DOS (states/eV)")
        ax.set_title("Density of states (dos.x)")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(loc="upper left", fontsize=8)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# projwfc.x standard output: fat bands and Lowdin charges


class FatBandsDialog(PlotDialog):
    """Bands drawn with markers sized by each group's projection."""

    export_suffix = "_fatbands"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Fat bands (projwfc.x)")
        self.proj = postproc.read_projwfc(path)
        self.fermi, self.fermi_source = fermi_level(parent, path)
        self.ibrav, self.axes = hub_lattice(parent)
        self.combo_group = self.combo("Group by:", GROUPINGS, self.regroup)
        channels = (
            [("Spin up", 0), ("Spin down", 1)] if self.proj["spin"] else [("All", 0)]
        )
        self.combo_spin = self.combo(
            "Channel:" if self.proj["spin"] else "", channels, self.update_plot
        )
        self.combo_spin.setVisible(self.proj["spin"])
        self.spin_scale = QDoubleSpinBox()
        self.spin_scale.setRange(1, 400)
        self.spin_scale.setValue(60)
        self.spin_scale.valueChanged.connect(self.update_plot)
        self.add_control("Marker size:", self.spin_scale)
        self.chk_shift = self.check(
            "Zero at E_F", True, self.update_plot, enabled=self.fermi is not None
        )
        self.combo_labels = self.combo(
            "Labels:",
            (("Names", "names"), ("Coordinates", "coordinates"), ("None", "none")),
            self.update_plot,
        )
        self.controls.addStretch()
        self.weights = {}
        self.list = checklist([], self.update_plot)
        tabs = QTabWidget()
        plot_tab = QWidget()
        row = QHBoxLayout(plot_tab)
        self.layout_main.removeWidget(self.canvas)
        row.addWidget(self.list)
        row.addWidget(self.canvas, 1)
        tabs.addTab(plot_tab, "Fat bands")
        tabs.addTab(self._lowdin_table(), "Löwdin charges")
        self.layout_main.insertWidget(3, tabs, 1)
        self.ax = self.figure.add_subplot(111)
        self.regroup()

    def _lowdin_table(self):
        rows = self.proj["lowdin"]
        orbitals = []
        for _atom, _el, _total, charges in rows:
            for key in charges:
                if key not in orbitals:
                    orbitals.append(key)
        table = QTableWidget(len(rows), 3 + len(orbitals))
        table.setHorizontalHeaderLabels(["Atom", "Element", "Total"] + orbitals)
        for r, (atom, element, total, charges) in enumerate(rows):
            values = [str(atom), element, f"{total:.4f}"] + [
                f"{charges[o]:.4f}" if o in charges else "" for o in orbitals
            ]
            for c, text in enumerate(values):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                table.setItem(r, c, item)
        table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        if not rows:
            table.setToolTip("This projwfc.x output has no Löwdin charges")
        return table

    def regroup(self, *_args):
        weights = postproc.fat_weights(self.proj, self.combo_group.currentData())
        # The heaviest group first, so the smaller ones stay visible on top.
        self.weights = dict(
            sorted(weights.items(), key=lambda kv: -sum(sum(r) for r in kv[1]))
        )
        self.list.blockSignals(True)
        self.list.clear()
        for i, label in enumerate(self.weights):
            item = QListWidgetItem(label)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked)
            item.setForeground(_qcolor(COLOURS[i % len(COLOURS)]))
            self.list.addItem(item)
        self.list.blockSignals(False)
        self.update_plot()

    def _channel_slice(self):
        n = len(self.proj["kpoints"])
        if not self.proj["spin"]:
            return 0, n
        half = n // 2
        return (0, half) if self.combo_spin.currentData() == 0 else (half, n)

    def update_plot(self, *_args):
        lo, hi = self._channel_slice()
        kpoints = self.proj["kpoints"][lo:hi]
        energies = self.proj["energies"][lo:hi]
        xs = path_distances(kpoints)
        shift = (
            self.fermi if self.fermi is not None and self.chk_shift.isChecked() else 0.0
        )
        ax = self.ax
        ax.clear()
        n_bands = min(len(e) for e in energies) if energies else 0
        headers = ["Path length (2pi/alat)"]
        columns = [xs]
        for b in range(n_bands):
            ys = [energies[k][b] - shift for k in range(len(xs))]
            ax.plot(xs, ys, color="#bbbbbb", linewidth=0.8, zorder=1)
            headers.append(f"Band {b + 1} (eV)")
            columns.append([energies[k][b] for k in range(len(xs))])
        shown = set(checked_labels(self.list))
        scale = self.spin_scale.value()
        for i, (label, per_k) in enumerate(self.weights.items()):
            per_k = per_k[lo:hi]
            for b in range(n_bands):
                headers.append(f"{label} band {b + 1}")
                columns.append([per_k[k][b] for k in range(len(xs))])
            if label not in shown:
                continue
            px, py, size = [], [], []
            for k, x in enumerate(xs):
                for b in range(n_bands):
                    w = per_k[k][b]
                    if w > 0.01:
                        px.append(x)
                        py.append(energies[k][b] - shift)
                        size.append(scale * w)
            ax.scatter(
                px,
                py,
                s=size,
                color=COLOURS[i % len(COLOURS)],
                alpha=0.45,
                edgecolors="none",
                label=label,
                zorder=2,
            )
        hub_bands = (hub_data(self.hub).get("bands") or {}).get("kpoints") or []
        input_labels = {}
        if len(hub_bands) == len(kpoints) and getattr(self.hub, "file_path", None):
            for candidate in klabels.input_candidates(
                self.hub.file_path, hub_data(self.hub).get("input_file")
            ):
                if os.path.isfile(candidate):
                    input_labels = klabels.read_input_labels(candidate, len(kpoints))
                    if input_labels:
                        break
        ticks = path_ticks(
            kpoints,
            xs,
            self.combo_labels.currentData(),
            input_labels,
            self.ibrav,
            self.axes,
        )
        draw_ticks(ax, ticks)
        if self.fermi is not None:
            ax.axhline(self.fermi - shift, color="#888888", linestyle=":")
        ax.set_ylabel("E - E_F (eV)" if shift else "Energy (eV)")
        if not ticks:
            ax.set_xlabel("Path length (2π/alat)")
        ax.set_title("Fat bands: projection on atomic orbitals")
        ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        if shown:
            ax.legend(loc="best", fontsize=8, markerscale=0.6)
        self.lbl_info.setText(
            f"{len(xs)} k points, {n_bands} bands, {len(self.proj['states'])} atomic states. "
            "Marker area is proportional to the weight |<φ|ψ>|²."
        )
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# bands.x: band structure with the symmetry of each level


class BandSymmetryDialog(PlotDialog):
    """bands.x's band structure, with the representation of each level labelled."""

    export_suffix = "_bandsx"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Band symmetry (bands.x)")
        filband, stdout = postproc.bands_companion(path)
        if not filband:
            raise ValueError("No bands.x filband file found beside this output")
        self.bands = postproc.read_plot_file(filband)
        rap_path = filband + ".rap"
        self.rap = postproc.read_rap(rap_path) if os.path.isfile(rap_path) else None
        self.symmetry = postproc.read_bands_symmetry(stdout) if stdout else []
        self.fermi, self.fermi_source = fermi_level(parent, path)
        self.ibrav, self.axes = hub_lattice(parent)
        notations = max(
            (len(l[3]) for s in self.symmetry for l in s["levels"]), default=0
        )
        self.combo_notation = self.combo(
            "Representations:",
            [("None", -1)] + [(f"Notation {i + 1}", i) for i in range(notations)],
            self.update_plot,
        )
        if notations:
            self.combo_notation.setCurrentIndex(1)
        self.chk_all = self.check(
            "At every k point", False, self.update_plot, enabled=bool(notations)
        )
        self.combo_labels = self.combo(
            "k labels:",
            (("Names", "names"), ("Coordinates", "coordinates"), ("None", "none")),
            self.update_plot,
        )
        self.chk_shift = self.check(
            "Zero at E_F", True, self.update_plot, enabled=self.fermi is not None
        )
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.lbl_info.setText(
            f"{os.path.basename(filband)}: {len(self.bands['kpoints'])} k points, "
            f"{self.bands['nbnd']} bands"
            + (
                f"; representations from {os.path.basename(stdout)}"
                if self.symmetry
                else "; no bands.x output with lsym found here, so no representations"
            )
        )
        self.update_plot()

    def update_plot(self, *_args):
        kpoints = self.bands["kpoints"]
        xs = path_distances(kpoints)
        shift = (
            self.fermi if self.fermi is not None and self.chk_shift.isChecked() else 0.0
        )
        ax = self.ax
        ax.clear()
        headers, columns = ["Path length (2pi/alat)"], [xs]
        nbnd = self.bands["nbnd"]
        for b in range(nbnd):
            ys = [row[b] for row in self.bands["values"]]
            ax.plot(xs, [y - shift for y in ys], color="#1f4e9c", linewidth=1.0)
            headers.append(f"Band {b + 1} (eV)")
            columns.append(ys)
        notation = self.combo_notation.currentData()
        if (
            notation is not None
            and notation >= 0
            and len(self.symmetry) == len(kpoints)
        ):
            # The path's corners; bands.x's own high-symmetry flags also mark
            # points inside a segment, where the labels would crowd the plot.
            vertices = set(klabels.path_vertices(kpoints))
            for k, entry in enumerate(self.symmetry):
                if not self.chk_all.isChecked() and k not in vertices:
                    continue
                for _first, _last, energy, names in entry["levels"]:
                    if notation < len(names):
                        ax.annotate(
                            names[notation].replace("_", ""),
                            (xs[k], energy - shift),
                            xytext=(3, 2),
                            textcoords="offset points",
                            fontsize=7,
                            color="#b03030",
                        )
        ticks = path_ticks(
            kpoints, xs, self.combo_labels.currentData(), None, self.ibrav, self.axes
        )
        draw_ticks(ax, ticks)
        if self.fermi is not None:
            ax.axhline(self.fermi - shift, color="#888888", linestyle=":")
        ax.set_ylabel("E - E_F (eV)" if shift else "Energy (eV)")
        ax.set_title("Band structure with the symmetry of each level (bands.x)")
        ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# matdyn.x: phonon dispersion and DOS


UNITS = (("cm⁻¹", "cm-1"), ("THz", "THz"), ("meV", "meV"))


class PhononDialog(PlotDialog):
    """Phonon dispersion along the q path, with the phonon DOS beside it."""

    export_suffix = "_phonons"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Phonons (matdyn.x)")
        kind = postproc.detect_kind(path)
        self.freq = postproc.read_freq(path) if kind == "freq" else None
        dos_path = path if kind == "phdos" else postproc.phdos_beside(path)
        self.phdos = postproc.read_phdos(dos_path) if dos_path else None
        self.labels = {}
        self.ibrav = self.axes = None
        if self.freq:
            self.labels = postproc.matdyn_labels(path, len(self.freq["qpoints"]))
            self.ibrav, self.axes = postproc.matdyn_lattice(path)
            if self.axes is None:
                self.ibrav, self.axes = hub_lattice(parent)
        self.combo_unit = self.combo("Unit:", UNITS, self.update_plot)
        self.chk_dos = self.check(
            "Phonon DOS", True, self.update_plot, enabled=self.phdos is not None
        )
        self.chk_partial = self.check(
            "Per atom",
            False,
            self.update_plot,
            enabled=bool(self.phdos and self.phdos["partial"]),
        )
        self.chk_corners = self.check(
            "Path corners", True, self.update_plot, enabled=self.freq is not None
        )
        self.combo_labels = self.combo(
            "Labels:",
            (
                ("Names", "names"),
                ("Coordinates (2π/alat)", "coordinates"),
                ("None", "none"),
            ),
            self.update_plot,
        )
        self.combo_labels.setEnabled(self.freq is not None)
        self.chk_input = self.check(
            "Names from the matdyn input",
            True,
            self.update_plot,
            enabled=bool(self.labels),
        )
        self.controls.addStretch()
        parts = []
        if self.freq:
            parts.append(
                f"{len(self.freq['qpoints'])} q points, {len(self.freq['frequencies'][0])} branches"
            )
            lowest = min(min(row) for row in self.freq["frequencies"])
            if lowest < -1.0:
                parts.append(f"lowest {lowest:.1f} cm⁻¹ (negative: imaginary)")
        if dos_path:
            parts.append(f"DOS from {os.path.basename(dos_path)}")
        self.lbl_info.setText("; ".join(parts))
        self.update_plot()

    def update_plot(self, *_args):
        unit = self.combo_unit.currentData()

        def conv(v):
            return postproc.convert_frequency(v, unit)

        self.figure.clear()
        with_dos = self.phdos is not None and self.chk_dos.isChecked()
        headers, columns = [], []
        if self.freq and with_dos:
            grid = self.figure.add_gridspec(1, 2, width_ratios=(3, 1), wspace=0.05)
            ax = self.figure.add_subplot(grid[0])
            ax_dos = self.figure.add_subplot(grid[1], sharey=ax)
        elif self.freq:
            ax, ax_dos = self.figure.add_subplot(111), None
        else:
            ax, ax_dos = None, self.figure.add_subplot(111)
        if ax is not None:
            q = self.freq["qpoints"]
            xs = path_distances(q)
            headers.append("Path length (2pi/alat)")
            columns.append(xs)
            n_branch = len(self.freq["frequencies"][0])
            for b in range(n_branch):
                ys = [conv(row[b]) for row in self.freq["frequencies"]]
                ax.plot(xs, ys, color="#1f4e9c", linewidth=1.1)
                headers.append(f"Branch {b + 1} ({unit})")
                columns.append(ys)
            ticks = path_ticks(
                q,
                xs,
                self.combo_labels.currentData(),
                self.labels if self.chk_input.isChecked() else None,
                self.ibrav,
                self.axes,
            )
            draw_ticks(ax, ticks, lines=self.chk_corners.isChecked())
            ax.axhline(0, color="#444444", linewidth=0.8)
            ax.set_ylabel(f"Frequency ({unit.replace('cm-1', 'cm⁻¹')})")
            ax.set_title("Phonon dispersion")
            ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        if ax_dos is not None and self.phdos:
            fs = [conv(v) for v in self.phdos["frequencies"]]
            dos = self.phdos["dos"]
            ax_dos.plot(dos, fs, color="#333333", linewidth=1.0, label="Total")
            ax_dos.fill_betweenx(fs, dos, color="#1f4e9c", alpha=0.15)
            headers += [f"DOS frequency ({unit})", "Phonon DOS"]
            columns += [fs, dos]
            if self.chk_partial.isChecked():
                for i, part in enumerate(self.phdos["partial"]):
                    ax_dos.plot(
                        part,
                        fs,
                        color=COLOURS[(i + 1) % len(COLOURS)],
                        linewidth=1.0,
                        label=f"atom {i + 1}",
                    )
                    headers.append(f"Phonon DOS atom {i + 1}")
                    columns.append(part)
                ax_dos.legend(loc="best", fontsize=8)
            ax_dos.set_xlabel("DOS")
            if ax is not None:
                ax_dos.tick_params(labelleft=False)
            else:
                ax_dos.set_ylabel(f"Frequency ({unit.replace('cm-1', 'cm⁻¹')})")
                ax_dos.set_title("Phonon density of states")
            ax_dos.grid(True, linestyle="--", alpha=0.4)
        self.table = (headers, columns)
        self.canvas.draw()


# --------------------------------------------------------------------------
# ph.x / dynmat.x at Gamma: modes, IR and Raman


class ModesDialog(PlotDialog):
    """Gamma-point modes: table, IR / Raman spectra, a mode moving in 3D."""

    export_suffix = "_modes"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Gamma-point modes")
        dyn_path, dynmat_path = postproc.dyn_companion(path)
        self.dyn = postproc.read_dyn(dyn_path) if dyn_path else None
        self.table_data = (
            postproc.read_dynmat_out(dynmat_path)["modes"] if dynmat_path else []
        )
        if not self.dyn and not self.table_data:
            raise ValueError("No ph.x dynamical-matrix file or dynmat.x output found")
        rows = self.table_data or [
            {"index": m["index"], "cm1": m["cm1"], "thz": m["thz"]}
            for m in self.dyn["modes"]
        ]
        self.rows = rows
        has_ir = any("ir" in r for r in rows)
        has_raman = any("raman" in r for r in rows)
        self.chk_ir = self.check("IR", True, self.update_plot, enabled=has_ir)
        self.chk_raman = self.check("Raman", True, self.update_plot, enabled=has_raman)
        self.spin_width = QDoubleSpinBox()
        self.spin_width.setRange(0.5, 200)
        self.spin_width.setValue(10)
        self.spin_width.setSuffix(" cm⁻¹")
        self.spin_width.valueChanged.connect(self.update_plot)
        self.add_control("Width:", self.spin_width)
        self.controls.addStretch()

        self.grid = QTableWidget(len(rows), 6)
        self.grid.setHorizontalHeaderLabels(
            ["Mode", "cm⁻¹", "THz", "IR (D/Å)²/amu", "Raman Å⁴/amu", "Depol."]
        )
        for r, row in enumerate(rows):
            values = [
                str(row["index"]),
                f"{row['cm1']:.2f}",
                f"{row['thz']:.4f}",
                f"{row['ir']:.4f}" if "ir" in row else "",
                f"{row['raman']:.4f}" if "raman" in row else "",
                f"{row['depol']:.4f}" if "depol" in row else "",
            ]
            for c, text in enumerate(values):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.grid.setItem(r, c, item)
        self.grid.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.grid.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.grid.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.grid.resizeRowsToContents()
        rows_height = sum(self.grid.rowHeight(r) for r in range(len(rows)))
        # Short tables fit their rows; long ones scroll.
        self.grid.setFixedHeight(
            min(240, self.grid.horizontalHeader().sizeHint().height() + rows_height + 6)
        )
        self.layout_main.insertWidget(2, self.grid)

        anim = QHBoxLayout()
        self.btn_play = QPushButton("Animate selected mode")
        self.btn_play.setCheckable(True)
        self.btn_play.toggled.connect(self.toggle_animation)
        anim.addWidget(self.btn_play)
        anim.addWidget(QLabel("Amplitude (Å):"))
        self.spin_amp = QDoubleSpinBox()
        self.spin_amp.setRange(0.05, 1.5)
        self.spin_amp.setSingleStep(0.05)
        self.spin_amp.setValue(0.3)
        anim.addWidget(self.spin_amp)
        anim.addStretch()
        self.layout_main.insertLayout(3, anim)
        can_animate = bool(self.dyn and self.dyn["atoms"]) and hasattr(
            parent, "load_structure_3d"
        )
        self.btn_play.setEnabled(can_animate)
        if not can_animate:
            self.btn_play.setToolTip(
                "Needs the ph.x dynamical-matrix file (fildyn) beside the output"
            )
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._frame)
        self.phase = 0
        info = []
        if dyn_path:
            info.append(f"modes from {os.path.basename(dyn_path)}")
        if dynmat_path:
            info.append(
                f"IR / Raman from {os.path.basename(dynmat_path)} (acoustic sum rule applied)"
            )
        if self.dyn and self.dyn.get("epsilon"):
            eps = self.dyn["epsilon"]
            info.append("ε∞ = " + ", ".join(f"{eps[i][i]:.3f}" for i in range(3)))
        self.lbl_info.setText("; ".join(info))
        self.ax = self.figure.add_subplot(111)
        if rows:
            self.grid.selectRow(len(rows) - 1)
            self.grid.scrollToTop()
        self.update_plot()

    def update_plot(self, *_args):
        ax = self.ax
        ax.clear()
        width = self.spin_width.value()
        top = max((r["cm1"] for r in self.rows), default=100.0)
        xs = [i * (top * 1.2 + 50) / 1000 for i in range(1001)]
        headers, columns = ["Frequency (cm-1)"], [xs]
        centres = [r["cm1"] for r in self.rows]
        for key, check, colour, name in (
            ("ir", self.chk_ir, "#d62728", "IR"),
            ("raman", self.chk_raman, "#1f77b4", "Raman"),
        ):
            if not check.isChecked():
                continue
            heights = [r.get(key, 0.0) for r in self.rows]
            if not any(heights):
                continue
            biggest = max(heights)
            ys = postproc.lorentzian_spectrum(xs, centres, heights, width)
            top_y = max(ys) or 1.0
            # Degenerate modes add up in the curve; the sticks show each mode.
            ys = [y / top_y for y in ys]
            ax.plot(
                xs,
                ys,
                color=colour,
                linewidth=1.3,
                label=f"{name} (strongest mode {biggest:.3g})",
            )
            ax.vlines(
                centres, 0, [h / biggest for h in heights], color=colour, alpha=0.5
            )
            headers.append(f"{name} (normalized)")
            columns.append(ys)
        if len(headers) == 1:
            ax.vlines(centres, 0, 1, color="#555555")
        ax.set_xlabel("Frequency (cm⁻¹)")
        ax.set_ylabel("Intensity (normalized)")
        ax.set_title("Gamma-point spectrum")
        ax.grid(True, linestyle="--", alpha=0.4)
        if len(headers) > 1:
            ax.legend(loc="best", fontsize=8)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()

    def _selected_mode(self):
        rows = self.grid.selectionModel().selectedRows()
        index = self.rows[rows[0].row()]["index"] if rows else self.rows[-1]["index"]
        return next((m for m in self.dyn["modes"] if m["index"] == index), None)

    def toggle_animation(self, on):
        if on:
            self.phase = 0
            self.timer.start(80)
            self.btn_play.setText("Stop")
        else:
            self.timer.stop()
            self.btn_play.setText("Animate selected mode")
            self.hub.load_structure_3d()

    def _frame(self):
        mode = self._selected_mode()
        if mode is None:
            return
        shifts = postproc.displacements(self.dyn, mode)
        factor = self.spin_amp.value() * math.sin(2 * math.pi * self.phase / 16)
        self.phase = (self.phase + 1) % 16
        elements = [a[0] for a in self.dyn["atoms"]]
        coords = [
            [x + factor * d for x, d in zip(atom[1], shift)]
            for atom, shift in zip(self.dyn["atoms"], shifts)
        ]
        self.hub.load_structure_3d(
            fit_camera=self.phase == 1,  # the first frame: the view takes in this cell
            structure=(elements, coords, self.dyn["lattice"] or []),
        )

    def closeEvent(self, event):  # pylint: disable=invalid-name
        if self.timer.isActive():
            self.btn_play.setChecked(False)
        super().closeEvent(event)


# --------------------------------------------------------------------------
# epsilon.x


class EpsilonDialog(PlotDialog):
    """Real and imaginary dielectric function, EELS, per component or averaged."""

    export_suffix = "_epsilon"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Dielectric function (epsilon.x)")
        self.data = postproc.read_epsilon(path)
        self.checks = {}
        for key, title in postproc.EPS_FILES:
            if key in self.data:
                self.checks[key] = self.check(
                    title, key in ("epsr", "epsi"), self.update_plot
                )
        self.combo_comp = self.combo(
            "Component:",
            (
                ("Average", "avg"),
                ("x", "x"),
                ("y", "y"),
                ("z", "z"),
                ("x, y, z", "all"),
            ),
            self.update_plot,
        )
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.update_plot()

    def update_plot(self, *_args):
        ax = self.ax
        ax.clear()
        comp = self.combo_comp.currentData()
        headers, columns = [], []
        colours = {
            "epsr": "#1f77b4",
            "epsi": "#d62728",
            "eels": "#2ca02c",
            "ieps": "#9467bd",
        }
        styles = {"x": "-", "y": "--", "z": ":"}
        for key, title in postproc.EPS_FILES:
            if key not in self.data or not self.checks[key].isChecked():
                continue
            entry = self.data[key]
            xs = entry["energies"]
            comps = entry["components"]
            if not headers:
                headers.append("Energy (eV)")
                columns.append(xs)
            if comp == "avg":
                series = {"": [sum(v) / len(v) for v in zip(*comps.values())]}
            elif comp == "all":
                series = comps
            else:
                series = {comp: comps.get(comp, [])}
            for axis, ys in series.items():
                label = f"{title} {axis}".strip()
                ax.plot(
                    xs,
                    ys,
                    color=colours[key],
                    linestyle=styles.get(axis, "-"),
                    linewidth=1.2,
                    label=label,
                )
                headers.append(label)
                columns.append(ys)
        ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_xlabel("Energy (eV)")
        ax.set_ylabel("ε")
        ax.set_title("Dielectric function (epsilon.x, independent particles)")
        ax.grid(True, linestyle="--", alpha=0.4)
        if headers:
            ax.legend(loc="best", fontsize=8)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# Opening


WINDOWS = {
    "pdos": PDOSDialog,
    "dos": DosxDialog,
    "projwfc": FatBandsDialog,
    "filband": BandSymmetryDialog,
    "freq": PhononDialog,
    "phdos": PhononDialog,
    "dyn": ModesDialog,
    "eps": EpsilonDialog,
}


def open_postproc_file(hub, path):
    """Open the window for the post-processing file at *path*; True if one opened."""
    kind = postproc.detect_kind(path)
    if kind is None:
        QMessageBox.information(
            hub,
            "Post-processing",
            f"{os.path.basename(path)} is not a file this analyzer reads.\n\n"
            "Supported: projwfc.x (PDOS files, output), dos.x, bands.x, matdyn.x "
            "(frequencies, DOS), ph.x dyn files with dynmat.x output, epsilon.x.",
        )
        return False
    try:
        dialog = WINDOWS[kind](hub, path)
    except (OSError, ValueError, KeyError, IndexError) as e:
        logging.error("Opening %s failed: %s", path, e, exc_info=True)
        QMessageBox.warning(
            hub, "Post-processing", f"Could not read {os.path.basename(path)}:\n{e}"
        )
        return False
    windows = getattr(hub, "postproc_windows", None)
    if windows is None:
        windows = hub.postproc_windows = []
    windows.append(dialog)
    dialog.finished.connect(
        lambda *_a, d=dialog: windows.remove(d) if d in windows else None
    )
    dialog.show()
    return True


class PostProcessingDialog(QDialog):
    """Lists the post-processing files beside the output; opens the chosen one."""

    def __init__(self, hub, directory):
        super().__init__(hub)
        self.hub = hub
        self.directory = directory
        self.setWindowTitle("Post-processing files")
        self.resize(620, 380)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(f"Found in {directory}:"))
        self.list = QListWidget()
        self.list.itemDoubleClicked.connect(self.open_selected)
        layout.addWidget(self.list, 1)
        self.lbl_empty = QLabel(
            "No post-processing files here. Use Browse to pick one elsewhere."
        )
        layout.addWidget(self.lbl_empty)
        row = QHBoxLayout()
        btn_browse = QPushButton("Browse...")
        btn_browse.clicked.connect(self.browse)
        row.addWidget(btn_browse)
        row.addStretch()
        self.btn_open = QPushButton("Open")
        self.btn_open.clicked.connect(self.open_selected)
        row.addWidget(self.btn_open)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        row.addWidget(btn_close)
        layout.addLayout(row)
        self.refresh()

    def refresh(self):
        self.list.clear()
        for kind, path in postproc.find_files(self.directory):
            item = QListWidgetItem(
                f"{postproc.KIND_TITLES[kind]}:  {os.path.basename(path)}"
            )
            item.setData(Qt.ItemDataRole.UserRole, path)
            self.list.addItem(item)
        has = self.list.count() > 0
        self.lbl_empty.setVisible(not has)
        self.btn_open.setEnabled(has)
        if has:
            self.list.setCurrentRow(0)

    def open_selected(self, *_args):
        item = self.list.currentItem()
        if item is not None:
            open_postproc_file(self.hub, item.data(Qt.ItemDataRole.UserRole))

    def browse(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open a post-processing file", self.directory, "All Files (*)"
        )
        if path:
            open_postproc_file(self.hub, path)
