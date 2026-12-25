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
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from . import klabels, postproc
from .arrow_style import ArrowStyle
from .gif_export import HAS_PIL, Image, encode_frames_to_gif
from .constants import BOHR_TO_ANGSTROM
from .bands_analysis import path_distances, reference_level, split_at_jumps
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


def guarded(dialog, slot, what, on_error=None):
    """*slot* for a Qt signal: an error is logged and reported, never raised into Qt."""

    def run(*args):
        try:
            return slot(*args)
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception(
                "Post-processing: %s failed in the window for %s",
                what,
                getattr(dialog, "path", "?"),
            )
            if on_error is not None:
                on_error()
            notify(getattr(dialog, "hub", None), f"{what} failed: {e}", 8000)
            return None

    return run


def hub_data(hub):
    """The pw.x data of the hub that opened the window, or {}."""
    parser = getattr(hub, "parser", None)
    return getattr(parser, "data", None) or {}


def fermi_level(hub, path):
    """(energy eV, source text) for "zero at E_F" of *path*'s run, or (None, "").

    Found by the run's prefix and outdir (dos.x, then pw.x outputs beside
    it), by the prefix alone when no run wrote that outdir. With no
    prefix to go by, the hub's pw.x output is used when it is in the same
    folder; a file of another run never borrows its level.
    """
    directory = os.path.dirname(path)
    prefix, outdir = postproc.run_for(path)
    level, source = postproc.fermi_for(directory, prefix, outdir)
    if level is not None:
        text = f"from {os.path.basename(source)}"
        both = postproc.spin_fermi_levels(source)
        if both:
            text += (
                f", the higher of spin up {both['up']:.3f} / down {both['down']:.3f} eV"
            )
        return level, text
    hub_path = getattr(hub, "file_path", "") or ""
    if prefix is None and os.path.dirname(hub_path) == directory:
        level, name = reference_level(hub_data(hub))
        if level is not None:
            return level, f"{name} of {os.path.basename(hub_path)}"
    return None, ""


def fermi_spin_levels(hub, path):
    """{"up", "down"} Fermi energies in eV for *path*'s run, or None."""
    directory = os.path.dirname(path)
    prefix, outdir = postproc.run_for(path)
    _level, source = postproc.fermi_for(directory, prefix, outdir)
    if source:
        return postproc.spin_fermi_levels(source)
    hub_path = getattr(hub, "file_path", "") or ""
    if prefix is None and os.path.dirname(hub_path) == directory:
        both = hub_data(hub).get("fermi_energies_ev") or []
        if len(both) == 2 and all(v is not None and math.isfinite(v) for v in both):
            return {"up": both[0], "down": both[1]}
    return None


def _is_grid(kpoints, vertices):
    """Whether the points are a grid (corners everywhere), not a path."""
    return len(vertices) > max(12, len(kpoints) // 2)


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def path_ticks(
    kpoints, xs, mode="names", input_labels=None, ibrav=None, axes=None, jumps=()
):
    """[(x, label)] at the corners of a k (or q) path; both ends of a jump are corners."""
    n = min(len(kpoints), len(xs))
    if n < 2:
        return []
    vertices = klabels.path_vertices(kpoints[:n])
    if _is_grid(kpoints[:n], vertices):
        return []  # a grid, not a path
    ends = {i for i in jumps if i + 1 < n} | {i + 1 for i in jumps if i + 1 < n}
    vertices = sorted(set(vertices) | ends)
    if mode == "none":
        return [(xs[i], "") for i in vertices]
    labels = klabels.vertex_labels(kpoints, vertices, mode, input_labels, ibrav, axes)
    return klabels.merged_ticks(xs, labels)


def path_axis(kpoints, input_jumps=None):
    """(path length of each point, jumps) along a k or q path; a grid has no jumps.

    *input_jumps* are the weight-1 rows of the input's path, None without one.
    """
    if len(kpoints) < 3 or _is_grid(kpoints, klabels.path_vertices(kpoints)):
        return path_distances(kpoints), set()
    jumps = klabels.path_jumps(kpoints, input_jumps)
    return path_distances(kpoints, jumps), jumps


def lattice_for(hub, path):
    """(ibrav, axes in alat) of *path*'s own pw.x run, for the cubic names.

    With no prefix to go by, that of the hub's output when it is in the same
    folder: another material's lattice gives wrong names.
    """
    ibrav, axes = postproc.pw_lattice(path)
    hub_path = getattr(hub, "file_path", "") or ""
    if axes is not None or postproc.prefix_for(path) is not None:
        return ibrav, axes
    if not hub_path or os.path.dirname(hub_path) != os.path.dirname(path):
        return None, None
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
        btn_csv.clicked.connect(guarded(self, self.export_csv, "Exporting the CSV"))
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
        box.currentIndexChanged.connect(guarded(self, slot, "Redrawing the plot"))
        return self.add_control(label, box)

    def check(self, text, checked, slot, enabled=True):
        box = QCheckBox(text)
        box.setChecked(checked and enabled)
        box.setEnabled(enabled)
        box.toggled.connect(guarded(self, slot, "Redrawing the plot"))
        return self.add_control(None, box)

    def export_csv(self):
        """Write the drawn curves, one column each."""
        headers, columns = self.table
        if not headers:
            QMessageBox.information(self, "Export CSV", "Nothing is drawn to export.")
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
        self.fermi_spin = fermi_spin_levels(parent, path)
        self.combo_group = self.combo("Group by:", GROUPINGS, self.regroup)
        self.chk_total = self.check("Total DOS", True, self.update_plot)
        self.chk_fill = self.check("Fill", True, self.update_plot)
        self.chk_shift = self.check(
            "Zero at E_F", True, self.update_plot, enabled=self.fermi is not None
        )
        self.controls.addStretch()
        self.groups = {}
        self.list = checklist([], guarded(self, self.update_plot, "Redrawing the plot"))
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
        shifting = self.fermi is not None and self.chk_shift.isChecked()
        shift = self.fermi if shifting else 0.0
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
            if getattr(self, "fermi_spin", None) and self.pdos["spin"]:
                spin_colours = {"up": "#1f4e9c", "down": "#c0392b"}
                for channel in ("up", "down"):
                    ax.axvline(
                        self.fermi_spin[channel] - shift,
                        color=spin_colours[channel],
                        linestyle=":",
                    )
            else:
                ax.axvline(self.fermi - shift, color="#888888", linestyle=":")
            # Empty bands far above E_F (a large nbnd) would squeeze the
            # interesting part; the toolbar still pans out to the rest.
            if xs and xs[-1] > self.fermi - shift + 10:
                ax.set_xlim(xs[0], self.fermi - shift + 10)
        ax.set_xlabel("E - E_F (eV)" if shifting else "Energy (eV)")
        ax.set_ylabel(
            "PDOS (states/eV)" + (" (spin down below 0)" if self.pdos["spin"] else "")
        )
        ax.set_title("Projected density of states (projwfc.x)")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(loc="best", fontsize=8)
        skipped = self.pdos.get("skipped") or []
        self.lbl_info.setText(
            f"{len(self.pdos['projections'])} projections, {len(xs)} energies"
            + (
                f"; left out (energies differ from the total): {', '.join(skipped)}"
                if skipped
                else ""
            )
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
        per_spin = self.data.get("fermi_spin")
        shifting = fermi is not None and self.chk_shift.isChecked()
        shift = fermi if shifting else 0.0
        # Keep every curve (spin up, spin down and the total integrated DOS) on
        # one common energy axis; with two Fermi energies both levels are marked.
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
        if per_spin:
            for channel in ("up", "down"):
                ax.axvline(
                    per_spin[channel] - shift, color=colours[channel], linestyle=":"
                )
            self.lbl_info.setText(
                f"E_F spin up {per_spin['up']:.3f} eV, down {per_spin['down']:.3f} eV "
                "(from the file header"
                + (f"; zero at {fermi:.3f} eV)" if shifting else ")")
            )
        elif fermi is not None:
            ax.axvline(fermi - shift, color="#888888", linestyle=":")
            self.lbl_info.setText(f"E_F = {fermi:.3f} eV (from the file header)")
        if len(self.data["dos"]) > 1:
            ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_xlabel("E - E_F (eV)" if shifting else "Energy (eV)")
        ax.set_ylabel("DOS (states/eV)")
        ax.set_title("Density of states (dos.x)")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(loc="upper left", fontsize=8)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# projwfc.x standard output: fat bands and Lowdin charges


def lowdin_row(atom, element, total, charges, orbitals):
    """Table texts of one atom; one with no states in the file has no charge to show."""
    if not element:
        return [str(atom), "?", "no atomic states"] + [""] * len(orbitals)
    return [str(atom), element, f"{total:.4f}"] + [
        f"{charges[o]:.4f}" if o in charges else "" for o in orbitals
    ]


class FatBandsDialog(PlotDialog):
    """Bands drawn with markers sized by each group's projection."""

    export_suffix = "_fatbands"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Fat bands (projwfc.x)")
        self.proj = postproc.read_projwfc(path)
        self.fermi, self.fermi_source = fermi_level(parent, path)
        self.fermi_spin = fermi_spin_levels(parent, path)
        self.ibrav, self.axes = lattice_for(parent, path)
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
        self.spin_scale.valueChanged.connect(
            guarded(self, self.update_plot, "Changing the marker size")
        )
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
        self.list = checklist([], guarded(self, self.update_plot, "Redrawing the plot"))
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
        self.input_labels, self.input_jumps = self._input_path()
        self.regroup()

    def _input_path(self):
        """({k index: label}, jumps or None) of the hub's pw.x input, when its path is this one.

        projwfc.x prints the k points of the pw.x run it read; that run's
        input names the path's points and says where the path jumps.
        """
        n = len(self.proj["kpoints"]) // (2 if self.proj["spin"] else 1)
        data = hub_data(self.hub)
        hub_bands = (data.get("bands") or {}).get("kpoints") or []
        hub_path = getattr(self.hub, "file_path", None)
        if len(hub_bands) != n or not hub_path:
            return {}, None
        jumps = None
        for candidate in klabels.input_candidates(hub_path, data.get("input_file")):
            path = (
                klabels.read_input_path(candidate, n)
                if os.path.isfile(candidate)
                else None
            )
            if not path:
                continue
            if jumps is None:
                jumps = path["jumps"]
            if path["labels"]:
                return path["labels"], path["jumps"]
        return {}, jumps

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
            values = lowdin_row(atom, element, total, charges, orbitals)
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
        xs, jumps = path_axis(kpoints, self.input_jumps)
        channel = (
            "down"
            if self.proj["spin"] and self.combo_spin.currentData() == 1
            else "up"
        )
        fermi_spin = getattr(self, "fermi_spin", None)
        fermi = (
            fermi_spin[channel] if fermi_spin and self.proj["spin"] else self.fermi
        )
        shifting = fermi is not None and self.chk_shift.isChecked()
        shift = fermi if shifting else 0.0
        ax = self.ax
        ax.clear()
        n_bands = min(len(e) for e in energies) if energies else 0
        headers = ["Path length (2pi/alat)"]
        columns = [xs]
        for b in range(n_bands):
            ys = [energies[k][b] - shift for k in range(len(xs))]
            # No line across a jump of the path.
            for piece_x, piece_y in split_at_jumps(xs, ys, jumps):
                ax.plot(piece_x, piece_y, color="#bbbbbb", linewidth=0.8, zorder=1)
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
        ticks = path_ticks(
            kpoints,
            xs,
            self.combo_labels.currentData(),
            self.input_labels,
            self.ibrav,
            self.axes,
            jumps,
        )
        draw_ticks(ax, ticks)
        if fermi is not None:
            ax.axhline(fermi - shift, color="#888888", linestyle=":")
        ax.set_ylabel("E - E_F (eV)" if shifting else "Energy (eV)")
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
            raise ValueError(
                "No bands.x filband file could be matched to this output. "
                "Put the bands.x input (the .in file that names filband) "
                "beside it."
            )
        self.bands = postproc.read_plot_file(filband)
        rap_path = filband + ".rap"
        self.rap = postproc.read_rap(rap_path) if os.path.isfile(rap_path) else None
        self.symmetry = postproc.read_bands_symmetry(stdout) if stdout else []
        self.fermi, self.fermi_source = fermi_level(parent, path)
        both = fermi_spin_levels(parent, path)
        if both:
            # The file holds one spin channel: its own level, not the higher.
            self.fermi = both[postproc.bands_spin(filband)]
        self.ibrav, self.axes = lattice_for(parent, path)
        notations = max(
            (len(l[3]) for s in self.symmetry for l in s["levels"]), default=0
        )
        self.combo_notation = self.combo(
            "Representations:",
            [("None", -1)] + [(f"Notation {i + 1}", i) for i in range(notations)],
            self.update_plot,
        )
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
        if notations:
            # Signals blocked: update_plot below draws once everything exists.
            self.combo_notation.blockSignals(True)
            self.combo_notation.setCurrentIndex(1)
            self.combo_notation.blockSignals(False)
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
        xs, jumps = path_axis(kpoints)
        shifting = self.fermi is not None and self.chk_shift.isChecked()
        shift = self.fermi if shifting else 0.0
        ax = self.ax
        ax.clear()
        headers, columns = ["Path length (2pi/alat)"], [xs]
        nbnd = self.bands["nbnd"]
        for b in range(nbnd):
            ys = [row[b] for row in self.bands["values"]]
            for piece_x, piece_y in split_at_jumps(xs, [y - shift for y in ys], jumps):
                ax.plot(piece_x, piece_y, color="#1f4e9c", linewidth=1.0)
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
            kpoints,
            xs,
            self.combo_labels.currentData(),
            None,
            self.ibrav,
            self.axes,
            jumps,
        )
        draw_ticks(ax, ticks)
        if self.fermi is not None:
            ax.axhline(self.fermi - shift, color="#888888", linestyle=":")
        ax.set_ylabel("E - E_F (eV)" if shifting else "Energy (eV)")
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
        self.input_jumps = None
        self.ibrav = self.axes = None
        if self.freq:
            self.labels = postproc.matdyn_labels(path, len(self.freq["qpoints"]))
            self.input_jumps = postproc.matdyn_jumps(path, len(self.freq["qpoints"]))
            self.ibrav, self.axes = postproc.matdyn_lattice(path)
            if self.axes is None:
                self.ibrav, self.axes = lattice_for(parent, path)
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
        elif with_dos:
            ax, ax_dos = None, self.figure.add_subplot(111)
        else:
            ax, ax_dos = None, None
        if ax is not None:
            q = self.freq["qpoints"]
            xs, jumps = path_axis(q, self.input_jumps)
            headers.append("Path length (2pi/alat)")
            columns.append(xs)
            n_branch = len(self.freq["frequencies"][0])
            for b in range(n_branch):
                ys = [conv(row[b]) for row in self.freq["frequencies"]]
                for piece_x, piece_y in split_at_jumps(xs, ys, jumps):
                    ax.plot(piece_x, piece_y, color="#1f4e9c", linewidth=1.1)
                headers.append(f"Branch {b + 1} ({unit})")
                columns.append(ys)
            ticks = path_ticks(
                q,
                xs,
                self.combo_labels.currentData(),
                self.labels if self.chk_input.isChecked() else None,
                self.ibrav,
                self.axes,
                jumps,
            )
            draw_ticks(ax, ticks, lines=self.chk_corners.isChecked())
            ax.axhline(0, color="#444444", linewidth=0.8)
            ax.set_ylabel(f"Frequency ({unit.replace('cm-1', 'cm⁻¹')})")
            ax.set_title("Phonon dispersion")
            ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        if ax_dos is not None and self.phdos:
            fs = [conv(v) for v in self.phdos["frequencies"]]

            # A density on the frequency axis: states per unit, integral 3 nat.
            def conv_dos(values):
                return [postproc.convert_phonon_dos(v, unit) for v in values]

            dos_unit = f"states/{unit}"
            dos = conv_dos(self.phdos["dos"])
            ax_dos.plot(dos, fs, color="#333333", linewidth=1.0, label="Total")
            ax_dos.fill_betweenx(fs, dos, color="#1f4e9c", alpha=0.15)
            headers += [f"DOS frequency ({unit})", f"Phonon DOS ({dos_unit})"]
            columns += [fs, dos]
            if self.chk_partial.isChecked():
                for i, raw in enumerate(self.phdos["partial"]):
                    part = conv_dos(raw)
                    ax_dos.plot(
                        part,
                        fs,
                        color=COLOURS[(i + 1) % len(COLOURS)],
                        linewidth=1.0,
                        label=f"atom {i + 1}",
                    )
                    headers.append(f"Phonon DOS atom {i + 1} ({dos_unit})")
                    columns.append(part)
                ax_dos.legend(loc="best", fontsize=8)
            ax_dos.set_xlabel(f"DOS ({dos_unit.replace('cm-1', 'cm⁻¹')})")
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
    """Phonon modes: a table, a spectrum or the dispersion, and the mode in 3D.

    Opened on a ph.x dyn file or dynmat.x output (Gamma, with IR and Raman
    when dynmat.x computed them) or on matdyn.x's ``flvec`` file (every q of
    the path). In 3D the selected mode moves, or stands still with an arrow
    on each atom; a mode at q != 0 is shown across a supercell, each cell
    moving with its phase exp(i q.R).
    """

    export_suffix = "_modes"
    FRAMES = 16

    def __init__(self, parent, path):
        super().__init__(parent, path, "Phonon modes")
        self.kind = postproc.detect_kind(path)
        self.ir_raman = []
        self.freq_labels = {}
        input_jumps = None
        if self.kind == "modes":
            data = postproc.read_modes_file(path)
            self.qpoints = data["qpoints"]
            self.structure = data["structure"]
            self.freq_labels = postproc.modes_labels(path, len(self.qpoints))
            input_jumps = postproc.modes_jumps(path, len(self.qpoints))
            info = [f"{len(self.qpoints)} q points from {os.path.basename(path)}"]
            if self.structure is None:
                info.append("no force-constant file of its matdyn input here, so no 3D")
            elif data["eigenvectors"]:
                info.append("eigenvectors (fleig) divided by √mass into displacements")
        else:
            info = []
            dyn_path, dynmat_path = postproc.dyn_companion(path)
            self.ir_raman = (
                postproc.read_dynmat_out(dynmat_path)["modes"] if dynmat_path else []
            )
            dyn = None
            if dyn_path:
                try:
                    dyn = postproc.read_dyn(dyn_path)
                except (OSError, ValueError, IndexError, KeyError) as e:
                    if not self.ir_raman:
                        raise
                    logging.warning(
                        "Phonon modes: reading the dyn file %s failed: %s", dyn_path, e
                    )
                    info.append(
                        f"{os.path.basename(dyn_path)} could not be read "
                        "(only text dyn files are), so no 3D"
                    )
            if dynmat_path:
                own, own_path = postproc.dynmat_modes(dynmat_path, self.ir_raman)
            elif postproc.dynmat_writer(path):
                own, own_path = postproc.read_filout(path), path
            else:
                own, own_path = None, None
            if dyn is None and not self.ir_raman and not own:
                raise ValueError(
                    "No ph.x dynamical-matrix file or dynmat.x output found"
                )
            self.structure = dyn
            source = own or dyn
            self.qpoints = [
                {
                    "q": source["q"] if source else [0.0, 0.0, 0.0],
                    "modes": source["modes"] if source else [],
                }
            ]
            corrections = (
                postproc.dynmat_corrections(dynmat_path, bool(dyn and dyn.get("epsilon")))
                if dynmat_path
                else ""
            )
            if own:
                info.append(
                    f"modes from {os.path.basename(own_path)} (dynmat.x"
                    + (f": {corrections})" if corrections else ")")
                )
            elif dyn:
                info.append(
                    f"modes from {os.path.basename(dyn_path)}"
                    + (
                        " (ph.x: before dynmat.x's acoustic sum rule and LO-TO term)"
                        if self.ir_raman
                        else ""
                    )
                )
            if dynmat_path:
                info.append(
                    f"frequencies, IR and Raman from {os.path.basename(dynmat_path)} "
                    f"({corrections})"
                )
            if dyn and dyn.get("epsilon"):
                eps = dyn["epsilon"]
                info.append("ε∞ = " + ", ".join(f"{eps[i][i]:.3f}" for i in range(3)))
        self.lbl_info.setText("; ".join(info))
        self.dispersion_xs, self.dispersion_jumps = path_axis(
            [b["q"] for b in self.qpoints], input_jumps
        )

        # Top: q point (matdyn) or IR / Raman (Gamma).
        self.combo_q = QComboBox()
        for n, block in enumerate(self.qpoints):
            name = self.freq_labels.get(n)
            q = ", ".join(f"{v:.3f}" for v in block["q"])
            self.combo_q.addItem(f"{n + 1}: ({q})" + (f"  {name}" if name else ""), n)
        self.combo_q.currentIndexChanged.connect(
            guarded(self, self.on_q_changed, "Choosing the q point")
        )
        self.add_control("q point:" if len(self.qpoints) > 1 else "", self.combo_q)
        self.combo_q.setVisible(len(self.qpoints) > 1)
        has_ir = any("ir" in r for r in self.ir_raman)
        has_raman = any("raman" in r for r in self.ir_raman)
        self.chk_ir = self.check("IR", True, self.update_plot, enabled=has_ir)
        self.chk_raman = self.check("Raman", True, self.update_plot, enabled=has_raman)
        self.spin_width = QDoubleSpinBox()
        self.spin_width.setRange(0.5, 200)
        self.spin_width.setValue(10)
        self.spin_width.setSuffix(" cm⁻¹")
        self.spin_width.valueChanged.connect(
            guarded(self, self.update_plot, "Changing the line width")
        )
        lbl_width = QLabel("Width:")
        self.controls.addWidget(lbl_width)
        self.controls.addWidget(self.spin_width)
        for widget in (self.chk_ir, self.chk_raman, lbl_width, self.spin_width):
            widget.setVisible(self.kind != "modes")
        self.controls.addStretch()

        self.grid = QTableWidget(0, 6)
        self.grid.setHorizontalHeaderLabels(
            ["Mode", "cm⁻¹", "THz", "IR (D/Å)²/amu", "Raman Å⁴/amu", "Depol."]
        )
        self.grid.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.grid.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.grid.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.grid.itemSelectionChanged.connect(
            guarded(self, self.on_mode_changed, "Choosing the mode")
        )
        self.layout_main.insertWidget(2, self.grid)

        # 3D: supercell, arrows, animation, GIF.
        row3d = QHBoxLayout()
        row3d.addWidget(QLabel("3D cells:"))
        self.cell_spins = []
        for axis in "abc":
            spin = QSpinBox()
            spin.setRange(1, 6)
            spin.setPrefix(f"{axis} ")
            spin.setToolTip(
                f"Copies of the cell along {axis}. A mode at q != 0 needs several "
                "to show its wave (2 for a zone-boundary point)."
            )
            spin.valueChanged.connect(self._redraw_3d)
            row3d.addWidget(spin)
            self.cell_spins.append(spin)
        self.chk_arrows = QCheckBox("Arrows")
        self.chk_arrows.setChecked(True)
        self.chk_arrows.setToolTip("An arrow on each atom along its displacement")
        self.chk_arrows.toggled.connect(self._redraw_3d)
        row_arrows = QHBoxLayout()
        row_arrows.addWidget(self.chk_arrows)
        row_arrows.addWidget(QLabel("Length:"))
        self.spin_arrow = QDoubleSpinBox()
        self.spin_arrow.setRange(0.2, 5.0)
        self.spin_arrow.setSingleStep(0.2)
        self.spin_arrow.setValue(1.0)
        self.spin_arrow.setToolTip(
            "Arrow length; the largest displacement gets 2 Å times this"
        )
        self.spin_arrow.valueChanged.connect(self._redraw_3d)
        row_arrows.addWidget(self.spin_arrow)
        self.arrow_style = ArrowStyle(
            os.path.join(os.path.dirname(__file__), "settings.json"),
            "mode_arrows",
            "#33cc33",
            self.show_static,
        )
        row_arrows.addWidget(self.arrow_style)
        row_arrows.addStretch()
        row3d.addWidget(QLabel("Amplitude (Å):"))
        self.spin_amp = QDoubleSpinBox()
        self.spin_amp.setRange(0.05, 2.0)
        self.spin_amp.setSingleStep(0.05)
        self.spin_amp.setValue(0.4)
        self.spin_amp.valueChanged.connect(self._redraw_3d)
        row3d.addWidget(self.spin_amp)
        self.btn_play = QPushButton("Animate")
        self.btn_play.setCheckable(True)
        self.btn_play.toggled.connect(
            guarded(self, self.toggle_animation, "Starting or stopping the animation")
        )
        row3d.addWidget(self.btn_play)
        self.btn_gif = QPushButton("Save GIF...")
        self.btn_gif.clicked.connect(guarded(self, self.save_gif, "Saving the GIF"))
        row3d.addWidget(self.btn_gif)
        row3d.addStretch()
        self.layout_main.insertLayout(3, row3d)
        self.layout_main.insertLayout(4, row_arrows)
        self.can_3d = bool(self.structure and self.structure.get("atoms")) and hasattr(
            parent, "load_structure_3d"
        )
        if not HAS_PIL:
            self.btn_gif.setEnabled(False)
            self.btn_gif.setToolTip("Pillow is not installed")
        for widget in [
            *self.cell_spins,
            self.chk_arrows,
            self.spin_arrow,
            self.arrow_style,
            self.spin_amp,
            self.btn_play,
            self.btn_gif,
        ]:
            if not self.can_3d:
                widget.setEnabled(False)
                widget.setToolTip(
                    "Needs the structure: the ph.x dyn file or matdyn's force constants"
                )

        self.arrow_names = []
        self.timer = QTimer(self)
        self.timer.timeout.connect(
            guarded(
                self,
                self._frame,
                "Animating the mode",
                on_error=lambda: self.btn_play.setChecked(False),
            )
        )
        self.phase = 0
        self._fitted = False
        self.ax = self.figure.add_subplot(111)
        self.canvas.mpl_connect(
            "button_press_event", guarded(self, self.on_plot_click, "Picking a mode")
        )
        start = 0
        if self.kind == "modes":
            # The first q away from Gamma: its acoustic modes are not all zero.
            start = 1 if len(self.qpoints) > 1 else 0
        self.combo_q.setCurrentIndex(start)
        self.on_q_changed()

    # -- data of the current q

    def current_block(self):
        return self.qpoints[self.combo_q.currentData() or 0]

    def current_rows(self):
        """Table rows of the current q: dynmat.x's at Gamma when it is there."""
        if self.ir_raman and self.kind != "modes":
            return self.ir_raman
        return [
            {"index": m["index"], "cm1": m["cm1"], "thz": m["thz"]}
            for m in self.current_block()["modes"]
        ]

    def selected_mode(self):
        rows = self.current_rows()
        selected = self.grid.selectionModel().selectedRows()
        if not rows:
            return None
        index = rows[selected[0].row() if selected else len(rows) - 1]["index"]
        return next(
            (m for m in self.current_block()["modes"] if m["index"] == index), None
        )

    def on_q_changed(self, *_args):
        rows = self.current_rows()
        self.grid.blockSignals(True)
        self.grid.setRowCount(len(rows))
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
        for c in (3, 4, 5):
            self.grid.setColumnHidden(c, not self.ir_raman or self.kind == "modes")
        self.grid.resizeRowsToContents()
        height = sum(self.grid.rowHeight(r) for r in range(len(rows)))
        self.grid.setFixedHeight(
            min(240, self.grid.horizontalHeader().sizeHint().height() + height + 6)
        )
        if rows:
            self.grid.selectRow(len(rows) - 1)
        self.grid.blockSignals(False)
        self.grid.scrollToTop()
        self.update_plot()
        self.show_static()

    def on_mode_changed(self):
        self.update_plot()
        self.show_static()

    # -- plot

    def update_plot(self, *_args):
        ax = self.ax
        ax.clear()
        if self.kind == "modes":
            self._plot_dispersion(ax)
        else:
            self._plot_spectrum(ax)
        self.figure.tight_layout()
        self.canvas.draw()

    def _plot_dispersion(self, ax):
        xs = self.dispersion_xs
        n_branch = min(len(b["modes"]) for b in self.qpoints)
        headers, columns = ["Path length (2pi/alat)"], [xs]
        for b in range(n_branch):
            ys = [block["modes"][b]["cm1"] for block in self.qpoints]
            for piece_x, piece_y in split_at_jumps(xs, ys, self.dispersion_jumps):
                ax.plot(piece_x, piece_y, color="#1f4e9c", linewidth=1.0)
            headers.append(f"Mode {b + 1} (cm-1)")
            columns.append(ys)
        n = self.combo_q.currentData() or 0
        mode = self.selected_mode()
        ax.axvline(xs[n], color="#d62728", linewidth=0.8, linestyle="--")
        if mode is not None:
            ax.plot([xs[n]], [mode["cm1"]], "o", color="#d62728", markersize=8)
        ticks = path_ticks(
            [b["q"] for b in self.qpoints],
            xs,
            "names",
            self.freq_labels,
            jumps=self.dispersion_jumps,
        )
        draw_ticks(ax, ticks)
        ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_ylabel("Frequency (cm⁻¹)")
        ax.set_title("Phonon dispersion: click a branch to pick its mode")
        ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        self.table = (headers, columns)

    def _plot_spectrum(self, ax):
        rows = self.current_rows()
        width = self.spin_width.value()
        centres = [r["cm1"] for r in rows]
        lo = min(0.0, min(centres, default=0.0) - max(50.0, width * 5))
        hi = max(100.0, max(centres, default=100.0) * 1.2 + 50.0)
        xs = [lo + i * (hi - lo) / 1000 for i in range(1001)]
        headers, columns = ["Frequency (cm-1)"], [xs]
        for key, check, colour, name in (
            ("ir", self.chk_ir, "#d62728", "IR"),
            ("raman", self.chk_raman, "#1f77b4", "Raman"),
        ):
            if not check.isChecked():
                continue
            heights = [r.get(key, 0.0) for r in rows]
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
            headers = ["Mode", "Frequency (cm-1)", "Frequency (THz)"]
            columns = [
                [r["index"] for r in rows],
                [r["cm1"] for r in rows],
                [r["thz"] for r in rows],
            ]
        mode = self.selected_mode()
        if mode is not None:
            chosen = next(
                (r["cm1"] for r in rows if r["index"] == mode["index"]), mode["cm1"]
            )
            ax.axvline(chosen, color="#2ca02c", linestyle="--", linewidth=0.9)
        ax.set_xlabel("Frequency (cm⁻¹)")
        ax.set_ylabel("Intensity (normalized)")
        ax.set_title("Gamma-point spectrum")
        ax.grid(True, linestyle="--", alpha=0.4)
        if len(headers) > 1:
            ax.legend(loc="best", fontsize=8)
        self.table = (headers, columns)

    def on_plot_click(self, event):
        """In the dispersion, pick the q point and branch nearest the click."""
        if self.kind != "modes" or event.inaxes is not self.ax or event.xdata is None:
            return
        xs = self.dispersion_xs
        n = min(range(len(xs)), key=lambda i: abs(xs[i] - event.xdata))
        modes = self.qpoints[n]["modes"]
        b = min(range(len(modes)), key=lambda i: abs(modes[i]["cm1"] - event.ydata))
        self.combo_q.setCurrentIndex(n)  # rebuilds the table
        self.grid.selectRow(b)

    # -- 3D

    def repeats(self):
        return tuple(spin.value() for spin in self.cell_spins)

    def _plotter(self):
        context = getattr(self.hub, "context", None)
        plotter = getattr(context, "plotter", None)
        if plotter is None:
            mw = getattr(self.hub, "mw", None)
            plotter = getattr(getattr(mw, "view_3d_manager", None), "plotter", None)
        return plotter

    def _draw(self, phase, arrows):
        mode = self.selected_mode()
        if not self.can_3d or mode is None:
            return
        q = self.current_block()["q"]
        amplitude = self.spin_amp.value()
        moving = phase is not None
        frame = postproc.mode_frame(
            self.structure,
            mode,
            q,
            phase if moving else 0.0,
            amplitude if moving else 0.0,
            self.repeats(),
        )
        self.hub.load_structure_3d(fit_camera=not self._fitted, structure=frame)
        self._fitted = True
        self.clear_arrows()
        if arrows:
            self.draw_arrows(mode, q)

    def draw_arrows(self, mode, q):
        plotter = self._plotter()
        if plotter is None:
            return
        try:
            import pyvista as pv  # pylint: disable=import-outside-toplevel

            # Choose a global phase that maximizes the real displacement
            # norm so complex modes near +/-i (or circularly polarized modes
            # where sum(u^2) == 0) do not vanish at phase=0.
            vecs = mode.get("vector") or ()
            phase_sum = sum(c * c for atom_u in vecs for c in atom_u)
            if abs(phase_sum) > 1e-12:
                arrow_phase = -0.5 * math.atan2(phase_sum.imag, phase_sum.real)
            elif any(
                sum(abs(c) ** 2 for c in atom_u) > 4e-4
                and sum(c.real**2 for c in atom_u) < 4e-4
                for atom_u in vecs
            ):
                arrow_phase = 0.25 * math.pi
            else:
                arrow_phase = 0.0
            rest = postproc.mode_frame(
                self.structure, mode, q, arrow_phase, 0.0, self.repeats()
            )[1]
            moved = postproc.mode_frame(
                self.structure, mode, q, arrow_phase, 1.0, self.repeats()
            )[1]
            for i, (a, b) in enumerate(zip(rest, moved)):
                vec = [b[c] - a[c] for c in range(3)]
                length = math.sqrt(sum(v * v for v in vec))
                if length < 0.02:
                    continue
                direction = [v / length for v in vec]
                # From the centre, so a base length clears the atom's sphere.
                arrow = pv.Arrow(
                    start=a,
                    direction=direction,
                    scale=0.9 + 2.0 * self.spin_arrow.value() * length,
                    shaft_radius=0.03,
                    tip_radius=0.08,
                    tip_length=0.25,
                    shaft_resolution=self.arrow_style.resolution(),
                    tip_resolution=self.arrow_style.resolution(),
                )
                name = f"qe_mode_arrow_{i}"
                plotter.add_mesh(arrow, color=self.arrow_style.colour(), name=name)
                self.arrow_names.append(name)
            plotter.render()
        # C++ library boundary: VTK/pyvista exceptions do not map to Python types
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.warning("Drawing the mode arrows failed: %s", e)

    def clear_arrows(self):
        plotter = self._plotter()
        if plotter is not None:
            for name in self.arrow_names:
                try:
                    plotter.remove_actor(name)
                except (RuntimeError, AttributeError, KeyError, ValueError) as e:
                    # The view may already have dropped it (a redraw, a closed window).
                    logging.debug("Removing mode arrow %s failed: %s", name, e)
        self.arrow_names = []

    def _redraw_3d(self, *_args):
        """show_static for a signal of the 3D controls."""
        guarded(self, self.show_static, "Redrawing the 3D view")()

    def show_static(self, *_args):
        """The structure at rest, with the arrows when they are on."""
        if self.timer.isActive() or not self.can_3d:
            return
        self._draw(None, self.chk_arrows.isChecked())

    def toggle_animation(self, on):
        if on:
            self.phase = 0
            self.timer.start(70)
            self.btn_play.setText("Stop")
        else:
            self.timer.stop()
            self.btn_play.setText("Animate")
            self.show_static()

    def _frame(self):
        self._draw(2 * math.pi * self.phase / self.FRAMES, False)
        self.phase = (self.phase + 1) % self.FRAMES

    def save_gif(self):
        """One period of the selected mode, captured from the 3D view, as a GIF."""
        if not HAS_PIL or not self.can_3d or getattr(self, "_gif_saving", False):
            return
        plotter = self._plotter()
        if plotter is None:
            QMessageBox.warning(self, "Save GIF", "The 3D view is not available.")
            return
        dialog = QDialog(self)
        dialog.setWindowTitle("GIF Settings")
        form = QFormLayout(dialog)
        spin_fps = QSpinBox()
        spin_fps.setRange(1, 60)
        spin_fps.setValue(15)
        form.addRow("FPS:", spin_fps)
        spin_frames = QSpinBox()
        spin_frames.setRange(8, 64)
        spin_frames.setValue(24)
        form.addRow("Frames per period:", spin_frames)
        chk_trans = QCheckBox()
        chk_trans.setChecked(False)
        form.addRow("Transparent:", chk_trans)
        chk_hq = QCheckBox()
        chk_hq.setChecked(True)
        form.addRow("High Quality (Adaptive):", chk_hq)
        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        btns.accepted.connect(dialog.accept)
        btns.rejected.connect(dialog.reject)
        form.addRow(btns)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return
        mode = self.selected_mode()
        default_path = get_default_export_path(
            self.path, suffix=f"_mode{mode['index'] if mode else ''}", extension=".gif"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Save GIF", default_path, "GIF Files (*.gif)"
        )
        if not path:
            return
        if not path.lower().endswith(".gif"):
            path += ".gif"
        if self.btn_play.isChecked():
            self.btn_play.setChecked(False)
        frames = spin_frames.value()
        images = []
        self._gif_saving = True
        self.setCursor(Qt.CursorShape.WaitCursor)
        try:
            for n in range(frames):
                self._draw(2 * math.pi * n / frames, False)
                QApplication.processEvents()
                if getattr(self, "_is_closing", False):
                    return
                plotter.render()
                img = plotter.screenshot(
                    transparent_background=chk_trans.isChecked(), return_img=True
                )
                if img is not None:
                    images.append(Image.fromarray(img))
            if images:
                encode_frames_to_gif(
                    images,
                    path,
                    spin_fps.value(),
                    chk_trans.isChecked(),
                    chk_hq.isChecked(),
                )
                notify(self.hub, f"GIF saved to: {os.path.basename(path)}", 5000)
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception("Post-processing: saving the GIF %s failed", path)
            QMessageBox.critical(self, "Error", f"Failed to save GIF:\n{e}")
        finally:
            self._gif_saving = False
            if not getattr(self, "_is_closing", False):
                self.setCursor(Qt.CursorShape.ArrowCursor)
                self.show_static()

    def reject(self):
        """Route Esc through close() so closeEvent cleanup always runs."""
        # Esc must run closeEvent cleanup (QDialog.reject only hides)
        self.close()

    def closeEvent(self, event):  # pylint: disable=invalid-name
        self._is_closing = True
        self.timer.stop()
        self.clear_arrows()
        # Not on File > New, which closes the windows of the old document.
        suppressed = getattr(self.hub, "_suppress_restore", False) is True
        if self.can_3d and self._fitted and not suppressed:
            self.hub.redraw_structure(fit_camera=True)
        # accept() not super().closeEvent(): QDialog.closeEvent calls reject(),
        # which is routed back through close() and would recurse.
        event.accept()


# --------------------------------------------------------------------------
# epsilon.x


class EpsilonDialog(PlotDialog):
    """The dielectric function, EELS and the optical constants, per component or averaged."""

    export_suffix = "_epsilon"

    # quantity: ((key of postproc.optical_constants, curve label), ...), y label, title
    DERIVED = {
        "nk": ((("n", "n"), ("k", "k")), "n, k", "Complex refractive index"),
        "alpha": ((("alpha", "α"),), "α (cm⁻¹)", "Absorption coefficient"),
        "refl": ((("reflectivity", "R"),), "R", "Reflectivity at normal incidence"),
    }
    COLOURS = {
        "epsr": "#1f77b4",
        "epsi": "#d62728",
        "eels": "#2ca02c",
        "ieps": "#9467bd",
        "n": "#1f77b4",
        "k": "#d62728",
        "alpha": "#ff7f0e",
        "reflectivity": "#17becf",
    }

    def __init__(self, parent, path):
        super().__init__(parent, path, "Dielectric function (epsilon.x)")
        self.data = postproc.read_epsilon(path)
        quantities = [("Dielectric function", "eps")]
        if postproc.has_optical_constants(self.data):
            quantities += [
                ("Refractive index n, k", "nk"),
                ("Absorption coefficient", "alpha"),
                ("Reflectivity", "refl"),
            ]
        self.combo_quantity = self.combo("Show:", quantities, self.update_plot)
        self.combo_quantity.setToolTip(
            "n + ik = √ε, the absorption coefficient α = 2ωk/c and the reflectivity at "
            "normal incidence are calculated from Re ε and Im ε. The average is that of "
            "ε over x, y and z."
        )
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
        self.combo_x = self.combo(
            "Axis:", (("Energy", "ev"), ("Wavelength", "nm")), self.update_plot
        )
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.update_plot()

    @staticmethod
    def _series(comps, comp):
        """{suffix: values} of the chosen component(s) of one quantity."""
        if comp == "avg":
            return {"": [sum(v) / len(v) for v in zip(*comps.values())]}
        if comp == "all":
            return comps
        return {comp: comps[comp]} if comps.get(comp) else {}

    def _curves(self, quantity, comp):
        """[(key, title, axis, energies, values)] to draw."""
        out = []
        if quantity == "eps":
            for key, title in postproc.EPS_FILES:
                if key in self.data and self.checks[key].isChecked():
                    entry = self.data[key]
                    for axis, ys in self._series(entry["components"], comp).items():
                        out.append((key, title, axis, entry["energies"], ys))
            return out
        energies = self.data["epsr"]["energies"]
        real = self._series(self.data["epsr"]["components"], comp)
        imag = self._series(self.data["epsi"]["components"], comp)
        constants = {
            axis: postproc.optical_constants(energies, real[axis], imag[axis])
            for axis in real
            if axis in imag
        }
        for key, title in self.DERIVED[quantity][0]:
            for axis, values in constants.items():
                out.append((key, title, axis, energies, values[key]))
        return out

    def update_plot(self, *_args):
        ax = self.ax
        ax.clear()
        quantity = self.combo_quantity.currentData()
        wavelength = self.combo_x.currentData() == "nm"
        for box in self.checks.values():
            box.setEnabled(quantity == "eps")
        x_name, unit = ("Wavelength", "nm") if wavelength else ("Energy", "eV")
        headers, columns = [], []
        styles = {"x": "-", "y": "--", "z": ":"}
        for key, title, axis, xs, ys in self._curves(
            quantity, self.combo_comp.currentData()
        ):
            if wavelength:
                pairs = [(postproc.NM_PER_EV / x, y) for x, y in zip(xs, ys) if x > 0]
                xs = [p[0] for p in pairs]
                ys = [p[1] for p in pairs]
            if not headers:
                headers.append(f"{x_name} ({unit})")
                columns.append(xs)
                shared = xs
            elif xs != shared:
                # Files of different lengths: each keeps its own energies in the CSV.
                headers.append(f"{x_name} for {title} ({unit})")
                columns.append(xs)
                shared = xs
            label = f"{title} {axis}".strip()
            ax.plot(
                xs,
                ys,
                color=self.COLOURS[key],
                linestyle=styles.get(axis, "-"),
                linewidth=1.2,
                label=label,
            )
            headers.append(label)
            columns.append(ys)
        if quantity == "eps":
            y_label, title = "ε", "Dielectric function"
        else:
            _curves, y_label, title = self.DERIVED[quantity]
        ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_xlabel(f"{x_name} ({unit})")
        ax.set_ylabel(y_label)
        ax.set_title(f"{title} (epsilon.x, independent particles)")
        ax.grid(True, linestyle="--", alpha=0.4)
        if headers:
            ax.legend(loc="best", fontsize=8)
            if wavelength and columns[0]:
                # 1/E stretches the last points over tens of micrometres.
                ax.set_xlim(0, min(max(columns[0]), 1000.0))
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# ph.x with fpol


class PolarizabilityDialog(PlotDialog):
    """The polarizability at the imaginary frequencies of a ph.x ``fpol`` run."""

    export_suffix = "_polarizability"

    COMPONENTS = (
        ("xx", 0, 0),
        ("yy", 1, 1),
        ("zz", 2, 2),
        ("xy", 0, 1),
        ("xz", 0, 2),
        ("yz", 1, 2),
    )

    def __init__(self, parent, path):
        super().__init__(parent, path, "Frequency-dependent polarizability (ph.x)")
        self.points = postproc.read_fpol(path)
        self.lbl_info.setText(
            f"{len(self.points)} imaginary frequencies iω; values as ph.x prints them."
        )
        self.combo_unit = self.combo(
            "Polarizability:", (("bohr³", "bohr"), ("Å³", "ang")), self.update_plot
        )
        self.combo_x = self.combo(
            "Frequency:", (("Ry", "ry"), ("eV", "ev")), self.update_plot
        )
        self.checks = {"avg": self.check("Average", True, self.update_plot)}
        for name, i, j in self.COMPONENTS:
            present = any(p["alpha"][i][j] for p in self.points)
            self.checks[name] = self.check(name, present, self.update_plot)
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.update_plot()

    def update_plot(self, *_args):
        ax = self.ax
        ax.clear()
        in_ev = self.combo_x.currentData() == "ev"
        angstrom = self.combo_unit.currentData() == "ang"
        scale = BOHR_TO_ANGSTROM**3 if angstrom else 1.0
        x_label = f"Imaginary frequency ({'eV' if in_ev else 'Ry'})"
        xs = [
            p["frequency"] * (postproc.EV_PER_RY if in_ev else 1.0) for p in self.points
        ]
        curves = [("avg", "Average", lambda a: (a[0][0] + a[1][1] + a[2][2]) / 3.0)]
        curves += [
            (name, name, lambda a, i=i, j=j: a[i][j]) for name, i, j in self.COMPONENTS
        ]
        headers, columns = [x_label], [xs]
        for n, (key, label, value) in enumerate(curves):
            if not self.checks[key].isChecked():
                continue
            ys = [value(p["alpha"]) * scale for p in self.points]
            ax.plot(xs, ys, "o-", color=COLOURS[n], linewidth=1.2, label=label)
            headers.append(label)
            columns.append(ys)
        ax.set_xlabel(x_label)
        ax.set_ylabel(f"α ({'Å³' if angstrom else 'bohr³'})")
        ax.set_title("Polarizability at imaginary frequencies (ph.x)")
        ax.grid(True, linestyle="--", alpha=0.4)
        if len(headers) > 1:
            ax.legend(loc="best", fontsize=8)
        self.table = (headers, columns) if len(headers) > 1 else ([], [])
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
    "modes": ModesDialog,
    "eps": EpsilonDialog,
    "fpol": PolarizabilityDialog,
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
            "(frequencies, DOS, modes), ph.x dyn files with dynmat.x output, "
            "ph.x output with fpol, epsilon.x, "
            "pp.x cube / XSF files and neb.x runs.",
        )
        return False
    try:
        dialog = WINDOWS[kind](hub, path)
    # Called from slots; a reader or the first drawing can raise any error.
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.error("Opening %s failed: %s", path, e, exc_info=True)
        QMessageBox.warning(
            hub, "Post-processing", f"Could not read {os.path.basename(path)}:\n{e}"
        )
        return False
    windows = getattr(hub, "postproc_windows", None)
    if windows is None:
        windows = hub.postproc_windows = []
    windows.append(dialog)
    # Freed once closed, with its figure and data, rather than kept by the hub.
    dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
    dialog.finished.connect(lambda *_a, d=dialog: forget_postproc_window(hub, d))
    dialog.destroyed.connect(lambda *_a, d=dialog: forget_postproc_window(hub, d))
    dialog.show()
    return True


def forget_postproc_window(hub, dialog):
    """Remove *dialog*, closed or deleted, from the hub's open post-processing windows."""
    windows = getattr(hub, "postproc_windows", None)
    if windows:
        windows[:] = [w for w in windows if w is not dialog]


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


# Registers the windows for pp.x grids and neb.x runs (after WINDOWS exists).
# pylint: disable=wrong-import-position,unused-import,cyclic-import
from . import extra_windows  # noqa: F401  # isort: skip

# pylint: enable=wrong-import-position,unused-import,cyclic-import
