"""Windows for pp.x volumetric files (cube, XSF) and neb.x runs.

They open from the Post-processing window like the other programs' files,
or when such a file is dropped on the analyzer.
"""

import logging
import os

from PySide6.QtWidgets import (
    QFileDialog,
    QHBoxLayout,
    QMessageBox,
    QPushButton,
    QSpinBox,
)

from . import neb, postproc, postproc_windows, volumetric
from .postproc_windows import PlotDialog, guarded, hub_data
from .tables import _make_table
from .utils import get_default_export_path, notify

logger = logging.getLogger(__name__)

#: A vacuum potential that varies more than this (eV) is not a plateau.
FLAT_EV = 0.05

AXES = (("a (planes of b, c)", 0), ("b (planes of c, a)", 1), ("c (planes of a, b)", 2))

KINDS = (
    ("Charge density (e/bohr³ in the file)", volumetric.CHARGE),
    ("Potential (Ry in the file)", volumetric.POTENTIAL),
    ("ELF (dimensionless)", volumetric.ELF),
    ("Other (as written)", volumetric.OTHER),
)


# --------------------------------------------------------------------------
# Volumetric data


def run_fermi(vol, hub):
    """(E_F in eV, the pw.x output it is from) of the run a grid belongs to, or (None, None).

    Found by the prefix and outdir of the pp.x input; with neither, the hub's
    pw.x output when it is in the same folder.
    """
    directory = os.path.dirname(vol["path"])
    if vol.get("prefix"):
        level, source = postproc.fermi_for(directory, vol["prefix"], vol.get("outdir"))
        if level is not None:
            return level, source
        return None, None
    hub_path = getattr(hub, "file_path", "") or ""
    if hub_path and os.path.dirname(hub_path) == directory:
        level = hub_data(hub).get("fermi_energy_ev")
        if level is not None:
            return level, hub_path
    return None, None


def _unconverged(source):
    """Whether the pw.x output *source* says an SCF did not converge."""
    try:
        with open(source, encoding="utf-8", errors="replace") as f:
            return "convergence NOT achieved" in f.read()
    except OSError:
        return False


def potential_lines(vol, levels, fermi, source):
    """The vacuum level and work function of a potential, with what makes them doubtful."""
    out = []
    step = abs(levels["upper"] - levels["lower"]) > FLAT_EV
    if step:
        out.append(
            f"Vacuum level {levels['upper']:.3f} eV above the slab, "
            f"{levels['lower']:.3f} eV below (a dipole step between them)"
        )
    else:
        out.append(f"Vacuum level {levels['upper']:.3f} eV")
    if fermi is not None:
        if step:
            out.append(
                f"work function {levels['upper'] - fermi:.3f} eV (upper side), "
                f"{levels['lower'] - fermi:.3f} eV (lower side), "
                f"E_F {fermi:.4f} eV from {os.path.basename(source)}"
            )
        else:
            out.append(
                f"work function {levels['upper'] - fermi:.3f} eV "
                f"(E_F {fermi:.4f} eV from {os.path.basename(source)})"
            )
    else:
        out.append("no Fermi energy of this run found, so no work function")
    if vol.get("plot_num") in (2, 12):
        out.append(
            "WARNING: this plot_num is not the electrostatic potential; "
            "use plot_num = 11 (V_bare + V_H) for the work function"
        )
    elif vol.get("plot_num") == 1:
        out.append(
            "note: plot_num 1 includes V_xc; plot_num 11 (V_bare + V_H) is "
            "the usual choice for the work function"
        )
    if levels["flat"] > FLAT_EV:
        out.append(
            f"WARNING: the potential is not flat in the vacuum (it varies by "
            f"{levels['flat']:.2f} eV): widen the vacuum, or check the run"
        )
    if source and _unconverged(source):
        out.append(
            "WARNING: an SCF of this run did not converge; the potential is not final"
        )
    return out


class VolumetricDialog(PlotDialog):  # pylint: disable=too-many-instance-attributes
    """Planar average of a pp.x grid, its integral, and the work function of a potential."""

    export_suffix = "_planar"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Volumetric data (pp.x)")
        self.original = volumetric.read(path)
        self.vol = self.original
        self.parts = []
        self.combo_kind = self.combo("Quantity:", KINDS, self.change_kind)
        self.combo_kind.blockSignals(True)
        self.combo_kind.setCurrentIndex(
            [k for _t, k in KINDS].index(self.original["kind"])
        )
        self.combo_kind.blockSignals(False)
        self.combo_kind.setToolTip(
            "From plot_num of the pp.x input or output beside the file; "
            "choose here when there is none"
        )
        self.combo_axis = self.combo(
            "Average over planes along:", AXES, self.update_plot
        )
        self.combo_axis.blockSignals(True)
        self.combo_axis.setCurrentIndex(2)
        self.combo_axis.blockSignals(False)
        self.controls.addStretch()
        row = QHBoxLayout()
        self.btn_difference = QPushButton("Difference...")
        self.btn_difference.setToolTip(
            "This grid (the whole system) minus the grids of its parts, chosen "
            "next: the charge moved by bonding. Cell and grid must be the same."
        )
        self.btn_difference.clicked.connect(
            guarded(self, self.make_difference, "The difference")
        )
        row.addWidget(self.btn_difference)
        self.btn_cube = QPushButton("Export cube...")
        self.btn_cube.setToolTip("Bohr, and pp.x's units: e/bohr³ or Ry")
        self.btn_cube.clicked.connect(
            guarded(self, self.export_cube, "Exporting the cube file")
        )
        row.addWidget(self.btn_cube)
        row.addStretch()
        self.layout_main.insertLayout(1, row)
        self.update_plot()

    def change_kind(self, *_args):
        """Read the grid as the quantity chosen."""
        kind = self.combo_kind.currentData()
        self.vol = volumetric.with_kind(self.vol, kind)
        self.update_plot()

    def update_plot(self, *_args):
        """Draw the planar average along the chosen axis."""
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        axis = self.combo_axis.currentData()
        axis = 2 if axis is None else axis
        positions, values = volumetric.planar_average(self.vol, axis)
        unit = self.vol["unit"]
        ax.plot(positions, values, color="#1f4e9c", label=os.path.basename(self.path))
        z, _height = volumetric.atom_heights(self.vol["structure"], axis)
        for atom_z in z:
            ax.axvline(atom_z, color="#999999", linewidth=0.6, linestyle=":")
        ax.set_xlabel("Position along the plane normal (Å)")
        ax.set_ylabel(f"Planar average ({unit})" if unit else "Planar average")
        ax.grid(True, linestyle="--", alpha=0.4)
        lines = [f"{label}: {value}" for label, value in volumetric.summary(self.vol)]
        if self.vol["kind"] == volumetric.POTENTIAL:
            levels = volumetric.vacuum_levels(self.vol, axis)
            if levels is None:
                lines.append(
                    f"No vacuum of {volumetric.MIN_VACUUM:.0f} Å or more along this axis"
                )
            else:
                for side in ("upper", "lower"):
                    ax.axhline(
                        levels[side], color="#c0392b", linewidth=0.8, linestyle="--"
                    )
                fermi, source = run_fermi(self.vol, self.hub)
                lines.extend(potential_lines(self.vol, levels, fermi, source))
        self.lbl_info.setText("; ".join(lines))
        self.table = (
            ["position (Angstrom)", f"planar average ({unit or 'as written'})"],
            [[float(p) for p in positions], [float(v) for v in values]],
        )
        self.figure.tight_layout()
        self.canvas.draw()

    def make_difference(self, *_args):
        """Subtract the grids of the parts, chosen in a file dialog, from this one."""
        paths, _ = QFileDialog.getOpenFileNames(
            self,
            "Grids of the parts (same cell and grid)",
            os.path.dirname(self.path),
            "Volumetric files (*.cube *.cub *.xsf);;All Files (*)",
        )
        if not paths:
            return
        parts = []
        for p in paths:
            part = volumetric.read(p)
            if part["plot_num"] is None:  # nothing beside it says: as this one
                part = volumetric.with_kind(part, self.vol["kind"])
            parts.append(part)
        # Raises when a part holds another quantity (its own plot_num).
        self.vol = volumetric.difference(self.vol, *parts)
        # A second click subtracts more parts: the title lists them all.
        self.parts.extend(os.path.basename(p) for p in paths)
        names = " - ".join(self.parts)
        self.setWindowTitle(
            f"Volumetric data (pp.x) - {os.path.basename(self.path)} - {names}"
        )
        self.combo_kind.setEnabled(False)
        self.update_plot()

    def export_cube(self, *_args):
        """Save the shown grid as a Gaussian cube file."""
        default = get_default_export_path(
            self.path, suffix="_export", extension=".cube"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export cube", default, "Gaussian cube (*.cube)"
        )
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(volumetric.to_cube_text(self.vol))
            notify(self.hub, f"Saved {path}")
        except OSError as e:
            logger.error("Writing %s failed: %s", path, e)
            QMessageBox.critical(self, "Export Error", str(e))


# --------------------------------------------------------------------------
# NEB


class NEBDialog(PlotDialog):
    """Energy along the band of images, the barriers, and each image in the 3D view."""

    export_suffix = "_neb"

    def __init__(self, parent, path):
        super().__init__(parent, path, "Nudged elastic band (neb.x)")
        self.neb = neb.read_neb(path)
        if not self.neb or not self.neb["images"]:
            raise ValueError("no images found in the neb.x files")
        self.spin = QSpinBox()
        self.spin.setRange(1, len(self.neb["images"]))
        self.spin.setToolTip("Show this image in the 3D view")
        self.add_control("Image:", self.spin)
        btn_show = QPushButton("Show in 3D")
        btn_show.clicked.connect(guarded(self, self.show_image, "Showing the image"))
        self.add_control(None, btn_show)
        self.controls.addStretch()
        self.image_table = _make_table(
            [
                "Image",
                "Coordinate (Å)",
                "E - E(1) (eV)",
                "Error (eV/Å)",
                "Frozen",
            ],
            image_rows(self.neb),
        )
        self.image_table.setMaximumHeight(200)
        self.layout_main.insertWidget(3, self.image_table)
        self.update_plot()

    def update_plot(self, *_args):
        """Draw the energies of the images, joined by straight lines."""
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        images = [i for i in self.neb["images"] if i["relative_ev"] is not None]
        xs = [i["coordinate"] for i in images]
        ys = [i["relative_ev"] for i in images]
        # Only the images are computed: straight lines between them, no curve.
        ax.plot(xs, ys, "-", color="#1f4e9c", linewidth=1)
        ax.plot(xs, ys, "o", color="#c0392b")
        for image in images:
            ax.annotate(
                str(image["index"]),
                (image["coordinate"], image["relative_ev"]),
                textcoords="offset points",
                xytext=(0, 6),
                ha="center",
                fontsize=8,
            )
        ax.set_xlabel("Reaction coordinate (Å)")
        ax.set_ylabel("E - E(image 1) (eV)")
        ax.grid(True, linestyle="--", alpha=0.4)
        self.lbl_info.setText(barrier_text(self.neb))
        self.table = (
            ["image", "coordinate (Angstrom)", "E - E(1) (eV)", "E (eV)"],
            [
                [i["index"] for i in images],
                xs,
                ys,
                [i["energy_ev"] for i in images],
            ],
        )
        self.figure.tight_layout()
        self.canvas.draw()

    def show_image(self, *_args):
        """Draw the chosen image in the 3D view."""
        image = self.neb["images"][self.spin.value() - 1]
        if not image.get("coords"):
            notify(self.hub, f"Image {image['index']} has no positions")
            return
        drawer = getattr(self.hub, "load_structure_3d", None)
        if drawer is not None:
            drawer(
                structure=(
                    self.neb["atoms"],
                    image["coords"],
                    self.neb.get("lattice") or [],
                )
            )


def image_rows(neb_result):
    """[index, coordinate, relative energy, error, frozen] per image."""
    rows = []
    for image in neb_result["images"]:
        rel = image["relative_ev"]
        error = image.get("error_ev_a")
        frozen = image.get("frozen")
        rows.append(
            [
                str(image["index"])
                + (
                    " (climbing)"
                    if image["index"] == neb_result.get("climbing")
                    else ""
                ),
                f"{image['coordinate']:.4f}",
                "" if rel is None else f"{rel:.6f}",
                "" if error is None else f"{error:.4f}",
                "" if frozen is None else ("yes" if frozen else "no"),
            ]
        )
    return rows


def barrier_text(neb_result):
    """One line: forward and reverse barriers (from the images) and the reaction energy."""
    if neb_result.get("forward_ev") is None:
        return "No energies to give a barrier."
    text = (
        f"Forward barrier {neb_result['forward_ev']:.4f} eV "
        f"(image {neb_result['top_image']})"
    )
    if neb_result.get("reverse_ev") is not None:
        text += (
            f", reverse {neb_result['reverse_ev']:.4f} eV, "
            f"reaction energy {neb_result['reaction_ev']:.4f} eV"
        )
    text += ". From the computed images only"
    if neb_result.get("climbing") is not None:
        text += f"; image {neb_result['climbing']} climbs to the saddle point"
    if neb_result.get("converged") is False:
        text += ". WARNING: neb.x did not converge (it reached nstep_path)"
    elif neb_result.get("converged") is None:
        if neb_result.get("output"):
            text += ". The neb.x output does not say it converged (still running?)"
        else:
            text += ". No neb.x output beside the files: convergence unknown"
    return text


WINDOWS = {
    "volumetric": VolumetricDialog,
    "neb": NEBDialog,
}

postproc_windows.WINDOWS.update(WINDOWS)
