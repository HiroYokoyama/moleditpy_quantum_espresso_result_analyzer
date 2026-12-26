# MoleditPy Quantum ESPRESSO Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158909.svg)](https://doi.org/10.5281/zenodo.25158909)
[![Tests](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/releases)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that reads Quantum ESPRESSO `pw.x` output (`.out`, `.log`, `.pwo`): one
window that loads the result and puts the structure and its cell in
MoleditPy's 3D view, and one window per kind of result.

This plugin is an independent project and is not affiliated with or endorsed by the
Quantum ESPRESSO developers. You need your own copy of Quantum ESPRESSO to produce
the files it reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick a phonon mode or a relaxation or MD step, and MoleditPy's 3D view follows:
modes as arrows and animation, steps as geometries inside the unit cell.

![Silicon's optical mode at X moving across a 2 x 2 x 2 supercell, with the phonon dispersion](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/modes_path.gif)

| MD playback | Relaxation playback |
|---|---|
| ![Molecular dynamics of liquid silicon, energy against step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/md.gif) | ![Silicon vc-relax, the cell following each step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/optimization.gif) |

**Main window**: the file, the run's status and the Quantum ESPRESSO
version, one button per result (enabled when the output holds it),
Post-processing for the files of the programs run after pw.x, and a
supercell control. Here a silicon vc-relax result is shown as a 3 x 3 x 3
supercell.

![MoleditPy with the analyzer open on a silicon vc-relax run, shown as a 3 x 3 x 3 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/main.png)

| SCF trace | Bands |
|---|---|
| ![Total energy per SCF iteration for bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/scf.png) | ![Silicon band structure along L-Γ-X-W, one dot per computed k point, with the valence band maximum and conduction band minimum marked](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/bands.png) |

| DOS | Forces |
|---|---|
| ![Spin-polarized DOS of bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/dos.png) | ![Forces on each atom of a water relax, in Ry/Bohr](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/forces.png) |

| Optimization / MD | Cell changes |
|---|---|
| ![Energy against step for a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/optimization.png) | ![Cell lengths, angles and volume against step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/cell.png) |

**Properties**: summary, energy terms, k points and timing.

![Energy terms of a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/properties.png)

**Post-processing**: the files projwfc.x, dos.x, bands.x, matdyn.x, ph.x /
dynmat.x and epsilon.x write.

| Projected DOS (projwfc.x) | Fat bands (projwfc.x) |
|---|---|
| ![Spin-resolved PDOS of bcc iron by element and orbital](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/pdos.png) | ![Silicon bands with markers sized by the s, p and d projections](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/fatbands.png) |

| Phonons (matdyn.x) | Gamma-point modes, IR and Raman (ph.x, dynmat.x) |
|---|---|
| ![Silicon phonon dispersion along Γ-X-W-L-Γ with the phonon DOS](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/phonons.png) | ![3C-SiC modes with IR and Raman activities, the optical mode drawn with arrows](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/modes.png) |

**Modes along the q path (matdyn.x `flvec`)**: click a branch to pick a mode;
the 3D view shows it across a supercell with arrows, or moving.

![Silicon's optical mode at X on a 2 x 2 x 1 supercell, neighbouring cells in opposite phase](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/modes_path.png)

| Band symmetry (bands.x) | Dielectric function (epsilon.x) |
|---|---|
| ![Silicon bands with the representation of each level at Γ](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/bandsx.png) | ![Real and imaginary dielectric function of silicon](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/epsilon.png) |

| DOS (dos.x) |
|---|
| ![Silicon DOS and integrated DOS from dos.x](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/dosx.png) |

All taken from the runs in `tests/sample_outputs`.

## Features

- **Opening files**: File > Open, dropping a file on MoleditPy or on the
  analyzer window, or Extensions > Quantum ESPRESSO Result Analyzer. Other
  programs' `.out` and `.log` files are passed on to their own analyzers.
  Large files load in the background and can be cancelled.
- **Status**: finished, SCF not converged, geometry not converged, stopped at
  `max_seconds` or by the exit file, the error pw.x stopped with, or still
  running; with the file's modification time and the Quantum ESPRESSO
  version.
- **Properties**: calculation type, energies and energy terms, BFGS steps,
  k points, the Fermi energy or highest occupied level, timing, and the space
  group (with the optional spglib; left out for a molecule in a box).
- **Structure and cell**: the final structure goes into the 3D view with its
  unit cell drawn as a box. The cell is also stored on the molecule (File >
  Attach Unit Cell), so the Quantum ESPRESSO Input Generator and other plugins
  that read the cell can take it up.
- **Supercell**: the final structure repeated a x b x c times (up to 10 along
  each axis), inside the box of the original cell (the Box button switches
  to one box around the whole supercell); 1x1x1, 2x2x2 and 3x3x3 are
  shortcuts, and 1x1x1 goes back to the cell.
- **SCF trace**: total energy, estimated accuracy and magnetization per
  iteration, for every SCF of the run.
- **Band gap**: the gap, direct or indirect, with the band and k point of the
  valence band maximum and conduction band minimum (per spin when the run is
  spin polarized; a gap between the two spin channels is a spin-flip gap,
  shown with the smallest same-spin direct gap), in Properties and above the
  Bands plot, where the two edges are marked. Which bands are occupied comes from the Fermi energy, else from
  the number of electrons (a `bands` run prints no Fermi energy), else from
  the highest occupied level; a band crossing the Fermi energy makes the run a
  metal. The gap is taken over the k points computed, which may miss the true
  edges.
- **Bands and DOS**: eigenvalues along the k path, and a broadened DOS, spin
  resolved when the run is spin polarized. The path's corners can be marked
  with lines and labelled by name or by coordinates. pw.x prints no names, so
  they come from the input beside the output (the file pw.x names in
  "Reading input from", or the output's own name with `.in`; `K_POINTS`
  comments such as `0.5 0.5 0.5 10 ! L`), else from the standard names of
  the cubic lattices (ibrav 1-3); Γ is recognised in any lattice. For a
  `bands` run, the effective masses at the VBM and CBM come from the band
  curvature on each side of the edge (bracketed where the path is too coarse
  or the band is not parabolic).
- **Forces**: forces per atom in Ry/Bohr as pw.x prints them, and a
  convergence graph of the force, energy and cell-gradient criteria.
- **Optimization / MD**: energy against step for `relax`, `vc-relax` and `md`,
  with playback in the 3D view (the cell box follows each step) and GIF
  export, a Cell tab
  with lengths, angles and volume for `vc-relax`, and for `md` and `vc-md` an
  MD tab: temperature, kinetic, potential and conserved energy against time,
  the mean temperature and the drift of the conserved energy per ps. MD runs
  also get an RDF / MSD tab: g(r) of any pair of species with the
  coordination number, and the mean squared displacement per species with a
  diffusion coefficient from its slope.
- **Post-processing**: the Post-processing button lists the files of the
  programs run after pw.x that sit beside the output, and opens any other by
  Browse or by dropping it on the analyzer window:
  - projwfc.x: projected DOS by element, atom and orbital (spin down below
    the axis), and fat bands from its output, with the Löwdin charges;
  - dos.x: DOS and integrated DOS;
  - bands.x: band structure with each level's representation at the path's
    corners (`lsym = .true.`);
  - matdyn.x: phonon dispersion, named along the path from the `!` comments
    of its `q_in_band_form` input, with the phonon DOS beside it, in cm⁻¹,
    THz or meV;
  - ph.x / dynmat.x at Γ: frequencies, IR and Raman activities and a
    broadened spectrum;
  - matdyn.x `flvec` or `fleig` (modes at every q of the path): the
    dispersion, where a click picks the q point and branch;
  - for either, the selected mode in the 3D view, with an arrow on each atom
    or moving, on a supercell where each cell moves with its phase
    exp(iq·R), and saved as a GIF;
  - epsilon.x: real and imaginary dielectric function, EELS;
  - pp.x cube or XSF grids: the planar average along any cell vector, the
    integral in electrons, and for the potential (`plot_num = 11`) the
    vacuum levels of a slab and the work function; charge differences
    (whole system minus its parts) and cube export;
  - neb.x: the energy of each image along the reaction coordinate, joined
    by straight lines (nothing between the images is computed), the barrier
    from the highest image, and each image in the 3D view.

  E_F comes from the same run, matched by the `prefix` in the inputs beside
  the files (dos.x first, then the pw.x output).
- **Export**: CSV from the tables and graphs, PNG graphs, and GIF of the steps.
  File > Export Structure saves the final structure with its cell as CIF (P1)
  or POSCAR, and Save Frame in the Optimization / MD window saves the step
  shown. A POSCAR keeps the atoms that `if_pos` fixes as Selective dynamics.

There is no molecular orbital window. pw.x output holds no orbital
coefficients (the basis is plane waves), so orbitals have to be made with
`pp.x` as cube files.

## Command line

The plugin also runs without opening a window, through MoleditPy:

```bash
moleditpy -r quantum_espresso_result_analyzer parse si_scf.out
moleditpy -r quantum_espresso_result_analyzer parse si_scf.out --json -s final_energy_ry -s lattice
moleditpy -r quantum_espresso_result_analyzer xyz si_vcrelax.out --all -o trajectory.xyz
```

## Installation

1. Ensure MoleditPy 5 is installed.
2. Download the plugin from the
   [MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Quantum+ESPRESSO+Result+Analyzer)
   and run `moleditpy --install-plugin quantum_espresso_result_analyzer_<version>.zip`,
   or install it with MoleditPy's Plugin Installer.
3. Restart MoleditPy: **Quantum ESPRESSO Result Analyzer** appears under
   Extensions.

No other plugin is needed.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, matplotlib, Pillow, PySide6, rdkit (all provided by MoleditPy)

## Development

The cell box and the supercell come from
[moleditpy-periodic-shared](https://github.com/HiroYokoyama/moleditpy-periodic-shared),
pinned as the `_periodic_shared` submodule and copied into the package before
testing or packaging:

```bash
git submodule update --init
python scripts/materialize_shared.py
python run_tests.py
```

The sample outputs in `tests/sample_outputs/` (and `postproc/` and
`postproc_jump/` for the post-processing programs) are textbook systems
computed with Quantum ESPRESSO 7.4.1 (their inputs are beside them, except
for `si_vcrelax_damp_nstep.out`, a damped vc-relax from a = 10.30 bohr
stopped at nstep) and cleaned with
`tools/sanitize_qe_output.py`. The design is in [docs/DESIGN.md](docs/DESIGN.md).

## Other result analyzers

- [ORCA Result Analyzer](../../../moleditpy_orca_result_analyzer_plugin/): ORCA output
- [Gaussian Result Analyzer](../../../moleditpy_gaussian_result_analyzer/): Gaussian output and formatted checkpoints
- [GAMESS Result Analyzer](../../../moleditpy_gamess_result_analyzer/): GAMESS (US) output
- [Molden Analyzer](../../../moleditpy_molden_analyzer/): Molden files from ORCA, Psi4, PySCF, Molpro, xtb and others
- [VASP Result Analyzer](../../../moleditpy_vasp_result_analyzer/): `vasprun.xml`

## License & Disclaimer

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).

Provided *as is* without warranty of any kind, and the author assumes no
responsibility or liability for the results. Users are responsible for
checking and validating the results before using them, especially in
publications. If you find a bug, please
[open an issue](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/issues).
