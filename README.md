# Quantum ESPRESSO Result Analyzer for MoleditPy

[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/tags)

**Under development.** A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that reads Quantum ESPRESSO `pw.x` output (`.out`, `.log`, `.pwo`) and
shows it the way the Gaussian, GAMESS and ORCA result analyzers do: one window
that loads the result and puts the structure and its cell in MoleditPy's 3D
view, and one window per kind of result.

## Screenshots

**Main window**: the run's status, energy and Fermi level, one button per
result (enabled when the output holds it), and a supercell control. Here a
silicon vc-relax result is shown as a 3 x 3 x 3 supercell.

![MoleditPy with the analyzer open on a silicon vc-relax run, shown as a 3 x 3 x 3 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/main.png)

| SCF trace | Bands |
|---|---|
| ![Total energy per SCF iteration for bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/scf.png) | ![Silicon band structure along L-Γ-X-W, one dot per computed k point](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/bands.png) |

| DOS | Forces |
|---|---|
| ![Spin-polarized DOS of bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/dos.png) | ![Forces on each atom of a water relax, in Ry/Bohr](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/forces.png) |

| Optimization / MD | Cell changes |
|---|---|
| ![Energy against step for a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/optimization.png) | ![Cell lengths, angles and volume against step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/cell.png) |

**Properties**: summary, energy terms, k points and timing.

![Energy terms of a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/main/img/properties.png)

All taken in MoleditPy 5.4 from the runs in `tests/sample_outputs`.

## Features

- **Opening files**: File > Open, dropping a file on MoleditPy or on the
  analyzer window, or Extensions > Quantum ESPRESSO Result Analyzer. Other
  programs' `.out` and `.log` files are passed on to their own analyzers.
- **Status**: finished, SCF not converged, or the error pw.x stopped with; the
  calculation type, final energy, Fermi energy or highest occupied level, and
  the Quantum ESPRESSO version.
- **Structure and cell**: the final structure goes into the 3D view with its
  unit cell drawn as a box. The cell is also stored on the molecule (File >
  Attach Unit Cell), so the Quantum ESPRESSO Input Generator and other plugins
  that read the cell can take it up.
- **Supercell**: the final structure repeated a x b x c times (up to 10 along
  each axis), with the larger box; Reset goes back to the cell.
- **SCF trace**: total energy, estimated accuracy and magnetization per
  iteration, for every SCF of the run.
- **Bands and DOS**: eigenvalues along the k path, and a broadened DOS, spin
  resolved when the run is spin polarized. The path's corners can be marked
  with lines and labelled by name or by coordinates. pw.x prints no names, so
  they come from the input beside the output (the file pw.x names in
  "Reading input from", or the output's own name with `.in`; `K_POINTS`
  comments such as `0.5 0.5 0.5 10 ! L`), else from the standard names of the cubic lattices
  (ibrav 1-3); Γ is recognised in any lattice.
- **Forces**: forces per atom in Ry/Bohr as pw.x prints them, and a
  convergence graph of the force, energy and cell-gradient criteria.
- **Optimization / MD**: energy against step for `relax`, `vc-relax` and `md`,
  with playback in the 3D view (the cell box follows each step), and a Cell tab
  with lengths, angles and volume for `vc-relax`.
- **Export**: CSV from the tables and graphs, PNG graphs, and GIF of the steps.

There is no molecular orbital window. pw.x output holds no orbital
coefficients (the basis is plane waves), so orbitals have to be made with
`pp.x` as cube files.

## Installation

Install it from MoleditPy's plugin installer, or download
`quantum_espresso_result_analyzer_<version>.zip` from the
[releases](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/releases)
and run `moleditpy --install-plugin quantum_espresso_result_analyzer_<version>.zip`.

Requires MoleditPy 5. No other plugin is needed.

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

The sample outputs in `tests/sample_outputs/` are textbook systems computed
with `pw.x` 7.4.1 (their inputs are beside them) and cleaned with
`tools/sanitize_qe_output.py`. The design is in [docs/DESIGN.md](docs/DESIGN.md).

## License

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).
