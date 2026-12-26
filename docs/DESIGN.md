# Quantum ESPRESSO Result Analyzer: design

A MoleditPy plugin that reads Quantum ESPRESSO output and shows it the way the
Gaussian, GAMESS and ORCA result analyzers show theirs: one hub window that
loads the result, puts the structure in the main 3D view, and opens one window
per kind of result.

Status: released (first in 1.0.0; see CHANGELOG.md for later additions).
Reads every result a pw.x output holds: status,
structure and cell, optimization and MD steps, forces, stress, cell changes,
SCF trace (with magnetization), eigenvalues and DOS, energy terms, run
settings, k points, symmetry and timing, plus post-processing outputs
(projwfc.x, dos.x, bands.x, matdyn.x, ph.x / dynmat.x, epsilon.x) and a
headless CLI (`moleditpy -r quantum_espresso_result_analyzer`).

## Principles

- **Same shape as the Gaussian Result Analyzer.** The file reading, the hub,
  the parser split into mixins over one `data` dict, the settings file and the
  test harness all follow `moleditpy_gaussian_result_analyzer`. A user of one
  analyzer finds the same buttons, shortcuts and behaviour here.
- **Features follow the program.** A control exists only for something
  Quantum ESPRESSO prints. Plane waves have no atom-centred orbitals, so there
  is no MO, NMR, TD-DFT or charge window from pw.x output.
- **Show everything, hide nothing.** Lessons from the other analyzers carry
  over: every vibrational mode is listed (no threshold hides near-zero acoustic
  modes), every imaginary mode is counted, and mode numbers are the program's.
- **Periodic structures stay periodic.** The final cell is stored on the loaded
  molecule as the suite-wide `moleditpy_cell` record (the same record the
  Gaussian analyzer writes for PBC jobs, and the one the Quantum ESPRESSO
  Input Generator and the other periodic plugins read), so a result can be
  taken straight into the next input. The cell is drawn as a box in the main
  3D view with the shared periodic cell preview (`_periodic_shared`, the box
  the CIF Viewer and the Quantum ESPRESSO Input Generator draw), so no other
  plugin is needed to see it.

## Reading files (as the Gaussian analyzer does)

| Step | Gaussian analyzer | This plugin |
|---|---|---|
| Openers | `.log`, `.out` (and `.fchk`), priority 110 | `.out`, `.log`, `.pwo`, priority 110 |
| Recognising a file | header in the first 4096 characters | `Program PWSCF v.` in the first 64 KB: MPI can print a hundred lines of warnings before the banner |
| Someone else's file | opener returns `False` (MoleditPy >= 5.2), raises on an older host | the same |
| Drop on the main window | drop handler, same check | the same |
| Extensions menu | opens an empty analyzer | the same |
| Encodings | UTF-16 only with a BOM, then utf-8, cp1252, latin-1 | the same |
| Large files | modal progress dialog with Cancel, parse in steps | the same |
| Hub window | Select File (Shift: directory), Select from Directory, Reload, Open Output, Attach Unit Cell, drop a file or a folder | the same |
| Paired file | `.fchk` beside the log, checked before use | later: the XML `outdir/prefix.xml`, checked the same way |

Every other analyzer that registers `.out` or `.log` (Gaussian, GAMESS) declines
files that are not its own, so the order between them does not matter. The
ORCA analyzer registers `.out` at priority 100 without a check; registering at
110 keeps Quantum ESPRESSO output away from it.

## Parser

`QEParser` mirrors `GaussianParser`: `load_from_memory(text, filename,
progress)`, `parse_all(progress)` over a list of named steps, and
`ParseCancelled` raised from the progress callback. Steps live in mixins by
topic and fill one `data` dict that every window reads.

Planned `data` keys for pw.x (first version):

| Key | Content |
|---|---|
| `program`, `version` | `PWSCF`, the version string |
| `termination_status` | `Terminated normally` on `JOB DONE.`; `SCF not converged` when pw.x stopped on `convergence NOT achieved` (it still prints `JOB DONE.`); `Error termination (routine: message)`; `Running` otherwise |
| `calculation` | scf, nscf, bands, relax, vc-relax, md, vc-md |
| `settings` | [label, value] rows from the run summary: cutoffs, electrons, k points and smearing, functional, mixing |
| `atoms`, `coords` | final structure, Angstrom |
| `lattice` | final cell, 3x3, Angstrom (from `alat` units, `bohr`, `angstrom` or `crystal`) |
| `scf_traces` | estimated scf accuracy per iteration, per ionic step |
| `scan_steps` | one per converged SCF (`!` line): the structure and cell it ran on, `energy` (Eh) and `energy_ry`, `forces_ry`, `gradients`, pressure and stress, BFGS errors as `convergence`, MD time, temperature and conserved energy |
| `gradients`, `forces_ry` | last step: minus the force and the force, both in Ry/Bohr as printed |
| `pressure_kbar`, `stress_kbar` | last stress tensor and pressure |
| `energy_components` | the terms after the last `!` line, in Ry |
| `total_magnetization`, `absolute_magnetization`, `site_moments` | spin-polarized runs |
| `bands` | k points (2pi/alat) and eigenvalues (eV) of the last listing, per spin channel |
| `kpoint_list` | the k points with their weights `wk` (sum 2 without spin, 1 per channel with spin) |
| `symmetry`, `timing` | the symmetry line pw.x prints; the timing report rows (routine, caller, CPU, wall, calls) |
| energies | `final_energy_ry`, `optimized_energy_ry` (Final energy or enthalpy), Fermi energy or HOMO/LUMO |

Units are converted once, in the parser, and the original unit is kept in the
key name where a window shows both.

## Windows

pw.x output: six result buttons, and Post-processing (below). The Optimization / MD and Forces windows
are the Gaussian analyzer's, copied; the parser hands them Gaussian-shaped
data, with forces kept in pw.x's Ry/Bohr.

- **Hub**: file, status, version, calculation type, buttons enabled by what was
  found, in the order pw.x prints the results (SCF, eigenvalues, forces, the
  step), as the Gaussian analyzer orders its own. A supercell row repeats the
  final structure a x b x c times with the shared `make_supercell`; Reset goes
  back to the cell.
- **Optimization / MD**: energy per step, the structure played in the 3D view
  with its cell attached to every frame and drawn as a box that follows the
  cell as it changes (vc-relax, vc-md). For vc-relax and vc-md a
  Cell tab beside the energy plot lists a, b, c, the angles, volume and
  pressure per step, with a plot.
- **Forces**: forces per atom in Ry/Bohr, as pw.x prints them (arrows in the
  3D view), for every step, and the convergence graph of the BFGS energy
  error (Ry), gradient error (Ry/Bohr) and cell gradient error (kbar). pw.x prints no
  thresholds, so values are shown without a met/not-met mark.
- **SCF Trace**: total energy, estimated scf accuracy, or total and absolute
  magnetization (spin-polarized runs) per iteration.
- **Bands**: eigenvalues per k point; a band structure along the path for a
  `bands` run, spin channels in two colours, zero at the Fermi level or HOMO.
  The path's corners (changes of direction) get lines and labels, each
  switchable: names from the input's `K_POINTS` comments, else the standard
  cubic names (ibrav 1-3, matched up to the point group and a reciprocal
  lattice vector), else the coordinates (`klabels.py`).
- **DOS**: Gaussian-broadened DOS from the eigenvalues and k-point
  weights of an scf or nscf run, spin down below the axis; an estimate from
  that grid, not dos.x. Off for a `bands` run (its weights are not a grid).
  pw.x prints "Band Structure Calculation" for both nscf and bands; only nscf
  reports the Fermi level or highest occupied level after it.
- **Properties**: tabs for the summary (run settings, symmetry, final
  energies, pressure and stress tensor, magnetization and site moments, wall
  time), the energy terms (one-electron, Hartree, xc, Ewald, smearing and the
  others pw.x lists, in Ry and eV), the k-point list with weights, and the
  timing report.

### Post-processing (`postproc.py`, `postproc_windows.py`)

The programs run after pw.x write their own files. `postproc.py` reads them
with no Qt and no numpy; `detect_kind` tells them apart by name and first
lines, and `find_files` lists one entry per run (a PDOS run is many files,
listed by its `pdos_tot`; an epsilon.x run by its `epsr_` file).

| Kind | Program and file | Window |
|---|---|---|
| `pdos` | projwfc.x `prefix.pdos_tot` + `pdos_atm#` files | PDOS grouped by element, atom, l |
| `projwfc` | projwfc.x standard output | fat bands, Lowdin charges |
| `dos` | dos.x `fildos` | DOS + integrated DOS |
| `filband` | bands.x `filband`, `.rap`, standard output | bands with representations |
| `freq` / `phdos` | matdyn.x `flfrq`, `fldos` | dispersion + phonon DOS |
| `dyn` | ph.x `fildyn`, dynmat.x output | Gamma modes, IR / Raman, 3D |
| `modes` | matdyn.x `flvec` or `fleig` (+ `flfrc` for the structure) | modes along the path, 3D |
| `eps` | epsilon.x `epsr_`/`epsi_`/`eels_`/`ieps_` | dielectric function |

- A file's Fermi level comes from its own run: `prefix_for` finds the pw.x
  prefix in the program's input beside it (same stem, or the input naming the
  file), and `fermi_for` reads it from that prefix's dos.x file, else its
  pw.x output (nscf, then scf, then a relaxation). A file never borrows another run's level.
- Path labels reuse `klabels.py`: matdyn's `q_in_band_form` comments, the
  cubic names from the force-constant file's ibrav, or from the pw.x output
  of the file's own prefix. The hub's run counts only when the file names no
  prefix and both are in one folder.
- Modes: ph.x's dyn file and matdyn's `flvec` hold displacements (already
  divided by sqrt(mass), the pattern normalized), not eigenvectors; the
  SiC optical mode's C/Si ratio equals the mass ratio. In 3D a cell at R moves
  by Re(u exp(i(2 pi q.R/alat + phase))), so q != 0 shows its wave across a
  supercell; arrows are that at phase 0. dynmat.x's table (acoustic sum rule applied) is preferred to
  the raw ph.x frequencies. Imaginary modes are negative numbers; every mode
  is listed with Quantum ESPRESSO's numbers.

## Sample outputs and privacy

Tests use only outputs of textbook systems (Si, Au, bcc Fe, 3C-SiC, an N2 and
a water molecule in a box) computed for this repository. Quantum ESPRESSO prints the
pseudopotential directory, the working directory, the host and the user in its
output, so every sample goes through `tools/sanitize_qe_output.py` before it is
committed, and a test checks that no sample contains a path, host or user name.

## Testing

As in the Gaussian analyzer: `python run_tests.py` (plugin autoload off),
dialogs through `tests/gui_harness.py`, the API checker against MoleditPy, and
pylint as a ratchet. A real-Qt window test opens every window on every sample
once the windows exist.
