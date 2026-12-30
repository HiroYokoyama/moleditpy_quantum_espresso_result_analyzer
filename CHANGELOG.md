# Changelog

Compiled from the git history; dates are those of the releases. Bugs that
gave wrong results are marked **Wrong results**, with the versions they
affected.

## 1.3.3 — 2026-12-30

- **Opening another output file starts a new document in MoleditPy**, as its own File > Open does:
  - A molecule that was not saved was replaced without a question. MoleditPy now asks whether to save it; Cancel leaves everything as it was.
  - The 2D drawing, the 3D constraints and the undo history of the molecule before stayed behind the new structure. They are cleared now.
  - A file that was not opened, because its loading was cancelled or failed, still gave its name to the document that stayed. It no longer does.
  - Windows of other plugins that show the molecule before can close with it, as on File > New.
  - Nothing of this happens when the same file is read again.

## 1.3.2 — 2026-12-25

- **Wrong results** (1.3.1 and earlier): the zero of PDOS, fat bands and bands.x plots could
  be the Fermi level of a relaxation with the same prefix, not of the scf run they belong
  to. The relaxation is now used only when there is no scf or nscf output (#35).
- **Wrong results** (1.3.1 and earlier): the names of the path corners came from the lattice
  of the output loaded in the analyzer, also for a file of another material. They now come
  from the pw.x output of the file's own prefix; without one, coordinates are shown (#36).
- **Wrong results** (1.3.1 and earlier): the phonon-modes window said that dynmat.x had
  applied the acoustic sum rule and the LO-TO term when it had not (#37).
- Closing the phonon-modes window, or File > New, while a GIF was being saved brought the
  displaced structure back into the 3D view (#38).

## 1.3.1 — 2026-12-25

- Trajectory window: the box shown for the point under the mouse was cut off at the right
  and top edges of the graph. It now opens on the side where it fits.
- The box stayed open after the mouse had left the graph.

## 1.3.0 — 2026-12-24

- **epsilon.x window:** the refractive index n and k, the absorption
  coefficient (cm⁻¹) and the reflectivity at normal incidence, calculated from
  Re ε and Im ε, and a wavelength axis. All of them export to CSV.
- **Frequency-dependent polarizability:** the output of a ph.x run with
  `fpol = .true.` opens from the post-processing files. Every component is
  drawn against the imaginary frequency as ph.x prints it, in bohr³ or Å³.

## 1.2.3 — 2026-12-23

- The unit-cell box and the supercells use moleditpy-periodic-shared 1.6.0
  (1.4.0 before), as the input generators do. No result, box or supercell of
  this plugin changes.

## 1.2.2 — 2026-12-23

The findings of a scan of the whole plugin (issue #30).

### Wrong results

Each affected 1.2.1 and earlier.

- **Band gap of a run with degenerate spin channels** (non-magnetic or
  antiferromagnetic, `nspin = 2`): the last printed digit put the VBM and the
  CBM in different channels, and the gap was called "spin-flip".
- **Band gap with two Fermi energies** (`tot_magnetization` fixed) and inverted
  spin edges: called a metal; now "none across spins", with each channel's gap.
- **Status "Running" of a finished run** when MPI or the compiler's runtime
  printed more than about 50 lines after "JOB DONE.".
- **Bands and DOS of an output cut inside its last k point**: the upper bands
  were lost at every k point, and the Bands window could fail to open.
- **Site moments of a noncollinear run before its first SCF converged**: the
  starting guess was shown.
- **`fildyn` with a directory** (`'./sic.dynG'`): dynmat.x's output was not
  found from the dynamical matrix, nor its modes after ASR and LO-TO.
- **PDOS and fat bands by atom**: atom 11 of `Fe` and atom 1 of `Fe1` were
  added up as "Fe11". The second is now "Fe1#1".
- **bands.x of spin down with two Fermi energies**: shifted by the higher one.
- **Phonon frequencies all under 100 cm⁻¹** without the matdyn.x input beside
  them: opened as a band structure in eV.
- **k coordinates of 10 or more** (2π/alat) in the eigenvalue listing.
- **Bands run of a metal**: zeroed at a "valence band maximum" above E_F.
- **Commented-out settings** (`! prefix = 'old'`, `! spin_component = 2`) in the
  inputs beside post-processing files were read as if they were set.
- **POSCAR of a run with partly fixed atoms (`if_pos`)** in a cell whose vectors
  are not along x, y and z: VASP takes the flags along the lattice vectors, also
  in `Cartesian` mode, so other directions were fixed than in the run. The flags
  are now written for the lattice vectors; where they cannot express the
  constraint the atom moves in fewer directions, and the export says so.

### Fixed

- **Makov-Payne correction** (`assume_isolated = 'mp'`): the corrected total
  energy is listed below the plain one.
- **Löwdin charges** of an atom without atomic states in its pseudopotential:
  "no atomic states" instead of a nameless atom with charge 0.
- The Fermi level is found for PDOS, fat bands and bands.x when the pw.x files
  end in `.log`, `.pwo`, `.pwi` or `.inp`.
- A relax or MD stopped before its first ionic step shows its type.
- The VBM row names the top one of touching bands (band 4 of silicon, not 2).
- Exchange-correlation and SCF threshold of QE 6.5 and older outputs.
- XSF grids with more than about 1300 atoms are recognised.
- **RDF / MSD tab**: computed when first shown and once per value entered, much
  faster; g(r) averages at most 100 steps spread evenly over a long run.
- **File > New** with a phonon-modes window open no longer brings the old
  structure back; loading a file no longer draws the old one once more.
- **Attach Unit Cell** keeps the step the Optimization / MD or Forces window
  shows, and the structure of an open phonon-modes window.
- **Forces**: opens on the final entry for every finished run; Reload from File
  closes the windows of the old data and follows the final step; the threshold
  is labelled on the axis of the graph, and closed graphs are freed.
- **Command line** on Windows: no traceback when the reader of a pipe stops early.
- Opening from MoleditPy reports a structure that cannot be drawn, and any
  error, instead of passing it on.

## 1.2.1 — 2026-12-21

### Wrong results

Each affected 1.2.0 and earlier; recheck fixed-magnetization spin-polarized runs.

- **DOS electron count with inverted spin-channel edges** (`tot_magnetization`
  fixed and `occupations='fixed'` where one spin's LUMO lies below the other's
  HOMO, e.g. quintet O₂): `DOSDialog` fell back to `homo + 5σ` for both spins
  and counted unoccupied states in the lower-LUMO channel (reporting 15 instead
  of 12 electrons on quintet O₂). Each spin channel now integrates to its own
  midgap.
- **dos.x plot with two Fermi energies** (`tot_magnetization` fixed): with
  "Zero at E_F" checked, spin up and spin down were shifted by different
  offsets while the total Integrated DOS was shifted by the higher Fermi
  energy, misaligning the lower-E_F spin curve against the Integrated DOS on
  the shared x axis. All curves now share one common energy axis with both
  Fermi energies marked in their channel colours.

### Fixed

- **PDOS and Fat bands with two Fermi energies**: `PDOSDialog` now marks both
  spin Fermi energies in their channel colours, and `FatBandsDialog` shifts
  by the selected spin channel's own Fermi energy.
- **Axis labels when E_F = 0.0 eV**: `PDOSDialog`, `DosxDialog`,
  `FatBandsDialog` and `BandSymmetryDialog` now show `E - E_F (eV)` whenever
  "Zero at E_F" is checked, even if the Fermi energy happens to be 0.0 eV.

## 1.2.0 — 2026-12-18

New analyses, ported from the VASP Result Analyzer and checked against real
Quantum ESPRESSO 7.4.1 runs (pw.x, pp.x, average.x, neb.x), with ASE,
pymatgen and spglib where they apply.

### Added

- **RDF / MSD tab** for MD runs (`calculation='md'`): g(r) between two
  species over every periodic image (default r max 6 Å) with the
  coordination number n(r); the mean squared displacement per species,
  unwrapped by the minimum image between steps, and the diffusion
  coefficient from a fit over 20-50 % of the lag times; CSV export.
- **Effective masses** at the VBM and CBM of a `bands` run, from the
  parabola through the edge and the next two k points on each side
  (k points in 2π/alat turned into 1/Å). Values are bracketed as unreliable
  when the band is not parabolic over them (more than 0.25 eV) or the edge
  is not the extremum; each direction is named by the corner it heads to.
- **Space group** row in Properties through optional spglib (symprec
  1e-3), left out for a molecule in a box.
- **pp.x volumetric data** (cube and XSF): the quantity is read from
  `plot_num` in the pp.x input or output beside the file, a charge is
  shown in e/Å³ and a potential in eV; planar average along any cell
  vector, the integral in electrons, the vacuum level on both sides of a
  slab and the work function with the run's Fermi energy (warnings for a
  vacuum that is not flat, an unconverged SCF and a `plot_num` other than
  11); charge difference (whole minus parts, same cell and grid); cube
  export in pp.x's units.
- **neb.x runs**: the energy of each image along the cumulative
  minimum-image distance, joined by straight lines only (nothing between
  the images is computed); the barrier from the highest image; error,
  frozen and climbing image from the neb.x output; each image in the 3D
  view.

## 1.1.3 — 2026-12-18

### Other

- README: installation from the Plugin Explorer, a disclaimer, and an
  up-to-date feature list. No code changes.

## 1.1.2 — 2026-12-17

Fixes found by auditing the VASP Result Analyzer, which started as a copy of
this plugin, and checking each finding and the VASP 0.2.1 fixes here.

### Wrong results

Each affected 1.1.1 and earlier; recheck these runs.

- **Spin-polarized band gap between spin channels** was called "direct"; it
  is now "spin-flip", with the smallest same-spin direct gap beside it.
- **FIRE relaxations and damped cell dynamics** (`ion_dynamics='fire'`,
  `cell_dynamics='damp-pr'`, `'damp-w'`, `'none'`): a converged run was not
  reported converged, and a FIRE relax that stopped at nstep was called an
  SCF.
- **Runs stopped at max_seconds or by the exit file** were reported
  "Terminated normally"; pw.x still prints JOB DONE after such a stop.
- **Output read while pw.x was writing it:** a half-written last line or
  positions block was read as data (a stress of -101.0 instead of
  -101.83 kbar, one atom of two).
- **Supercell sent to MoleditPy** carried the one-cell lattice as its cell
  record.
- **Path jumps** were dropped in the fat-band, bands.x, phonon dispersion and
  modes windows.
- **An overflowed field (`*****`)** in a projwfc.x, dos.x or epsilon.x table
  dropped its row, which emptied the projections or shifted Im ε against
  Re ε by one energy, also in the CSV. Such fields now read as NaN.
- **A k point whose coordinate line was damaged** was dropped from one spin
  channel, which shifted that channel's bands against the other's. It now
  keeps its place with NaN coordinates.
- **Found by auditing this plugin (#16):** a restarted Verlet MD run was
  read as an SCF, with step times off by one and the next geometry shown; a
  restarted relax that stopped again was read as an SCF; the per-spin gap
  of a fixed-`tot_magnetization` run; the structure of an lsda relax that
  re-checked its final coordinates (taken from the first block, the energy
  from the last); `nat` of 10000 or more lost the starting structure; a
  CELL_PARAMETERS row with a glued minus sign kept the previous cell; energies
  of 1e6 Ry or more glued to "=" were not read; a GC-SCF total-charge line
  was counted as an SCF cycle.
- **Post-processing (#16):** dos.x with two Fermi energies shifted both spins
  by the spin-up one; the Fermi level was taken from any input with the same
  prefix, whatever its outdir; dynmat.x rows were matched to ph.x's modes by
  index, before dynmat.x's acoustic sum rule and LO-TO term, so the 3D modes
  could belong to another frequency; a weight-0 jump in a crystal_b or
  matdyn q path dropped every path label; bands.x's lsigma files
  (filband.1-4) were plotted as band energies; representation names shifted
  after a "-->" line for a representation that occurs more than once.
- **Energy Terms of a hybrid run (#16)** shows that its rows are the
  exact-exchange corrections, not the parts of the total; a noncollinear
  run's SCF magnetization is labelled as the vector's length.

### Errors

- Save GIF in the Optimization / MD window works; GIF frame delays are at
  least 20 ms.
- File > New no longer brings the old structure back from the trajectory
  window; a drawing failure is no longer reported as a successful load.
- The opener tells MoleditPy when it opened a file. A Quantum ESPRESSO file
  that fails to load or is cancelled is not declined, so MoleditPy does not
  hand it to another plugin (the ORCA analyzer takes any .out).
- The two structure options no longer overwrite each other in settings.json.
- Forces' Reload from File refreshes the main window and reports failures.
- Errors in the post-processing windows' controls are logged and shown; Esc
  in the modes window stops its animation.
- `parse --json` writes null for non-finite numbers; ordinary command-line
  failures print a message, not a traceback.
- Grouping fat-band weights is one pass (64 atoms: 5 s to 0.08 s).
- pw.x output is read on a worker thread, so the window stays responsive
  and Cancel stops the load. A file opened during a load gets a
  "still loading" message.
- The modes window closes again on Esc, Close and the window's close box
  (the earlier Esc fix left it open).
- Closed analysis and post-processing windows are freed with their data.
- Save GIF samples runs of more than 500 steps (every Nth step, shown in
  the dialog), so a long MD run no longer holds every frame in memory.
- From #16: the pre-6.2 version banner is read; `parse` reports ph.x and
  dos.x output as not pw.x output; dynmat.x's filout and an XML dyn file
  named by dynmat.x open with their table; matdyn q paths with letter labels
  are read; a window that refuses to close is kept and raised; a cancelled or
  failed load leaves the open windows; a molecule that cannot be built
  (no RDKit, positions missing) is reported; a 3D error while moving the
  trajectory slider, or an unreadable dragged file, no longer escapes the Qt
  handler; a corrupt settings.json is kept as settings.json.bad and an
  unreadable one is not overwritten; the trajectory window is owned by the
  main window.

### Other

- `run_tests.py` keeps to tests/ when only options are given; the sanitizer
  replaces `--host` names as whole words and reports cluster paths and host
  names; the release workflow passes its version input through the
  environment; the test harness no longer leaves a PySide6 stub in
  `sys.modules`.
- CI installs RDKit, and the molecule handed to MoleditPy has tests.
- The FIRE, damped-cell-dynamics, max_seconds, exit-file, spin-flip-gap and
  path-jump fixes are tested on real pw.x 7.4.1 runs of those cases
  (`tests/sample_outputs/si_fire_*`, `si_vcrelax_damp*`, `si_max_seconds`,
  `si_exit_file`, `o2_triplet_scf` and `postproc_jump/`), not only on edited
  or synthetic output.

## 1.1.1 — 2026-12-16

- **Supercell buttons rearranged**: Show sits beside the a, b and c boxes; the
  second row is Box: cell / whole, 1x1x1, 2x2x2 and 3x3x3. 1x1x1 replaces
  Reset (back to the cell itself).

## 1.1.0 — 2026-12-16

- **Supercell shortcuts**: `2x2x2` and `3x3x3` buttons set the a, b and c
  repeats and show the supercell at once.
- **Narrower main window**: the supercell controls are grouped in one
  "Supercell" box (a, b, c on the first row; the shortcuts, Show and Reset on
  the second), so the window is as narrow as the ORCA Result Analyzer's
  (minimum width 572 px down to 450 px).
- **Cell box of a supercell**: the 3D view keeps drawing the original cell
  around the repeated atoms instead of one box around the whole supercell.
  The new Box button (Box: cell / Box: whole) switches to the large box; the
  choice is remembered.

## 1.0.4 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.
- CI also runs the test suite on Python 3.15.

## 1.0.3 — 2026-12-14

Metadata release: add CITATION.cff so Zenodo records list the author
correctly. No code or behaviour changes.

## 1.0.2 — 2026-12-14

Metadata release: README carries the Zenodo concept DOI badge
(10.5281/zenodo.25158909), including in the shipped ZIP. No code or
behaviour changes.

## 1.0.1 — 2026-12-14

Metadata release: Zenodo DOI archiving enabled for this repository. No code
or behaviour changes.

## 1.0.0 — 2026-12-13

First stable major release. Code and behaviour are identical to `0.5.0`; this
milestone marks the completion of the full scientific audit against real
Quantum ESPRESSO 7.4.1 outputs, complete QE `ibrav` Bravais lattice support,
and the headless CLI.

Users upgrading from `0.4.1` or earlier should review the `0.4.2` **Wrong
results** entries below (especially non-magnetic spin-orbit runs, band-gap
overlap handling, SOC PDOS/fat-bands, quoted `/` paths in namelists, and
CIF/POSCAR export fixes).

## 0.5.0 — 2026-12-13

Graduated from `[Under development]`, added complete QE Bravais lattice support
for post-processing files, and added a headless command-line interface.

### Added

- **All Quantum ESPRESSO Bravais lattices (`ibrav`)**: `postproc.cubic_axes`
  now implements every QE `ibrav` index (`1..14`, `-3`, `-5`, `-9`, `-12`,
  `-13`, `91`) matching `Modules/latgen.f90` verbatim, so phonon/mode files
  from non-cubic cells (hexagonal, trigonal, tetragonal, orthorhombic,
  monoclinic, triclinic) reconstruct the exact lattice vectors.
- **Headless CLI** (`moleditpy -r quantum_espresso_result_analyzer` /
  `python -m quantum_espresso_result_analyzer`): `parse` (human-readable
  summary or `--json`, filterable with `-s/--section`) and `xyz` (final
  structure or `--all` ionic steps as multi-frame XYZ).

### Changed

- Removed the `[Under development]` label from plugin metadata, About dialog,
  and documentation.

## 0.4.2 — 2026-12-13

Full scientific and UI audit fixes: eight wrong-results fixes, Fortran
fused-column parser hardening, and display/lifecycle fixes.

### Wrong results

- **Non-magnetic spin-orbit (`lspinorb = .true.`) runs treated as 2 electrons per band**
  (0.4.1 and earlier): when `starting_magnetization` is not set, `pw.x` prints
  `"Non magnetic calculation with spin-orbit"` instead of `"Noncollinear calculation"`,
  leaving `data["noncollinear"]` false and halving the electron-count occupied
  band index in `bands` runs.

- **Negative band gap for overlapping bands** (0.4.1 and earlier): even-electron
  metals/semimetals in `bands` runs (electron-count mode) and spin-polarized
  two-Fermi-energy runs with cross-channel band overlap reported a negative gap
  instead of metallic behaviour.
- **SOC PDOS grouping by element or atom** (0.4.1 and earlier): `group_pdos`
  appended `j=...` even for `"element"` and `"atom"` groupings, merging
  different-$l$ orbitals of the same $j$. `j` is now appended only for
  orbital-resolved (`element_l`, `atom_l`) groupings.
- **SOC `projwfc.x` fat-bands reader** (0.4.1 and earlier): `_STATE` did not
  accept `j=...` before `l=...`, failing on every `lspinorb = .true.`
  `projwfc.x` output.
- **Quoted paths with `/` in namelists** (0.4.1 and earlier): `_namelist_value`
  stopped at `/`, truncating paths like `'./si444.fc'` and skipping
  $1/\sqrt{M}$ mass-weighting for `fleig` eigenvectors, `E_F` discovery, and
  `matdyn_lattice`.
- **Default `matdyn.modes`/`matdyn.eig` writer mismatch** (0.4.1 and earlier):
  `_matdyn_writer` matched any `&input` file (such as `dynmat.in` or `q2r.in`),
  dropping 3D structure/labels and skipping `fleig` mass-weighting.
- **Blank lines in `&plot` files (`filband`, `flfrq`)** (0.4.1 and earlier):
  empty lines shifted all subsequent k-points and eigenvalues/frequencies.
- **CIF / POSCAR export** (0.4.1 and earlier): left-handed cells (`det < 0`)
  are now converted to right-handed cells with identical Cartesian coordinates;
  non-orthogonal cells with partial `if_pos` constraints write POSCAR in
  `Cartesian` mode so VASP `Selective dynamics` matches QE's Cartesian axes.

### Fixed

- **Complex phonon 3D arrows**: static arrows now pick the global phase that
  maximizes the real displacement norm so modes near $\pm i$ do not vanish.
- **Gamma-point phonon spectrum & CSV**: imaginary modes (`< 0 cm⁻¹`) are no
  longer clipped at 0, and `fildyn`-only CSV export writes the actual modes.
- **Fortran fused-column parsing**: large negative forces (`<= -1000 Ry/Bohr`),
  high-pressure kbar stress tensors (`<= -10 GPa`), adjacent overflowed k-point
  asterisks, and `nk >= 100000` k-point indices now parse cleanly.
- **Lifecycle & display**: close `postproc_windows` on file change/close/`File -> New`;
  do not resurrect the closed QE structure on `File -> New`; guard `save_gif()`
  against mid-export close; restore final structure/supercell when `ForceViewerDialog`
  closes; clamp log-scale highlight marker at `1e-7`; handle RGB frames in
  `encode_frames_to_gif`; skip missing components in `EpsilonDialog`; omit
  `"(after step 1)"` on single-row MD summaries.

## 0.4.1 — 2026-12-12

Display fixes: what the windows showed or labelled was wrong or missing,
while the numbers behind them were right.

### Fixed

- **Supercell and the 3D view**: after Show 2x2x2, switching Attach Unit Cell
  or closing the Optimization / MD window drew one cell while the boxes still
  read 2, 2, 2. Those redraws now keep the supercell the boxes show.
- **DOS window on large runs**: every eigenvalue was evaluated on the whole
  energy grid, which froze the window for runs with many k points and bands.
  Each level now only touches the grid within 6 σ of it, and the width is
  applied once it is entered rather than at every typed digit.
- **Threshold graph without thresholds**: pw.x's energy, force and pressure
  thresholds (etot_conv_thr, forc_conv_thr, press_conv_thr) are now read
  from the header. The graph draws them, the Forces window and the CSV mark
  each test YES or NO as pw.x compares them, and the RMS force, which has no
  threshold, stays informational.
- **"Scan Points" for a relax or MD run**: a pw.x run is one scan point, so
  the Scan Points / All Trajectory choice is now hidden; it showed a single
  point.
- **OpenMP runs**: the MPI processes row was missing for hybrid MPI & OpenMP
  and serial multi-threaded builds. Properties now shows the MPI processes
  and the OpenMP threads per process.
- **Running nscf shown as "bands"**: until an nscf run printed its Fermi
  energy it was called a bands run. A run still in progress now takes its
  type from the input file beside the output.
- **Labels and units**: the DOS width is labelled "Gaussian σ"; its count
  names the spin of each number; the DOS and Bands CSVs give the reference
  level (shifted-energy columns, or the level of each row); the Bands CSV
  gives k and path length in 2π/alat; the site moments and the k-point table
  give their units.
- **Forces window wording**: an MD run's step box reads "MD Trajectory" and
  an SCF's "Computed Structures (1 step)", and the threshold graph's axis
  names MD steps, rather than "Optimization Trajectory (1 steps)".
- **Bohr radius**: 0.529177210903 Å, the value of QE 7 (CODATA 2018), in
  place of 0.52917720859.

## 0.4.0 — 2026-12-12

The band gap, an MD tab and CIF / POSCAR export; a shorter main window; and
fixes for five wrong results found in a review of 0.3.2.

### Wrong results

- **Forces on fixed atoms** (0.3.2 and earlier): pw.x prints the whole force
  on an atom whose `if_pos` flags fix it, then zeroes those components before
  the total force and the optimizer see them. The RMS and largest force, the
  force arrows and the force table counted them anyway. They now count only
  the components that may move, and the table marks fixed atoms, for example
  "O1 (fixed)" or "Pt3 (z fixed)".
- **Converged damped relax called unconverged** (0.3.2): a damped-dynamics
  relax that reached its thresholds has no "bfgs converged" line, so the
  Forces window said the run did not converge and opened on the last step
  instead of the optimized structure.
- **k points of a vc-relax** (0.3.2 and earlier): the k-point list and its
  weights came from the first SCF, in the starting cell, while the
  eigenvalues come from the final SCF in the new cell. The DOS weights and
  the k coordinates now come from the final list.
- **One-step band segments drawn as jumps** (0.3.2 and earlier): a weight of
  1 in a `*_b` path was always taken as a jump, so a real segment of one
  step (`X 1` then `W`) lost its length and was drawn as `X|W`. Only a step
  much longer than the path's others is now a jump.
- **Named k points dropped on straight paths** (0.3.2 and earlier): a point
  that the input names but where the path does not turn, like Γ between X'
  and X, had no tick. Every point the input names is now a tick.

### Added

- **Band gap**: the gap, direct or indirect, and the band and k point of each
  band edge, in Properties and above the Bands plot, with the two edges
  marked. A `bands` run, which prints no Fermi energy, can now be drawn with
  the valence band maximum at zero.
- **MD tab** in the Optimization / MD window for `md` and `vc-md`:
  temperature, kinetic, potential and conserved energy against time, the
  mean temperature and the drift of the conserved energy, with CSV export.
- **CIF and POSCAR export** of the final structure (File > Export Structure)
  or of any step (Save Frame), with the cell. Fixed atoms become Selective
  dynamics in a POSCAR.

### Changed

- The main window's file panel shows the same lines as the ORCA Result
  Analyzer: the file, its folder, the status, when it changed and the
  Quantum ESPRESSO version. The calculation type, energies and Fermi level
  it also listed are in Properties, which now gives the number of BFGS
  steps too.

## 0.3.2 — 2026-12-12

Fixes found with real pw.x 7.4.1 outputs of damped dynamics, variable-cell
MD, thermostat and Langevin MD, and BFGS runs that fail or stop at nstep.

### Wrong results

- **Damped dynamics shown as vc-relax** (0.3.1 and earlier): with
  `ion_dynamics = 'damp'` pw.x prints the cell in its final block even when
  the cell is fixed, so the run read as vc-relax. A damped run stopped at
  `nstep` read as an SCF run that ended normally, with the input structure
  as its result. It now reads as relax, "not converged" when stopped, with
  the last computed structure.
- **Variable-cell MD read as SCF** (0.3.1 and earlier): `calculation =
  'vc-md'` has no "Molecular Dynamics Calculation" header. Its steps were
  typed as optimisation cycles with no MD step, time, temperature or
  conserved energy, and the structure and cell shown were the one pw.x
  prints after its last step but never computes. All of these now come
  from the run.
- **Cell volume after a vc-md run** (0.3.1): the settings table showed the
  volume of that uncomputed cell; it now shows the last computed one.

### Fixed

- A hybrid-functional run that is still in its first outer loop showed each
  inner SCF as a separate step; it now shows one.
- A run killed while printing forces gave a step with fewer forces than
  atoms; that step now has no forces.
- A damped relax killed while printing its final block read as vc-relax.

## 0.3.1 — 2026-12-12

Fixes from a review of the pw.x and post-processing readers against 0.3.0.

### Wrong results

- **More than 9999 atoms**: pw.x writes the atom number as four digits, so
  from atom 10000 on the force rows read `atom ****` and were not read. The
  force list stopped at 9999, and the RMS and largest force left the rest
  out. The rows are now read, as are the starting positions and per-site
  moments with the same overflow. Affected all earlier versions.
- **Time of an MD step**: pw.x adds the time step before it prints
  "Entering Dynamics", so each step was shown at the time of the next
  geometry (the first step at 0.0010 ps instead of 0). Steps now start at 0,
  and a run that continues an earlier one keeps its offset. Affected all
  earlier versions.
- **Band symmetry and phonon DOS paired by guess**: with no bands.x or
  matdyn input beside the files, the first filband or DOS file in the folder
  was taken, even when it came from another run. A file is now taken only
  when it is the only candidate; otherwise the band symmetry window asks for
  the bands.x input, and the phonon window shows no DOS. Affected all
  earlier versions.
- **Settings of a vc-relax**: the Properties showed the first value of each
  summary line, so the unit-cell volume, k points and threshold were those
  of the input cell. They now come from the last summary (the final SCF), or
  from the last "new unit-cell volume" when the run stopped before it.
  Affected all earlier versions.

### Fixed

- A converged relax no longer keeps its final geometry twice in the list of
  structures (the frames shown were not affected).
- Ionic steps and SCF cycles are numbered without gaps when an SCF has no
  structure or no iterations.

## 0.3.0 — 2026-12-12

Checked against real QE 7.4.1 outputs of cases the samples did not cover
(hybrid functional, unconverged SCF in relax and MD, noncollinear with and
without spin-orbit, noncollinear and k-resolved PDOS), and against the QE
6.x output format.

### Wrong results

- **SCF stopped at electron_maxstep with `scf_must_converge = .false.`**:
  pw.x 7.x prints "convergence has been achieved" anyway, and the run was
  shown as "Terminated normally". The final estimated accuracy is now
  compared with conv_thr (and every "new conv_thr" of a relax); the status
  reads "Terminated (SCF not converged)" and the Properties list the cycles.
  Affected all earlier versions.
- **Projected DOS of a noncollinear run without spin-orbit**: each
  projection used only the first spinor component (`ldosup`), so the atom
  and orbital curves were too small (by about a third at the Fe d peak). They
  are now `ldosup + ldosdw` and add up to the total. Affected all earlier
  versions.

### Added

- Per-site charges and moments of noncollinear runs (QE 6.x and 7.x
  formats), with the moment vector and its length; the total magnetization
  of a noncollinear run shows its vector, and the SCF window plots its
  length per iteration.
- A note on the moments of relax and MD runs from pw.x before 6.6, which
  integrated them around the starting positions (fixed in QE 6.6).

## 0.2.0 — 2026-12-12

Fixes from a full review of the pw.x parser, the analysis windows, the
post-processing readers and the hub, each with a regression test.

### Wrong results

- **Several runs in one output file** (a restarted job, scf then nscf
  appended with `>>`): data from different runs was mixed, e.g. one run's
  Fermi level with another's energy and atoms. Only the last run is read now.
  Affected all earlier versions.
- **Energy Terms tab**: "internal energy E=F+TS", "total all-electron energy",
  the PAW "->" breakdown and BFGS/EXX lines were listed as terms, so the column
  did not add up to the total energy. Only additive terms are listed now.
- **Hybrid functionals**: each outer EXX loop's "!" energy counted as its own
  ionic step. Only the "!!" energies count when present.
- **An SCF without a "!" line** (`scf_must_converge=.false.`) gave its forces
  and stress to the previous step. Each SCF now keeps its own.
- **Final structure**: for MD runs and relaxations that stopped before
  "Begin final coordinates", the shown structure was the next, never-computed
  geometry, not the one the final energy and forces belong to. The Forces
  window's final view takes its geometry and forces from the same last step
  and says when the run is MD or not converged.
- **alat** is read from `celldm(1)` (6 decimals), not the 4-decimal summary
  line; the initial cell was off by a few parts per million.
- **Species**: one unexpected row emptied the pseudopotential table, and atom
  labels such as `Hw` or `Ow` became non-elements. Labels are now checked
  against the element symbols.
- **Eigenvalues of 1000 eV or more** touching their neighbour were split
  wrongly; rows are now read as pw.x's fixed 9-character fields.
- **Band-structure path**: k points printed to 4 decimals made straight
  segments look bent, adding false corners and labels (bcc, hexagonal paths).
  The 7-decimal k list is used, with a tolerance that allows for rounding.
  Jumps in the path (`U|K`) no longer add distance or draw lines across.
- **DOS**: the fixed 1200-point grid undersampled narrow broadenings and wide
  energy ranges, and the trapezoid count missed states; "States below E_F" was
  off (10.1 instead of 13 in one test). The grid now follows the broadening
  and the count is exact. Insulators count to midgap.
- **Two Fermi energies** (spin-polarized, fixed magnetization): Bands and DOS
  lost their zero line and count; each spin now uses its own level.
- **Status**: "SCF not converged" only when the last SCF did not converge; a
  relaxation that hit the step limit or failed BFGS now reads
  "Terminated (geometry not converged)" instead of "Terminated normally".
  A run still in its first SCF is recognised as relax/md from its header.
- **Post-processing**: noncollinear PDOS (`pdosup`/`pdosdw` columns) was read
  as spin-polarized; phonon dispersions named "*band*" or below 100 cm⁻¹ were
  read as electronic bands; the phonon DOS was not rescaled when the axis
  changed to THz or meV; bands.x and matdyn companion files were paired by
  name order instead of from their inputs. k-resolved PDOS files are refused
  with a message instead of reading the k index as the energy.
- **Optimization/MD window**: closing it left the first step's geometry in the
  main window; it now restores the final structure. Step numbers count from 1
  in the plot and tooltip as everywhere else.
- **Opening a file with no structure** left the previous molecule on screen.

### Crashes and input handling

- A stress block cut short in a running job, a k coordinate or plane-wave
  count printed as asterisks, all-NaN eigenvalues, and matdyn frequencies of
  -1000 cm⁻¹ or below no longer stop the parser or the windows.
- UTF-16 output (Windows PowerShell) is recognised by the file opener;
  files that are not pw.x output are refused with a message.
- Long MD outputs parse in linear time (an 8000-step run: 39 s before, 2 s now).
- The post-processing window is closed with the others on reload.
- Cell CSV is written with a BOM so Excel shows Å and °; a pure shear of the
  cell now shows the Cell tab.

## 0.1.3 — 2026-12-11

- The analyzer keeps its light look when the operating system is in dark mode. The main window and every analysis dialog opened from it had turned black, with some menu, label and button text drawn white on light backgrounds and unreadable.

## 0.1.2 — 2026-12-11

Fixes from an outside review of the pw.x parser, and arrow settings.

- **nscf and bands runs are told apart.** Both were reported as
  "nscf/bands". pw.x prints the same "Band Structure Calculation" section for
  both, but only nscf then reports the Fermi level or the highest occupied
  level, which now decides. An nscf run on a k grid has real k-point weights,
  so the DOS window is now available for it; a bands run still opens the
  Bands window on the path.
- **Isolated molecule in a skewed cell.** Whether the atoms form one molecule
  with vacuum around it was judged by comparing their Cartesian extent with
  the length of each cell vector, which is wrong for strongly skewed
  (triclinic) cells: long vectors with closely spaced lattice planes counted as
  vacuum. The vacuum is now measured between lattice planes, from fractional
  coordinates, and a molecule cut by the cell boundary counts as whole. The
  judgement sets bond orders and the Forces window's view.
- **Eigenvalues printed side by side or too wide.** pw.x prints eigenvalues
  in fixed 9-character fields; a value too wide for its field (asterisks) was
  skipped, shifting every later band at that k point by one. It now keeps its
  place as a missing value, which the Bands window leaves as a gap and the DOS
  ignores. Numbers with an exponent are read too.
- Every result key exists from the start (`fermi_energies_ev`,
  `optimized_energy_ry`, `optimized_quantity`, `bfgs`, `alat_bohr`, `species`
  were added only by some runs).
- Numbers throughout the pw.x parser are read with one pattern that accepts
  signs, exponents and Fortran `D` exponents. The Bohr radius and the
  Rydberg come from one place, with Quantum ESPRESSO's own values; the k-point
  labels and the post-processing readers used a slightly different Bohr radius.
- Forces and phonon-mode arrows: a colour button and a resolution setting
  (sides of each arrow's shaft and tip), both saved for the next time. The
  mode-arrow controls moved to a row of their own.
- README: a download-count badge.

## 0.1.1 — 2026-12-11

- Hub icons: Bands shows a band structure (a valence and a conduction band
  across a k path) instead of an orbital, and Post-processing has its own
  icon (a result file with a chart) instead of the DOS button's.

## 0.1.0 — 2026-12-10

Fixes from a full debug pass: every post-processing window driven offscreen
on every sample, the readers fed truncated and damaged files.

- bands.x window: opening it raised an error inside Qt (the representation
  choice redrew the plot before the "Zero at E_F" box existed). The window
  still appeared, but the error went to the console.
- Phonon modes in 3D: when a mode's displacement vector was cut short (an
  output still being written), the atoms after it were dropped from the
  view. They now stay at rest.
- Phonon modes in 3D: hexagonal, trigonal R, tetragonal (P and I) and
  orthorhombic P cells (ibrav 4 to 8) now get their lattice from the dyn or
  force-constant file. Before, only the cubic ones did, so the supercell
  could not be built for the others.
- matdyn.x `fleig` files (eigenvectors of the dynamical matrix, laid out like
  `flvec`) open in the Modes window and are divided by the square root of the
  mass into displacements, with a note in the window. Their q-path labels are
  read too.
- A damaged dyn or force-constant header (unreadable basis vectors, missing
  species or atom lines) gives a "Could not read" message instead of an
  unhandled error.
- Tests: a real-Qt offscreen run opens every sample window and drives every
  control, the mode animation and GIF export (skipped without PySide6).

## 0.0.9 — 2026-12-10

- Modes along the q path: matdyn.x's `flvec` file opens in the Modes window,
  with the structure from the force constants its input read. The dispersion
  is drawn; a click on a branch picks the q point and mode.
- 3D view of a mode, at Gamma or along the path: an arrow on each atom, or
  the mode moving, on an a x b x c supercell where each cell moves with its
  phase exp(iq·R). One period can be saved as a GIF.
- **Wrong results, 0.0.8: mode displacements were divided by sqrt(mass)
  twice.** ph.x prints displacements, not eigenvectors, so the light atoms
  moved too far (C 3.6 times as far as Si in 3C-SiC's optical mode instead of
  2.34). Only the 3D animation was affected; frequencies, IR and Raman were
  right.

## 0.0.8 — 2026-12-10

- Post-processing: a Post-processing button and menu entry list the files
  beside the output, and they can be dropped on the window.
  - projwfc.x: projected DOS by element, atom or orbital, spin up and down;
    fat bands and Löwdin charges from its standard output.
  - dos.x DOS and integrated DOS; bands.x band structure with the symmetry of
    each level; matdyn.x phonon dispersion and phonon DOS in cm-1, THz or meV.
  - ph.x / dynmat.x at Gamma: frequencies, IR and Raman activities, a
    broadened spectrum and the mode in 3D; epsilon.x dielectric function.
  - E_F is taken from the run with the same prefix, never from another run.
- README with a screenshot of each window.

## 0.0.7 — 2026-12-10

- Band-structure path corners labelled, by the names in the pw.x input's
  K_POINTS comments, the standard names of the cubic lattices, or
  coordinates.
- The input is found by the name pw.x prints in "Reading input from".
- GitHub Pages site.

## 0.0.6 — 2026-12-10

- The cell is drawn as a box in the main 3D view (moleditpy-periodic-shared)
  and follows each step during playback; a supercell row repeats the final
  structure. The Large System Viewer hand-off is gone.
- Hub buttons follow the order pw.x prints the results.

## 0.0.5 — 2026-12-10

- Fixes found by driving every window on complete and cut-off outputs: the
  vc-relax convergence graph raised KeyError; the Bands window failed when an
  output ended inside the eigenvalue listing.

## 0.0.4 — 2026-12-10

- Six hub buttons; cell changes and energy terms became tabs.
- Forces and convergence values in pw.x's own units (Ry/Bohr, Ry).

## 0.0.3 — 2026-12-10

- DOS estimated from the SCF eigenvalues, Cell window (a, b, c, angles,
  volume, pressure per step), magnetization in the SCF trace, k-point and
  timing tabs.

## 0.0.2 — 2026-12-10

- Optimization / MD steps, forces, band structure, energy terms, properties
  (pressure, stress, magnetization, wall time).

## 0.0.1 — 2026-12-10

- First release: reads pw.x output (status, structure and cell, SCF trace,
  energies, Fermi level), with the final cell stored for the periodic
  plugins.
