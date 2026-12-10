# Quantum ESPRESSO Result Analyzer for MoleditPy

**Under development.** A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that opens Quantum ESPRESSO `pw.x` output and puts the result in the
editor, in the same way as the Gaussian, GAMESS and ORCA result analyzers.

## What it does (0.0.1)

- Opens `.out`, `.log` and `.pwo` files that `pw.x` wrote, from File > Open,
  by dropping them on MoleditPy or on the analyzer window, or from
  Extensions > Quantum ESPRESSO Result Analyzer. Other programs' `.out` and
  `.log` files are passed on to their own analyzers.
- Shows the run's status (finished, SCF not converged, or the error pw.x
  stopped with), the calculation type, the final energy, the Fermi energy or
  the highest occupied level, and the Quantum ESPRESSO version.
- Loads the final structure into the 3D view, with its unit cell attached as
  the suite-wide `moleditpy_cell` record (File > Attach Unit Cell), so the
  Quantum ESPRESSO Input Generator and the other periodic plugins can take it
  up. For `relax` and `vc-relax` this is the structure from
  `Begin final coordinates`.
- SCF Trace: total energy or estimated scf accuracy per iteration, for every
  SCF of the run, with CSV export.

The plan for the windows still to come (optimization steps, forces and stress,
bands and DOS, phonons) is in [docs/DESIGN.md](docs/DESIGN.md).

## Installation

The plugin is not in the MoleditPy plugin registry yet. Download
`quantum_espresso_result_analyzer_<version>.zip` from the
[releases](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer/releases)
and install it with MoleditPy's plugin manager, or run
`moleditpy --install-plugin quantum_espresso_result_analyzer_<version>.zip`.

Requires MoleditPy 5.

## Development

```bash
python run_tests.py
```

The sample outputs in `tests/sample_outputs/` are textbook systems computed
with `pw.x` 7.4.1 (their inputs are beside them) and cleaned with
`tools/sanitize_qe_output.py`.

## License

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).
