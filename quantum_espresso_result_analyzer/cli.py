"""Command line: read a pw.x output file without a window and print what was found.

``moleditpy -r quantum_espresso_result_analyzer parse FILE`` prints a summary, and
``--json`` the parsed data that every dialog reads, for scripts and ``jq``;
``xyz FILE`` writes the final structure, and ``xyz --all`` every step.
No QApplication is created.
"""

import argparse
import errno
import json
import math
import os
import sys
from collections import Counter

from . import PLUGIN_VERSION
from .bandgap import band_gap, gap_kind
from .loading import read_qe_text
from .parser import QEParser
from .results import cell_parameters

PROGRAM = "Quantum ESPRESSO"
_PACKAGE = __package__ or "quantum_espresso_result_analyzer"
_RY_TO_EV = 13.605693122994


def _prog():
    """The command that started us, so usage text names one that exists."""
    if "moleditpy.plugins.plugin_runner" in sys.modules:
        return f"moleditpy -r {_PACKAGE}"
    return f"python -m {_PACKAGE}"


def _empty(value):
    return value is None or value == [] or value == {} or value == ""


#: Keys the parser fills with a default whatever the file holds.
_ALWAYS_SET = ("termination_status",)


def _found_anything(data):
    """Whether the file is pw.x output the parser recognised; flags do not count.

    ph.x, dos.x and the other programs print no PWSCF banner, yet ph.x
    repeats pw.x's summary, which the parser would read as an scf.
    """
    if not data.get("version"):
        return False
    return any(
        not _empty(value) and not isinstance(value, bool)
        for key, value in data.items()
        if key not in _ALWAYS_SET
    )


def parse_file(path):
    """Read and parse *path*, returning the parser's data dict."""
    parser = QEParser()
    parser.load_from_memory(read_qe_text(path), filename=path)
    return parser.data


def hill_formula(atoms):
    """Hill-system molecular / unit-cell formula from a sequence of element symbols."""
    counts = Counter(atoms)
    if not counts:
        return ""
    if "C" in counts:
        order = ["C"]
        if "H" in counts:
            order.append("H")
        order += sorted(sym for sym in counts if sym not in ("C", "H"))
    else:
        order = sorted(counts)
    return "".join(f"{sym}{counts[sym] if counts[sym] > 1 else ''}" for sym in order)


def _format_program(data):
    prog = data.get("program") or ""
    ver = data.get("version") or ""
    return f"{prog} {ver}".strip()


def _format_status(data):
    status = data.get("termination_status") or "Unknown"
    extras = []
    err = data.get("error")
    if isinstance(err, dict):
        routine = err.get("routine")
        msg = err.get("message")
        detail = f"{routine}: {msg}" if routine and msg else (msg or routine or "")
        if detail and detail not in status:
            extras.append(detail)
    unconv = data.get("unconverged_scf") or []
    if unconv:
        extras.append(f"{len(unconv)} unconverged SCF")
    if extras:
        return f"{status} ({'; '.join(extras)})"
    return status


def _append_magnetization_and_bands(lines, data):
    """Append magnetization and band-count summary lines."""
    tot_mag = data.get("total_magnetization")
    abs_mag = data.get("absolute_magnetization")
    mag_vec = data.get("total_magnetization_vector")
    if tot_mag is not None or abs_mag is not None:
        parts = []
        if tot_mag is not None:
            if mag_vec and len(mag_vec) == 3:
                vec = ", ".join(f"{v:.3f}" for v in mag_vec)
                parts.append(f"total {tot_mag:.4f} uB ({vec})")
            else:
                parts.append(f"total {tot_mag:.4f} uB")
        if abs_mag is not None:
            parts.append(f"absolute {abs_mag:.4f} uB")
        lines.append("Magnetization: " + ", ".join(parts))

    bands = data.get("bands")
    if isinstance(bands, dict) and bands.get("eigenvalues"):
        channels = [v for v in bands["eigenvalues"].values() if v]
        if channels:
            n_k = len(channels[0])
            n_b = max((len(eigs) for eigs in channels[0]), default=0)
            spin = " (spin-polarized)" if len(channels) == 2 else ""
            lines.append(f"Bands:       {n_b} bands x {n_k} k-points{spin}")


def _append_electronic_lines(lines, data):
    """Append Fermi, HOMO/LUMO, band gap, magnetization, and bands lines."""
    fermis = data.get("fermi_energies_ev")
    fermi = data.get("fermi_energy_ev")
    if fermis and len(fermis) == 2:
        lines.append(
            f"Fermi:       up {fermis[0]:.4f} eV, down {fermis[1]:.4f} eV"
        )
    elif fermi is not None:
        lines.append(f"Fermi:       {fermi:.4f} eV")

    homo = data.get("homo_ev")
    lumo = data.get("lumo_ev")
    if homo is not None and lumo is not None:
        lines.append(f"HOMO / LUMO: {homo:.4f} / {lumo:.4f} eV")
    elif homo is not None:
        lines.append(f"HOMO:        {homo:.4f} eV")

    gap = band_gap(data)
    if gap is not None:
        if gap.get("metal"):
            lines.append("Band gap:    none (metal)")
        elif gap.get("inverted"):
            per_spin = ", ".join(
                f"spin {channel} {part['gap']:.4f} eV"
                for channel, part in gap["channels"].items()
                if part.get("gap") is not None
            )
            lines.append(f"Band gap:    none across spins (fixed magnetization); {per_spin}")
        elif gap.get("gap") is not None:
            kind = gap_kind(gap)
            lines.append(f"Band gap:    {gap['gap']:.4f} eV ({kind})")

    _append_magnetization_and_bands(lines, data)


def summary_lines(path, data):
    """Human-readable summary lines for *data* parsed from *path*."""
    lines = [f"File:        {path}"]
    prog = _format_program(data)
    if prog:
        lines.append(f"Program:     {prog}")
    lines.append(f"Status:      {_format_status(data)}")
    if data.get("calculation"):
        lines.append(f"Calculation: {data['calculation']}")

    atoms = data.get("atoms") or []
    if atoms:
        formula = hill_formula(atoms)
        suffix = ", isolated" if data.get("isolated_molecule") else ""
        lines.append(f"Structure:   {formula}, {len(atoms)} atoms{suffix}")

    params = cell_parameters(data.get("lattice"))
    if params is not None:
        lines.append(
            f"Cell:        a={params['a']:.4f} b={params['b']:.4f} c={params['c']:.4f} A; "
            f"alpha={params['alpha']:.2f} beta={params['beta']:.2f} "
            f"gamma={params['gamma']:.2f} deg; V={params['volume']:.3f} A^3"
        )

    e_ry = data.get("final_energy_ry")
    if e_ry is not None:
        e_ev = data.get("final_energy_ev")
        if e_ev is None:
            e_ev = e_ry * _RY_TO_EV
        lines.append(f"Energy:      {e_ry:.8f} Ry ({e_ev:.6f} eV)")

    corrected = data.get("makov_payne_energy_ry")
    if corrected is not None:
        lines.append(
            f"  with Makov-Payne correction: {corrected:.8f} Ry "
            f"({corrected * _RY_TO_EV:.6f} eV)"
        )

    opt_e = data.get("optimized_energy_ry")
    if opt_e is not None:
        qty = data.get("optimized_quantity") or "energy"
        lines.append(f"Final {qty}: {opt_e:.8f} Ry")

    _append_electronic_lines(lines, data)

    if data.get("total_force_ry") is not None:
        lines.append(f"Total force: {data['total_force_ry']:.6f} Ry/Bohr")
    if data.get("pressure_kbar") is not None:
        lines.append(f"Pressure:    {data['pressure_kbar']:.2f} kbar")

    steps = data.get("scan_steps") or []
    if len(steps) > 1 or data.get("calculation") in ("relax", "vc-relax", "md", "vc-md"):
        step_line = f"Steps:       {len(steps)}"
        if data.get("calculation") in ("relax", "vc-relax"):
            step_line += " (converged)" if data.get("converged") else " (not converged)"
        lines.append(step_line)

    if data.get("wall_time"):
        lines.append(f"Wall time:   {data['wall_time']}")

    present = sorted(key for key, value in data.items() if not _empty(value))
    lines.append("")
    lines.append("Sections:    " + ", ".join(present))
    return lines


def _build_parser():
    parser = argparse.ArgumentParser(
        prog=_prog(),
        description=f"{PROGRAM} Result Analyzer {PLUGIN_VERSION}: analyse {PROGRAM} "
        "pw.x output without opening a window.",
    )
    commands = parser.add_subparsers(dest="command", metavar="COMMAND")

    parse = commands.add_parser(
        "parse",
        help="read a pw.x output file and print a summary or its data",
        description=f"Read a pw.x output file from {PROGRAM} and print a summary, or with "
        "--json the parsed data the analysis windows use.",
    )
    parse.add_argument("file", help=f"{PROGRAM} pw.x output (.out, .log, .pwo)")
    parse.add_argument(
        "--json",
        action="store_true",
        help="print the parsed data as JSON instead of the summary",
    )
    parse.add_argument(
        "-s",
        "--section",
        action="append",
        metavar="NAME",
        help="with --json, only this top-level key (repeatable); "
        "the summary lists the keys present",
    )
    parse.add_argument(
        "-o",
        "--output",
        metavar="PATH",
        help="write to PATH instead of standard output",
    )
    parse.add_argument(
        "--indent", type=int, default=1, metavar="N", help="JSON indent (default 1)"
    )

    xyz = commands.add_parser(
        "xyz",
        help="write the final structure, or every ionic step, as XYZ",
        description="Write the final structure as XYZ in Angstrom, or with --all "
        "every ionic step as a multi-frame XYZ.",
    )
    xyz.add_argument("file", help=f"{PROGRAM} pw.x output (.out, .log, .pwo)")
    xyz.add_argument(
        "--all",
        action="store_true",
        help="every relaxation or MD step, one frame each with its energy in the comment line",
    )
    xyz.add_argument(
        "-o",
        "--output",
        metavar="PATH",
        help="write to PATH instead of standard output",
    )
    return parser


def _load(path):
    """Parse *path*, or report why not; returns (data, None) or (None, status)."""
    try:
        data = parse_file(path)
    except OSError as exc:
        print(f"Error: cannot read {path}: {exc}", file=sys.stderr)
        return None, 1
    if not _found_anything(data):
        print(f"Error: {path} does not look like {PROGRAM} output.", file=sys.stderr)
        return None, 1
    return data, None


def _write(args, text):
    """Write *text* to -o PATH or standard output; returns the exit status."""
    if args.output:
        try:
            with open(args.output, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(text + "\n")
        except OSError as exc:
            print(f"Error: cannot write {args.output}: {exc}", file=sys.stderr)
            return 1
    else:
        sys.stdout.write(text + "\n")
    return 0


def _jsonable(value):
    """*value* with every non-finite float (an overflowed field) as None, which JSON has."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    return value


def xyz_frame(atoms, coords, comment):
    """One XYZ frame; the comment is kept to a single line."""
    lines = [str(len(atoms)), " ".join(comment.splitlines())]
    lines += [
        f"{symbol:<2} {x:15.8f} {y:15.8f} {z:15.8f}"
        for symbol, (x, y, z) in zip(atoms, coords)
    ]
    return "\n".join(lines)


def trajectory_steps(data):
    """Return every ionic step with coordinates (from scan_steps, else structures)."""
    steps = [
        s for s in data.get("scan_steps") or [] if s.get("atoms") and s.get("coords")
    ]
    if steps:
        return steps
    return [
        s for s in data.get("structures") or [] if s.get("atoms") and s.get("coords")
    ]


def _step_comment(step, index):
    step_num = step.get("step", index)
    parts = [f"step {step_num}"]
    if step.get("energy_ry") is not None:
        parts.append(f"E = {step['energy_ry']:.8f} Ry")
    elif step.get("energy") is not None:
        parts.append(f"E = {step['energy']:.10f} Eh")
    if step.get("time_ps") is not None:
        parts.append(f"t = {step['time_ps']:.4f} ps")
    return "  ".join(parts)


def _xyz_command(args):
    data, status = _load(args.file)
    if data is None:
        return status
    name = os.path.basename(args.file)
    if args.all:
        steps = trajectory_steps(data)
        if not steps:
            print(f"Error: {name} has no ionic steps.", file=sys.stderr)
            return 1
        frames = [
            xyz_frame(s["atoms"], s["coords"], f"{name}  {_step_comment(s, i)}")
            for i, s in enumerate(steps, start=1)
        ]
    else:
        if not data.get("atoms") or not data.get("coords"):
            print(f"Error: {name} has no structure.", file=sys.stderr)
            return 1
        comment = name
        if data.get("final_energy_ry") is not None:
            comment += f"  E = {data['final_energy_ry']:.8f} Ry"
        frames = [xyz_frame(data["atoms"], data["coords"], comment)]
    return _write(args, "\n".join(frames))


def _parse_command(args):
    if args.section and not args.json:
        print("Error: --section needs --json.", file=sys.stderr)
        return 2
    data, status = _load(args.file)
    if data is None:
        return status
    if args.json:
        if args.section:
            missing = [name for name in args.section if name not in data]
            if missing:
                print(
                    f"Error: no section {', '.join(missing)}; "
                    f"available: {', '.join(sorted(data))}",
                    file=sys.stderr,
                )
                return 2
            data = {name: data[name] for name in args.section}
        text = json.dumps(
            _jsonable(data),
            indent=args.indent,
            ensure_ascii=False,
            default=str,
            allow_nan=False,
        )
    else:
        text = "\n".join(summary_lines(os.path.abspath(args.file), data))
    return _write(args, text)


def main(argv=None):
    """Run the command line with *argv* (default sys.argv[1:]); return the status."""
    parser = _build_parser()
    args = parser.parse_args(argv)
    commands = {"parse": _parse_command, "xyz": _xyz_command}
    try:
        if args.command in commands:
            status = commands[args.command](args)
            # Flush here: a closed pipe found at interpreter exit gives status 120.
            sys.stdout.flush()
            return status
    except OSError as exc:
        # The reader went away (``| head``): stop quietly, as other tools do.
        # Windows reports it as EINVAL.
        if not isinstance(exc, BrokenPipeError) and exc.errno != errno.EINVAL:
            raise
        try:
            fd = sys.stdout.fileno()
        except (AttributeError, OSError, ValueError):
            fd = None  # not a real file: nothing is flushed to it at exit
        if fd is not None:
            os.dup2(os.open(os.devnull, os.O_WRONLY), fd)
        return 1
    parser.print_help()
    return 2
