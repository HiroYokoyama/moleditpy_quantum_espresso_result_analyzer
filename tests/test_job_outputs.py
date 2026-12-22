"""Every output of the reference jobs, read whole.

The jobs in sample_outputs/job_outputs were run for this suite with Quantum
ESPRESSO 7.0 and 7.4.1, failed ones included. Two checks cover each file: the main
results are read a second time straight from the text, and a digest of everything
the plugin's readers return is compared with expected.json, so a change in any
value shows up.

After an intended change, rewrite the digests and review the diff:
    python tests/test_job_outputs.py --update
"""

import importlib
import json
import math
import os
import re
import sys
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import _samples
from _parser_loader import load_standalone_parser

EXPECTED = os.path.join(HERE, "sample_outputs", "job_outputs", "expected.json")
#: Reader of each kind of post-processing file.
_READERS = {
    "pdos": "read_pdos",
    "dos": "read_dosx",
    "projwfc": "read_projwfc",
    "filband": "read_plot_file",
    "dyn": "read_dyn",
    "modes": "read_modes_file",
}
_CACHE = {}


def _folder():
    return _samples.expanded("job_outputs")


def _names():
    """Every file but the inputs, as version/name."""
    return sorted(
        f"{sub}/{name}"
        for sub in os.listdir(_folder())
        if os.path.isdir(os.path.join(_folder(), sub))
        for name in os.listdir(os.path.join(_folder(), sub))
        if not name.endswith(".in")
    )


def _path(name):
    return os.path.join(_folder(), *name.split("/"))


def _text(name):
    with open(_path(name), encoding="utf-8") as handle:
        return handle.read()


def _module(name):
    if "parser" not in _CACHE:
        _CACHE["parser"] = load_standalone_parser("job_outputs")
    package = _CACHE["parser"].__package__
    return importlib.import_module(f"{package}.{name}")


def _is_pw(name):
    return name.endswith(".out") and "Program PWSCF" in _text(name)


def _data(name):
    """What the plugin reads from *name*, as {key: value}, read once per run."""
    if name not in _CACHE:
        _CACHE[name] = _read(name)
    return _CACHE[name]


def _read(name):
    postproc = _module("postproc")
    data = {}
    if name.endswith(".out"):
        parser = _module("parser").QEParser()
        parser.load_from_memory(_text(name), os.path.basename(name))
        data = dict(parser.data)
        if _is_pw(name):
            data["band_gap"] = _module("bandgap").band_gap(parser.data)
    kind = postproc.detect_kind(_path(name))
    data["kind"] = kind
    if kind == "volumetric":
        volume = _module("volumetric").read(_path(name))
        data["volume"] = _module("volumetric").summary(volume)
    elif kind == "filband" and name.endswith(".out"):
        data["symmetry_of_bands"] = postproc.read_bands_symmetry(_path(name))
    elif kind == "dyn" and name.endswith(".out"):
        if "JOB DONE" in _text(name):
            data["values"] = postproc.read_dynmat_out(_path(name))
    elif kind == "dyn" and postproc.dynmat_writer(_path(name)):
        data["values"] = postproc.read_filout(_path(name))
    elif kind in _READERS:
        data["values"] = getattr(postproc, _READERS[kind])(_path(name))
    return data


def _leaves(value):
    """Every number and text inside nested *value*, in a fixed order."""
    if isinstance(value, dict):
        for key in sorted(value, key=str):
            yield str(key)
            yield from _leaves(value[key])
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _leaves(item)
    else:
        yield value


def _digest(value):
    """*value* itself when it is a scalar, else its size, sums and text checksum."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    total = size = 0.0
    words = []
    for leaf in _leaves(value):
        number = isinstance(leaf, (int, float)) and not isinstance(leaf, bool)
        if number and math.isfinite(leaf):
            total += leaf
            size += abs(leaf)
        else:
            words.append(str(leaf))
    return {
        "entries": len(value),
        "sum": round(total, 6),
        "abs_sum": round(size, 6),
        "text": zlib.crc32("\n".join(words).encode("utf-8")),
    }


def _digests(name):
    return {
        k: _digest(v) for k, v in _data(name).items() if v not in (None, [], {}, "")
    }


def _same(got, want):
    """Equal, allowing floating-point noise between platforms."""
    if isinstance(got, dict) and isinstance(want, dict):
        return got.keys() == want.keys() and all(_same(got[k], want[k]) for k in got)
    if isinstance(got, float) or isinstance(want, float):
        if not isinstance(got, (int, float)) or not isinstance(want, (int, float)):
            return False
        return math.isclose(got, want, rel_tol=1e-9, abs_tol=2e-6)
    return got == want


def _numbers(line):
    return [float(v) for v in re.findall(r"-?\d+\.\d+(?:[Ee][-+]?\d+)?", line)]


class TestDigests(unittest.TestCase):
    def test_nothing_the_readers_return_has_changed(self):
        with open(EXPECTED, encoding="utf-8") as handle:
            expected = json.load(handle)
        self.assertEqual(sorted(expected), _names())
        for name, want in expected.items():
            got = _digests(name)
            changed = [
                f"{key}: {want.get(key)} -> {got.get(key)}"
                for key in sorted(got.keys() | want.keys())
                if not _same(got.get(key), want.get(key))
            ]
            with self.subTest(output=name):
                self.assertEqual(changed, [])


class TestPwAgainstTheText(unittest.TestCase):
    """The main results of pw.x, read a second time without the parser."""

    def _runs(self):
        return [n for n in _names() if _is_pw(n)]

    def test_there_are_runs_of_both_versions(self):
        versions = {_data(n)["version"] for n in self._runs()}
        self.assertEqual(versions, {"7.0", "7.4.1"})

    def test_total_energy(self):
        for name in self._runs():
            found = re.findall(
                r"^!+ +total energy += +(-?\d+\.\d+)", _text(name), re.MULTILINE
            )
            got = _data(name).get("final_energy_ry")
            with self.subTest(output=name):
                self.assertEqual(got, float(found[-1]) if found else None)

    def test_fermi_energies(self):
        for name in self._runs():
            text = _text(name)
            two = re.findall(r"spin up/dw Fermi energies are +(\S+) +(\S+) ev", text)
            one = re.findall(r"the Fermi energy is +(\S+) ev", text)
            data = _data(name)
            with self.subTest(output=name):
                if two:
                    got = tuple(data["fermi_energies_ev"])
                    self.assertEqual(got, tuple(map(float, two[-1])))
                elif one:
                    self.assertEqual(data["fermi_energy_ev"], float(one[-1]))

    def test_band_edges(self):
        pattern = r"highest occupied, lowest unoccupied level \(ev\): +(\S+) +(\S+)"
        checked = 0
        for name in self._runs():
            found = re.findall(pattern, _text(name))
            if found:
                gap = _data(name)["band_gap"]
                homo, lumo = map(float, found[-1])
                with self.subTest(output=name):
                    self.assertAlmostEqual(gap["vbm"]["energy"], homo, delta=3e-4)
                    self.assertAlmostEqual(gap["cbm"]["energy"], lumo, delta=3e-4)
                checked += 1
        self.assertGreater(checked, 4)

    def test_magnetization(self):
        pattern = r"(total|absolute) magnetization += +(-?\d+\.\d+) Bohr"
        for name in self._runs():
            found = dict(re.findall(pattern, _text(name)))
            data = _data(name)
            for key, value in found.items():
                with self.subTest(output=name, key=key):
                    self.assertAlmostEqual(data[f"{key}_magnetization"], float(value))

    def test_forces(self):
        for name in self._runs():
            lines = re.findall(
                r"^ +atom +\d+ type +\d+ +force = .*", _text(name), re.MULTILINE
            )
            got = _data(name).get("forces_ry")
            with self.subTest(output=name):
                self.assertEqual(bool(got), bool(lines))
                if got:
                    want = [_numbers(line) for line in lines[: len(got)]]
                    last = _last_force_block(_text(name), len(got))
                    self.assertIn([list(map(float, f)) for f in got], (want, last))

    def test_termination(self):
        for name in self._runs():
            text = _text(name)
            status = _data(name)["termination_status"]
            with self.subTest(output=name):
                if "Error in routine" in text:
                    self.assertTrue(status.startswith("Error"), status)
                else:
                    self.assertIn("JOB DONE", text)
                    self.assertEqual(status, "Terminated normally")


def _last_force_block(text, count):
    """The total forces after the last "Forces acting on atoms" heading."""
    block = text.rsplit("Forces acting on atoms", 1)[-1]
    lines = re.findall(r"^ +atom +\d+ type +\d+ +force = .*", block, re.MULTILINE)
    return [_numbers(line) for line in lines[:count]]


class TestPostProcessing(unittest.TestCase):
    """The post-processing files against pw.x and against each other."""

    def _versions(self):
        return sorted({n.split("/")[0] for n in _names()})

    def _pairs(self, *names):
        """The folders that hold all of *names*, prefixed."""
        existing = set(_names())
        found = [
            [f"{v}/{n}" for n in names]
            for v in self._versions()
            if all(f"{v}/{n}" in existing for n in names)
        ]
        self.assertTrue(found, names)
        return found

    def _assert_same_bands(self, plotted, calculated):
        self.assertEqual(len(plotted), len(calculated))
        for a, b in zip(plotted, calculated):
            self.assertEqual(len(a), len(b))
            for x, y in zip(sorted(a), sorted(b)):
                self.assertAlmostEqual(x, y, delta=6e-4)

    def test_plotted_bands_are_those_of_pw(self):
        for plot, run, channel in (
            ("bn.bands", "bn_bands.out", "none"),
            ("fe_fd_1.bands", "fe_fd_bands.out", "up"),
            ("fe_fd_2.bands", "fe_fd_bands.out", "down"),
        ):
            for a, b in self._pairs(plot, run):
                with self.subTest(plot=a):
                    values = _data(a)["values"]["values"]
                    bands = _data(b)["bands"]["eigenvalues"][channel]
                    self._assert_same_bands(values, bands)
                    if channel != "none":
                        got = _module("postproc").bands_spin(_path(a))
                        self.assertEqual(got, channel)

    def test_projections_add_up_to_what_projwfc_prints(self):
        for name in _names():
            if _data(name)["kind"] != "projwfc":
                continue
            printed = re.findall(r"\|psi\|\^2 = *([\d.]+)", _text(name))
            weights = _data(name)["values"]["weights"]
            sums = [sum(band.values()) for k in weights for band in k]
            with self.subTest(output=name):
                self.assertEqual(len(sums), len(printed))
                for got, want in zip(sums, printed):
                    self.assertAlmostEqual(got, float(want), delta=0.015)

    def test_the_dos_integrates_to_the_states_dos_x_counted(self):
        for name in _names():
            if _data(name)["kind"] != "dos":
                continue
            values = _data(name)["values"]
            energies = values["energies"]
            total = [sum(row) for row in zip(*values["dos"].values())]
            area = sum(
                (total[i] + total[i + 1]) / 2 * (energies[i + 1] - energies[i])
                for i in range(len(energies) - 1)
            )
            counted = _numbers(_text(name).strip().splitlines()[-1])[-1]
            with self.subTest(output=name):
                self.assertAlmostEqual(area, counted, delta=0.02)

    def test_the_spin_density_holds_the_fixed_moment(self):
        for (name,) in self._pairs("o2_spin.cube"):
            volumetric = _module("volumetric")
            volume = volumetric.read(_path(name))
            self.assertAlmostEqual(volumetric.electrons(volume), 2.0, delta=1e-3)

    def test_phonons_are_those_ph_x_printed(self):
        for out, dyn in self._pairs("cbn_ph.out", "cbn.dynG"):
            pattern = r"freq \( +\d+\) = +(\S+) \[THz\] = +(\S+) \[cm-1\]"
            want = [tuple(map(float, m)) for m in re.findall(pattern, _text(out))]
            got = [(m["thz"], m["cm1"]) for m in _data(dyn)["values"]["modes"]]
            self.assertEqual(got, want)

    def test_the_sum_rule_leaves_three_acoustic_modes_at_zero(self):
        for (name,) in self._pairs("cbn_dynmat.out"):
            if "JOB DONE" not in _text(name):
                continue
            modes = _data(name)["values"]["modes"]
            for mode in modes[:3]:
                self.assertAlmostEqual(mode["cm1"], 0.0, delta=0.05)
            self.assertGreater(modes[5]["cm1"], modes[4]["cm1"] + 200)

    def test_spin_orbit_projections_keep_their_j(self):
        for name, _out in self._pairs("auh_soc.pdos_tot", "auh_soc.out"):
            projections = _data(name)["values"]["projections"]
            self.assertEqual(
                [(p["l"], p["j"]) for p in projections],
                [
                    ("s", 0.5),
                    ("p", 1.5),
                    ("p", 0.5),
                    ("d", 2.5),
                    ("d", 1.5),
                    ("s", 0.5),
                ],
            )

    def test_two_fermi_energies_reach_the_dos(self):
        for run, dos in self._pairs("o2_two_fermi.out", "o2_two_fermi.dos"):
            spins = _data(dos)["values"]["fermi_spin"]
            data = _data(run)
            for spin, level in zip(("up", "down"), data["fermi_energies_ev"]):
                self.assertAlmostEqual(spins[spin], level, delta=1e-3)


def _update():
    digests = {name: _digests(name) for name in _names()}
    with open(EXPECTED, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(digests, handle, indent=1, sort_keys=True, ensure_ascii=False)
        handle.write("\n")


if __name__ == "__main__":
    if "--update" in sys.argv:
        _update()
    else:
        unittest.main()
