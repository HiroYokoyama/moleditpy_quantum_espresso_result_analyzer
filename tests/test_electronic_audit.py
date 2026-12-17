"""Band gap of a spin-polarized run whose band edges lie in different spin channels."""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

GAP = gui_harness.load_isolated("bandgap")
BANDS = gui_harness.load_isolated("bands_analysis")


def spin_run():
    """Two k points; values chosen so every gap below can be read off by hand.

    up:   VBM 0.0 (k0), CBM 2.0 (k1): indirect 2.0; vertical gaps 3.0, 3.0.
    down: VBM -0.5 (k1), CBM 1.0 (k0): indirect 1.5; vertical gaps 3.0, 2.3.
    Overall: VBM 0.0 (up, k0), CBM 1.0 (down, k0): 1.0 eV at one k point,
    but between spins; the smallest same-spin vertical gap is 2.3 (down, k1).
    """
    return {
        "fermi_energy_ev": 0.5,
        "bands": {
            "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
            "eigenvalues": {
                "up": [[0.0, 3.0], [-1.0, 2.0]],
                "down": [[-2.0, 1.0], [-0.5, 1.8]],
            },
        },
    }


class TestSpinFlipGap(unittest.TestCase):
    def test_edges_in_different_channels_are_not_a_direct_gap(self):
        gap = GAP.band_gap(spin_run())
        self.assertAlmostEqual(gap["gap"], 1.0, places=12)
        self.assertEqual(gap["vbm"]["k_index"], gap["cbm"]["k_index"])
        self.assertTrue(gap["spin_flip"])
        self.assertFalse(gap["direct"])
        self.assertEqual(GAP.gap_kind(gap), "spin-flip")

    def test_smallest_same_spin_direct_gap(self):
        direct = GAP.band_gap(spin_run())["direct_gap"]
        self.assertAlmostEqual(direct["gap"], 2.3, places=12)
        self.assertEqual(direct["k_index"], 1)
        self.assertEqual(direct["channel"], "down")

    def test_properties_rows(self):
        rows = dict(GAP.gap_rows(spin_run()))
        self.assertIn("spin-flip", rows["Band gap"])
        self.assertNotIn("(direct)", rows["Band gap"])
        self.assertTrue(rows["Smallest direct gap"].startswith("2.3000 eV"))
        self.assertTrue(rows["Smallest direct gap"].endswith("spin down"))
        self.assertEqual(rows["Band gap (spin up)"], "2.0000 eV (indirect)")
        self.assertEqual(rows["Band gap (spin down)"], "1.5000 eV (indirect)")

    def test_bands_window_line(self):
        text = BANDS.gap_text(GAP.band_gap(spin_run()))
        self.assertEqual(
            text,
            "Band gap: 1.0000 eV (spin-flip), smallest direct gap 2.3000 eV (spin down)",
        )

    def test_same_channel_edges_keep_direct(self):
        data = spin_run()
        # Lower the up CBM at k0 below the down one: both edges up, at k0.
        data["bands"]["eigenvalues"]["up"][0][1] = 0.8
        gap = GAP.band_gap(data)
        self.assertFalse(gap["spin_flip"])
        self.assertTrue(gap["direct"])
        self.assertAlmostEqual(gap["gap"], 0.8, places=12)
        self.assertEqual(GAP.gap_kind(gap), "direct")

    def test_unpolarized_run_unchanged(self):
        data = {
            "fermi_energy_ev": 0.5,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
                "eigenvalues": {"none": [[0.0, 3.0], [-1.0, 2.0]]},
            },
        }
        gap = GAP.band_gap(data)
        self.assertFalse(gap["spin_flip"])
        self.assertFalse(gap["direct"])
        self.assertAlmostEqual(gap["gap"], 2.0, places=12)
        self.assertAlmostEqual(gap["direct_gap"]["gap"], 3.0, places=12)
        self.assertEqual(gap["direct_gap"]["channel"], "none")
        self.assertNotIn("spin", dict(GAP.gap_rows(data))["Smallest direct gap"])


if __name__ == "__main__":
    unittest.main()


class TestSpinFlipGapRealOutput(unittest.TestCase):
    """Triplet O2 (pw.x 7.4.1, nspin = 2, fixed occupations): the highest
    occupied level is a spin-up pi*, the lowest empty one a spin-down pi*."""

    @classmethod
    def setUpClass(cls):
        from _parser_loader import load_standalone_parser

        parser = load_standalone_parser("qe_o2_parser").QEParser()
        path = os.path.join(
            os.path.dirname(__file__), "sample_outputs", "o2_triplet_scf.out"
        )
        with open(path, encoding="utf-8") as f:
            parser.load_from_memory(f.read(), "o2_triplet_scf.out")
        cls.data = parser.data

    def test_gap_is_the_one_pw_x_prints(self):
        # "highest occupied, lowest unoccupied level (ev):    -4.7421   -2.7068"
        self.assertEqual(self.data["homo_ev"], -4.7421)
        self.assertEqual(self.data["lumo_ev"], -2.7068)
        gap = GAP.band_gap(self.data)
        self.assertAlmostEqual(gap["gap"], -2.7068 + 4.7421, places=9)
        self.assertEqual(gap["vbm"]["channel"], "up")
        self.assertEqual(gap["cbm"]["channel"], "down")

    def test_not_called_direct(self):
        gap = GAP.band_gap(self.data)
        self.assertTrue(gap["spin_flip"])
        self.assertFalse(gap["direct"])
        self.assertEqual(GAP.gap_kind(gap), "spin-flip")

    def test_same_spin_gaps(self):
        gap = GAP.band_gap(self.data)
        self.assertAlmostEqual(gap["channels"]["up"]["gap"], -0.5186 + 4.7421, places=9)
        self.assertAlmostEqual(
            gap["channels"]["down"]["gap"], -2.7068 + 11.0723, places=9
        )
        self.assertAlmostEqual(gap["direct_gap"]["gap"], 4.2235, places=9)
        self.assertEqual(gap["direct_gap"]["channel"], "up")
        rows = dict(GAP.gap_rows(self.data))
        self.assertIn("spin-flip", rows["Band gap"])
        self.assertTrue(rows["Smallest direct gap"].startswith("4.2235 eV"))
