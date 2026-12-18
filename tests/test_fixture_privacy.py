"""
tests/test_fixture_privacy.py

Sample outputs must not carry the machine, the user or a path, and the
sanitizer that prepares them must remove what Quantum ESPRESSO and MPI print.
"""

import gzip
import importlib.util
import os
import tempfile
import unittest

_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs")

_spec = importlib.util.spec_from_file_location(
    "sanitize_qe_output", os.path.join(_ROOT, "tools", "sanitize_qe_output.py")
)
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)


class TestSamplesAreClean(unittest.TestCase):
    def test_no_path_host_or_address(self):
        for folder, _dirs, names in os.walk(_SAMPLES):
            for name in sorted(names):
                path = os.path.join(folder, name)
                if name.endswith(".gz"):
                    with gzip.open(path, "rt", encoding="utf-8") as f:
                        text = f.read()
                else:
                    with open(path, encoding="utf-8") as f:
                        text = f.read()
                self.assertIsNone(S.SUSPICIOUS.search(text), name)


class TestSanitizer(unittest.TestCase):
    def test_mpi_host_lines(self):
        text = "Host:      node-17\n[node-17:4242] 3 more processes\n"
        out = S.sanitize(text)
        self.assertEqual(
            out, "Host:      localhost\n[localhost:4242] 3 more processes\n"
        )

    def test_named_host_and_paths(self):
        text = (
            "     Reading input from /home/someone/run/job.in\n"
            "     pseudo_dir C:\\Users\\someone\\pseudo\n"
            "     running on lab-machine\n"
        )
        out = S.sanitize(text, hosts=["lab-machine"])
        self.assertNotIn("someone", out)
        self.assertNotIn("lab-machine", out)
        self.assertEqual(out.count("<path>"), 2)

    def test_preamble_is_dropped_on_request(self):
        text = "MPI warning\nHost: x\n\n     Program PWSCF v.7.4.1 starts on\n"
        out = S.sanitize(text, strip_preamble=True)
        self.assertTrue(out.lstrip().startswith("Program PWSCF"))

    def test_main_refuses_to_write_what_it_cannot_clean(self):
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(tmp, "in.out")
            dst = os.path.join(tmp, "out.out")
            with open(src, "w", encoding="utf-8") as f:
                f.write("server at 10.0.0.5\n")
            self.assertEqual(S.main([src, dst]), 1)
            self.assertFalse(os.path.exists(dst))
            with open(src, "w", encoding="utf-8") as f:
                f.write("Host:      node\n")
            self.assertEqual(S.main([src, dst]), 0)
            self.assertTrue(os.path.exists(dst))


class TestSanitizerCoversClusters(unittest.TestCase):
    """Cluster file systems and fully qualified host names were let through."""

    def test_cluster_paths(self):
        for line in (
            "     Reading input from /lustre/projects/someone/si_scf.in\n",
            "     pseudo_dir = /gpfs/fs1/u/someone/pseudo/\n",
            "     outdir = /data/someone/qe/si\n",
        ):
            with self.subTest(line=line):
                out = S.sanitize(line)
                self.assertNotIn("someone", out)
                self.assertIn("<path>", out)

    def test_fully_qualified_host_is_reported(self):
        self.assertIsNotNone(
            S.SUSPICIOUS.search("srun: node042.hpc.example-univ.ac.jp")
        )

    def test_output_text_is_left_alone(self):
        text = (
            "     Writing config-only to output data dir ./tmp/si.save/ :\n"
            "     Forces acting on atoms (cartesian axes, Ry/au):\n"
            "     site n.     atom                  positions (alat units)\n"
            "     k points (cart. coord. in units 2pi/alat)\n"
            "     http://www.quantum-espresso.org/quote\n"
            "     PseudoPot. # 1 for Si read from file:\n"
            "     ./Si.pbe-n-rrkjus_psl.1.0.0.upf\n"
        )
        self.assertEqual(S.sanitize(text), text)
        self.assertIsNone(S.SUSPICIOUS.search(text))


class TestHostNamesAreWholeWords(unittest.TestCase):
    """--host was a case-insensitive substring replace: --host si erased every Si."""

    def test_whole_words_only(self):
        out = S.sanitize("running on node1 beside node12\n", hosts=["node1"])
        self.assertEqual(out, "running on localhost beside node12\n")

    def test_a_word_of_the_output_is_refused(self):
        sample = os.path.join(_SAMPLES, "si_scf.out")
        with tempfile.TemporaryDirectory() as tmp:
            dst = os.path.join(tmp, "out.out")
            for host in ("si", "atom", "total"):
                with self.subTest(host=host):
                    self.assertEqual(S.main([sample, dst, "--host", host]), 1)
                    self.assertFalse(os.path.exists(dst))
            self.assertEqual(S.main([sample, dst, "--host", "lab-machine"]), 0)
            with open(dst, encoding="utf-8") as f, open(sample, encoding="utf-8") as g:
                self.assertEqual(f.read(), g.read())


if __name__ == "__main__":
    unittest.main()
