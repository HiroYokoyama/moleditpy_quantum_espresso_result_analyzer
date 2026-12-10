"""
tests/test_fixture_privacy.py

Sample outputs must not carry the machine, the user or a path, and the
sanitizer that prepares them must remove what Quantum ESPRESSO and MPI print.
"""

import importlib.util
import os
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
                with open(os.path.join(folder, name), encoding="utf-8") as f:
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


if __name__ == "__main__":
    unittest.main()
