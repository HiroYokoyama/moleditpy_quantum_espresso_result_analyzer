"""Every post-processing window, driven with real Qt offscreen (skipped without it)."""

import os
import subprocess
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))


class TestPostprocWindows(unittest.TestCase):
    def test_every_window_and_control(self):
        env = dict(os.environ, QT_QPA_PLATFORM="offscreen")
        result = subprocess.run(
            [sys.executable, os.path.join(HERE, "postproc_window_driver.py")],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=env,
            timeout=900,
            check=False,
        )
        if result.returncode == 77:
            self.skipTest("PySide6, matplotlib or numpy is not installed")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr[-3000:])


if __name__ == "__main__":
    unittest.main()
