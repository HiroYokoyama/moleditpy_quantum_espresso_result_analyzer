"""settings.json: one window's save must never lose the others' settings (issue #16, G12)."""

import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness  # noqa: E402

S = gui_harness.load_isolated("settings")


class TestCorruptSettings(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = os.path.join(self.tmp.name, "settings.json")

    def test_merge_keeps_other_sections(self):
        S.save_section(self.path, "force_settings", {"a": 1})
        S.save_section(self.path, "md_settings", {"b": 2})
        with open(self.path, encoding="utf-8") as f:
            self.assertEqual(json.load(f), {"force_settings": {"a": 1}, "md_settings": {"b": 2}})

    def test_truncated_file_kept_aside(self):
        text = '{"force_settings": {"a": 1}, "traj_settings": {"c'
        with open(self.path, "w", encoding="utf-8") as f:
            f.write(text)
        with self.assertLogs(level="WARNING"):
            self.assertTrue(S.save_section(self.path, "md_settings", {"b": 2}))
        with open(self.path + ".bad", encoding="utf-8") as f:
            self.assertEqual(f.read(), text)
        with open(self.path, encoding="utf-8") as f:
            self.assertEqual(json.load(f), {"md_settings": {"b": 2}})

    def test_unreadable_file_not_overwritten(self):
        os.mkdir(self.path)  # opening a directory fails with an OSError
        with self.assertLogs(level="WARNING"):
            self.assertFalse(S.save_section(self.path, "md_settings", {"b": 2}))
        self.assertTrue(os.path.isdir(self.path))


if __name__ == "__main__":
    unittest.main()
