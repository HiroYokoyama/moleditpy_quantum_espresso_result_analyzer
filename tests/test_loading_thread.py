"""
tests/test_loading_thread.py
The load runs on a worker thread: the GUI thread keeps pumping events, Cancel
stops the parse part-way, errors reach the caller, the progress dialog is
closed exactly once and a second load cannot start inside the first.
"""

import os
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

M = gui_harness.load_isolated("loading")
P = load_standalone_parser()

_SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
with open(os.path.join(_SAMPLES, "au_scf.out"), encoding="utf-8") as _fh:
    OUT_TEXT = _fh.read()

#: Upper bound on any wait in these tests (s); none is reached when they pass.
_TIMEOUT = 10.0


def _big_md_text(copies):
    """si_md.out with its dynamics iterations 4 to 7 repeated *copies* times."""
    with open(os.path.join(_SAMPLES, "si_md.out"), encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    # Lines 512-915 hold iterations 4 to 7, up to the next "Entering Dynamics".
    assert lines[511].strip().startswith("Entering Dynamics")
    assert lines[915].strip().startswith("Entering Dynamics")
    return "\n".join(lines[:511] + lines[511:915] * copies + lines[915:])


class _Signal:
    def __init__(self):
        self._slots = []

    def connect(self, slot):
        self._slots.append(slot)

    def emit(self):
        for slot in list(self._slots):
            slot()


class FakeProgressDialog:
    """Counts what is done to it; ``on_label`` / ``on_value`` run test hooks."""

    instances = []
    on_label = None
    on_value = None

    def __init__(self, label, _cancel_text, _low, _high, _parent):
        self.labels = [label]
        self.values = []
        self.close_calls = 0
        self.delete_calls = 0
        self.canceled = _Signal()
        FakeProgressDialog.instances.append(self)

    def setWindowTitle(self, _title):
        pass

    def setWindowModality(self, _mode):
        pass

    def setMinimumDuration(self, _ms):
        pass

    def setAutoClose(self, _flag):
        pass

    def setAutoReset(self, _flag):
        pass

    def setLabelText(self, text):
        assert threading.current_thread() is threading.main_thread()
        self.labels.append(text)
        if FakeProgressDialog.on_label is not None:
            FakeProgressDialog.on_label(self, text)

    def setValue(self, value):
        assert threading.current_thread() is threading.main_thread()
        self.values.append(value)
        if FakeProgressDialog.on_value is not None:
            FakeProgressDialog.on_value(self, value)

    def hide(self):
        pass

    def close(self):
        self.close_calls += 1

    def deleteLater(self):
        self.delete_calls += 1


class _CountingApp:
    """Stands in for QApplication; counts event pumps."""

    pumps = 0

    @staticmethod
    def processEvents(*_args):
        _CountingApp.pumps += 1


class _ThreadCase(unittest.TestCase):
    def setUp(self):
        FakeProgressDialog.instances = []
        FakeProgressDialog.on_label = None
        FakeProgressDialog.on_value = None
        _CountingApp.pumps = 0
        for name, value in (
            ("QProgressDialog", FakeProgressDialog),
            ("QApplication", _CountingApp),
        ):
            patcher = patch.object(M, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.threads_before = set(threading.enumerate())
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)

    def tearDown(self):
        FakeProgressDialog.on_label = None
        FakeProgressDialog.on_value = None

    def write(self, name, text):
        path = os.path.join(self._tmp.name, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return path

    def assert_no_worker_left(self):
        left = [t for t in threading.enumerate() if t not in self.threads_before]
        self.assertEqual(left, [], "a load thread outlived load_qe_parser")

    @property
    def dialog(self):
        return FakeProgressDialog.instances[-1]


class TestTheParseRunsOnAWorker(_ThreadCase):
    def test_the_parser_is_built_on_another_thread_and_handed_over_finished(self):
        seen = {}

        class Recording(M.QEParser):
            def load_from_memory(self, *args, **kwargs):
                seen["thread"] = threading.current_thread()
                super().load_from_memory(*args, **kwargs)

        with patch.object(M, "QEParser", Recording):
            parser = M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assertIsNot(seen["thread"], threading.main_thread())
        self.assertFalse(seen["thread"].is_alive())
        # au_scf.out: "Program PWSCF v.7.4.1", "the Fermi energy is 15.6891 ev".
        self.assertEqual(parser.data.get("version"), "7.4.1")
        self.assertAlmostEqual(parser.data["fermi_energy_ev"], 15.6891)
        self.assert_no_worker_left()

    def test_events_are_pumped_while_the_worker_is_busy(self):
        release = threading.Event()
        pumps_while_busy = []

        def slow_read(path):
            release.wait(_TIMEOUT)
            pumps_while_busy.append(_CountingApp.pumps)
            return OUT_TEXT

        def count_then_release(*_args):
            _CountingApp.pumps += 1
            if _CountingApp.pumps >= 5:
                release.set()

        pump = patch.object(
            _CountingApp, "processEvents", staticmethod(count_then_release)
        )
        with patch.object(M, "read_qe_text", slow_read), pump:
            parser = M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assertIsNotNone(parser)
        # Five pumps happened while the worker was still reading the file.
        self.assertGreaterEqual(pumps_while_busy[0], 5)
        self.assert_no_worker_left()

    def test_every_parse_step_label_reaches_the_dialog_in_order(self):
        M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        steps = [f"{label}..." for _, label in M.QEParser.PARSE_STEPS]
        shown = [text for text in self.dialog.labels if text in steps]
        self.assertEqual(shown, steps)
        self.assertEqual(self.dialog.values[-1], 100)
        self.assertEqual(self.dialog.values, sorted(self.dialog.values))


class TestCancel(_ThreadCase):
    def test_cancel_during_a_step_stops_the_remaining_steps(self):
        resume = threading.Event()
        ran = []

        class Waiting(M.QEParser):
            def parse_structure(self):
                ran.append("parse_structure")
                resume.wait(_TIMEOUT)
                super().parse_structure()

            def parse_steps(self):
                ran.append("parse_steps")
                super().parse_steps()

        def cancel_at_structures(dlg, text):
            if text == "Reading structures...":
                dlg.canceled.emit()
                resume.set()

        FakeProgressDialog.on_label = cancel_at_structures
        with patch.object(M, "QEParser", Waiting):
            result = M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assertIsNone(result)
        self.assertEqual(ran, ["parse_structure"])
        self.assertLess(self.dialog.values[-1], 100)
        self.assert_no_worker_left()

    def test_cancel_while_reading_never_starts_the_parse(self):
        started = []

        class Never(M.QEParser):
            def load_from_memory(self, *args, **kwargs):
                started.append(True)

        def cancel_first(dlg, _value):
            dlg.canceled.emit()

        FakeProgressDialog.on_value = cancel_first
        with patch.object(M, "QEParser", Never):
            result = M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assertIsNone(result)
        self.assertEqual(started, [])

    def test_a_cancelled_dialog_is_not_updated_again(self):
        def cancel_once(dlg, _value):
            if len(dlg.values) == 1:
                dlg.canceled.emit()

        FakeProgressDialog.on_value = cancel_once
        M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        # Qt hides a cancelled dialog; a later setValue would show it again.
        self.assertEqual(self.dialog.values, [0])


class TestErrorsReachTheCaller(_ThreadCase):
    def test_a_parse_error_is_raised_on_the_calling_thread(self):
        class Broken(M.QEParser):
            def parse_steps(self):
                raise IndexError("list index out of range")

        caught = None
        with patch.object(M, "QEParser", Broken):
            try:
                M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
            except IndexError as exc:
                caught = exc
        self.assertEqual(str(caught), "list index out of range")
        # The traceback still shows where the worker failed.
        frames = []
        tb = caught.__traceback__
        while tb is not None:
            frames.append(tb.tb_frame.f_code.co_name)
            tb = tb.tb_next
        self.assertIn("parse_steps", frames)
        self.assert_no_worker_left()

    def test_a_read_error_is_raised_on_the_calling_thread(self):
        with self.assertRaises(OSError):
            M.load_qe_parser(os.path.join(self._tmp.name, "missing.out"), None)
        self.assert_no_worker_left()

    def test_memory_error_is_not_swallowed(self):
        def out_of_memory(_path):
            raise MemoryError()

        with patch.object(M, "read_qe_text", out_of_memory):
            with self.assertRaises(MemoryError):
                M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)

    def test_a_failure_in_the_gui_loop_waits_for_the_worker(self):
        def broken_pump(*_args):
            _CountingApp.pumps += 1
            if _CountingApp.pumps > 1:  # the first pump is the dialog's own
                raise RuntimeError("wrapped C/C++ object has been deleted")

        with patch.object(_CountingApp, "processEvents", staticmethod(broken_pump)):
            with self.assertRaises(RuntimeError):
                M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assert_no_worker_left()
        self.assertEqual(self.dialog.close_calls, 1)
        self.assertFalse(M.loading_in_progress())


class TestTheDialogIsClosedOnce(_ThreadCase):
    def assert_closed_once(self):
        self.assertEqual(self.dialog.close_calls, 1)
        self.assertEqual(self.dialog.delete_calls, 1)

    def test_after_a_load(self):
        M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assert_closed_once()

    def test_after_a_cancel(self):
        FakeProgressDialog.on_value = lambda dlg, _v: dlg.canceled.emit()
        M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assert_closed_once()

    def test_after_an_error(self):
        with self.assertRaises(OSError):
            M.load_qe_parser(os.path.join(self._tmp.name, "missing.out"), None)
        self.assert_closed_once()

    def test_closing_twice_closes_once(self):
        progress = M.LoadProgress(None, "pw.out")
        progress.close()
        progress.close()
        self.assert_closed_once()


class TestOneLoadAtATime(_ThreadCase):
    def test_a_load_started_inside_a_load_is_refused(self):
        inner = {}
        second = self.write("other.out", OUT_TEXT)

        def nested(_dlg, _value):
            if "error" not in inner:
                self.assertTrue(M.loading_in_progress())
                try:
                    M.load_qe_parser(second, None)
                except M.LoadBusy as exc:
                    inner["error"] = exc

        FakeProgressDialog.on_value = nested
        parser = M.load_qe_parser(self.write("pw.out", OUT_TEXT), None)
        self.assertIsNotNone(parser)
        self.assertIn("other.out", str(inner["error"]))
        self.assertFalse(M.loading_in_progress())

    def test_the_next_load_works_after_an_error(self):
        with self.assertRaises(OSError):
            M.load_qe_parser(os.path.join(self._tmp.name, "missing.out"), None)
        self.assertFalse(M.loading_in_progress())
        self.assertIsNotNone(M.load_qe_parser(self.write("pw.out", OUT_TEXT), None))


class TestWorkerWithoutAThread(_ThreadCase):
    """run_load(start_thread=False) drives the same hand-over synchronously."""

    def test_the_parser_is_returned(self):
        worker = M.LoadWorker(self.write("pw.out", OUT_TEXT))
        progress = M.LoadProgress(None, worker.path)
        parser = M.run_load(worker, progress, start_thread=False)
        self.assertEqual(parser.data.get("version"), "7.4.1")

    def test_a_cancel_set_before_the_run_returns_none(self):
        worker = M.LoadWorker(self.write("pw.out", OUT_TEXT))
        worker.cancel.set()
        progress = M.LoadProgress(None, worker.path)
        self.assertIsNone(M.run_load(worker, progress, start_thread=False))
        self.assertIsNone(worker.parser)
        self.assertIsNone(worker.error)

    def test_the_error_is_kept_then_raised(self):
        worker = M.LoadWorker(os.path.join(self._tmp.name, "missing.out"))
        worker.run()
        self.assertIsInstance(worker.error, OSError)
        with self.assertRaises(OSError):
            M.run_load(worker, M.LoadProgress(None, worker.path), start_thread=False)


class TestTheParserCanBeCancelledInsideLongSteps(unittest.TestCase):
    """The run-settings scan, the longest step, reports progress and honours a cancel."""

    @classmethod
    def setUpClass(cls):
        # 170 copies give about 69,000 lines, past the 65,536-line report interval.
        cls.text = _big_md_text(170)
        cls.iterations = cls.text.count("Entering Dynamics")

    def test_fractions_are_reported_inside_the_settings_scan(self):
        calls = []
        parser = P.QEParser()
        parser.load_from_memory(
            self.text,
            "pw.out",
            progress=lambda done, total, label: calls.append((done, label)),
        )
        self.assertEqual(len(parser.data["scan_steps"]), self.iterations)
        names = dict(P.QEParser.PARSE_STEPS)
        inside = {label for done, label in calls if done != int(done)}
        self.assertEqual(inside, {names["parse_settings"]})
        dones = [done for done, _ in calls]
        self.assertEqual(dones, sorted(dones))
        self.assertIsNone(parser._running_step)

    def test_a_cancel_inside_the_settings_scan_stops_the_parse(self):
        def cancel_inside(done, total, label):
            if done != int(done):
                raise P.ParseCancelled(label)

        parser = P.QEParser()
        with self.assertRaises(P.ParseCancelled) as ctx:
            parser.load_from_memory(self.text, "pw.out", progress=cancel_inside)
        self.assertEqual(str(ctx.exception), "Reading run settings")
        self.assertEqual(parser.data["settings"], [])
        self.assertIsNone(parser._running_step)


if __name__ == "__main__":
    unittest.main()
