"""
tests/test_windows_round2_gif.py

A trajectory GIF keeps to a bounded number of frames: long runs are sampled
with a stride, short runs keep every step. Frame counts are worked out by
hand in the comments.
"""

import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_windows_round2_gif_parser")


def _load_traj_analysis():
    """traj_analysis calls matplotlib.use("QtAgg"); hide pyplot while it loads."""
    pyplot = sys.modules.pop("matplotlib.pyplot", None)
    try:
        return gui_harness.load_isolated("traj_analysis")
    finally:
        if pyplot is not None:
            sys.modules["matplotlib.pyplot"] = pyplot


T = _load_traj_analysis()
GIF = gui_harness.load_isolated("gif_export")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parsed(name):
    """A QEParser loaded with the sample *name*."""
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


class TestGifFrames(unittest.TestCase):
    def test_short_runs_keep_every_step(self):
        for n in (1, 2, 30, 500):
            self.assertEqual(GIF.gif_stride(n), 1)
            self.assertEqual(GIF.gif_frame_indices(n, 1), list(range(n)))

    def test_long_runs_are_strided_to_the_cap(self):
        # 20000 steps: stride ceil(19999 / 499) = 41; 0, 41, ..., 19967 is 488
        # frames, and the last step 19999 makes 489.
        self.assertEqual(GIF.MAX_GIF_FRAMES, 500)
        self.assertEqual(GIF.gif_stride(20000), 41)
        indices = GIF.gif_frame_indices(20000, 41)
        self.assertEqual(len(indices), 489)
        self.assertEqual(indices[:3], [0, 41, 82])
        self.assertEqual(indices[-2:], [19967, 19999])
        # 501 steps: stride 2 reaches 500, the last step, in 251 frames.
        self.assertEqual(GIF.gif_stride(501), 2)
        self.assertEqual(len(GIF.gif_frame_indices(501, 2)), 251)

    def test_no_frames_is_reported(self):
        if not GIF.HAS_PIL:
            self.skipTest("Pillow is not installed")
        with tempfile.TemporaryDirectory() as tmp, self.assertRaises(ValueError):
            GIF.encode_frames_to_gif([], os.path.join(tmp, "a.gif"), 10, False, False)

    def test_frames_from_a_generator(self):
        if not GIF.HAS_PIL:
            self.skipTest("Pillow is not installed")
        from PIL import Image

        colours = [(255, 0, 0), (0, 255, 0), (0, 0, 255)]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "a.gif")
            GIF.encode_frames_to_gif(
                (Image.new("RGB", (8, 8), c) for c in colours), path, 10, False, False
            )
            with Image.open(path) as gif:
                seen = []
                for i in range(gif.n_frames):
                    gif.seek(i)
                    seen.append(gif.convert("RGB").getpixel((4, 4)))
        self.assertEqual(seen, colours)


@unittest.skipUnless(
    os.path.isfile(os.path.join(SAMPLES, "si_md.out")), "no sample outputs"
)
class TestTrajectoryGifStride(unittest.TestCase):
    def setUp(self):
        figure = MagicMock()
        figure.add_subplot.return_value.plot.return_value = [MagicMock()]
        patcher = patch.object(T, "Figure", return_value=figure)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.steps = parsed("si_md.out").data["scan_steps"]

    def save(self, n_steps):
        plotter = MagicMock()
        plotter.screenshot.side_effect = lambda **kw: object()
        mw = types.SimpleNamespace(plotter=plotter)
        dlg = T.TrajectoryResultDialog(mw, self.steps, context=None)
        dlg.steps = (self.steps * (n_steps // len(self.steps) + 1))[:n_steps]
        positions = []
        dlg.slider.setValue = positions.append
        settings = MagicMock()
        settings.return_value.exec.return_value = settings.DialogCode.Accepted
        with (
            patch.object(T, "QDialog", settings),
            patch.object(
                T.QFileDialog, "getSaveFileName", return_value=("/tmp/never.gif", "")
            ),
            patch.object(T, "QMessageBox"),
            patch.object(T, "HAS_PIL", True),
            patch.object(T, "Image") as image,
            patch.object(T, "encode_frames_to_gif") as encode,
        ):
            image.fromarray.side_effect = lambda array: array
            dlg.save_gif()
        return positions, encode

    def test_long_run_is_sampled(self):
        # 1200 steps: stride ceil(1199 / 499) = 3; 0, 3, ..., 1197 is 400 frames,
        # and the last step 1199 makes 401.
        positions, encode = self.save(1200)
        frames = encode.call_args[0][0]
        self.assertEqual(len(frames), 401)
        self.assertEqual(positions[:3], [0, 3, 6])
        self.assertEqual(positions[400], 1199)

    def test_short_run_keeps_every_step(self):
        positions, encode = self.save(30)
        self.assertEqual(len(encode.call_args[0][0]), 30)
        self.assertEqual(positions[:30], list(range(30)))


if __name__ == "__main__":
    unittest.main()
