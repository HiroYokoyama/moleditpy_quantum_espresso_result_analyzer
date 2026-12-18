"""
tests/_samples.py

A sample-output folder with its gzipped files expanded.

Large outputs and pp.x grids are committed gzipped; the plugin reads them
uncompressed, so each test that needs them gets a copy of the folder in a
temporary directory with every ``*.gz`` expanded. The copies are made once
per test process and removed when it ends.
"""

import atexit
import gzip
import os
import shutil
import tempfile

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

_ROOT = []
_DONE = {}


def _root():
    if not _ROOT:
        path = tempfile.mkdtemp(prefix="qe_samples_")
        atexit.register(shutil.rmtree, path, True)
        _ROOT.append(path)
    return _ROOT[0]


def expanded(case):
    """The path of a copy of sample folder *case* with its ``.gz`` files expanded."""
    if case not in _DONE:
        source = os.path.join(SAMPLES, case)
        target = os.path.join(_root(), case)
        shutil.copytree(source, target)
        for folder, _dirs, names in os.walk(target):
            for name in names:
                if name.endswith(".gz"):
                    packed = os.path.join(folder, name)
                    with gzip.open(packed, "rb") as src, open(packed[:-3], "wb") as dst:
                        shutil.copyfileobj(src, dst)
                    os.remove(packed)
        _DONE[case] = target
    return _DONE[case]
