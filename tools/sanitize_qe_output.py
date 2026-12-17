#!/usr/bin/env python3
"""Remove machine and user details from a Quantum ESPRESSO output before committing it.

Usage:
    python tools/sanitize_qe_output.py INPUT OUTPUT [--host NAME ...] [--strip-preamble]

Host names in MPI messages (``Host: name`` and ``[name:pid]``), any further
``--host`` names (whole words) and absolute paths become neutral
placeholders. A ``--host`` name that changes what the plugin's parser reads
(``si``, ``atom``, ``total``: words of the output itself) is refused.
``--strip-preamble`` also drops whatever MPI printed before the program's
banner. The result is checked again, and the script fails if anything that
looks like a path or a host is left.
"""

import argparse
import importlib
import json
import os
import re
import sys
import types

_PATTERNS = (
    (re.compile(r"^(\s*Host:\s+)\S+", re.MULTILINE), r"\1localhost"),
    (re.compile(r"\[[A-Za-z0-9._-]+:(\d+)\]"), r"[localhost:\1]"),
    # Any absolute path of two or more parts (/lustre/..., /gpfs/..., /data/...),
    # not a relative ./tmp/ nor a unit such as Ry/Bohr or a URL.
    (re.compile(r"(?<![\w.:<>/~-])/(?:[\w.+-]+/)+[\w.+-]*"), "<path>"),
    (re.compile(r"[A-Za-z]:\\[^\s'\"]*"), "<path>"),
)

#: Left behind by nothing a clean output contains.
SUSPICIOUS = re.compile(
    r"/home/|/Users/|[A-Za-z]:\\|DESKTOP-|\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b"
    # A fully qualified host name, e.g. node042.hpc.example-univ.ac.jp
    r"|\b(?:[a-z][a-z0-9-]*\.){3,}[a-z]{2,6}\b"
)


_BANNER = re.compile(r"^\s*Program \w+ v\.", re.MULTILINE)


def sanitize(text, hosts=(), strip_preamble=False):
    """The sanitized text."""
    if strip_preamble:
        match = _BANNER.search(text)
        if match:
            text = "\n" + text[match.start() :]
    for pattern, replacement in _PATTERNS:
        text = pattern.sub(replacement, text)
    for host in hosts:
        text = re.sub(
            rf"(?<![A-Za-z0-9_.-]){re.escape(host)}(?![A-Za-z0-9_-])",
            "localhost",
            text,
            flags=re.IGNORECASE,
        )
    return text


def _parsed(text):
    """What the plugin's parser reads from *text*, as comparable JSON."""
    pkg_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "quantum_espresso_result_analyzer",
    )
    name = "_sanitize_qe_output_pkg"
    if name not in sys.modules:
        pkg = types.ModuleType(name)
        pkg.__path__ = [pkg_dir]
        sys.modules[name] = pkg
    parser = importlib.import_module(f"{name}.parser").QEParser()
    parser.load_from_memory(text, "output.out")
    return json.dumps(parser.data, sort_keys=True, default=str)


def hosts_that_change_the_data(text, hosts, strip_preamble=False):
    """The --host names whose replacement alters what the parser reads."""
    reference = _parsed(sanitize(text, (), strip_preamble))
    return [
        host
        for host in hosts
        if _parsed(sanitize(text, [host], strip_preamble)) != reference
    ]


def main(argv=None):
    """Sanitize one file; exit 1 if anything suspicious is left."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--host", action="append", default=[])
    parser.add_argument("--strip-preamble", action="store_true")
    args = parser.parse_args(argv)
    with open(args.input, encoding="utf-8", errors="replace") as f:
        raw = f.read()
    damaging = hosts_that_change_the_data(raw, args.host, args.strip_preamble)
    if damaging:
        print(
            f"{args.input}: --host {', '.join(damaging)} would change the parsed "
            "results (a word of the output itself); edit that name out by hand",
            file=sys.stderr,
        )
        return 1
    text = sanitize(raw, args.host, args.strip_preamble)
    left = sorted({m.group(0) for m in SUSPICIOUS.finditer(text)})
    if left:
        print(f"{args.input}: still contains {left}", file=sys.stderr)
        return 1
    with open(args.output, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
