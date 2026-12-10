#!/usr/bin/env python3
"""Remove machine and user details from a Quantum ESPRESSO output before committing it.

Usage:
    python tools/sanitize_qe_output.py INPUT OUTPUT [--host NAME ...] [--strip-preamble]

Host names in MPI messages (``Host: name`` and ``[name:pid]``), any further
``--host`` names and absolute paths become neutral placeholders.
``--strip-preamble`` also drops whatever MPI printed before the program's
banner. The result is checked again, and the script fails if anything that
looks like a path or a host is left.
"""

import argparse
import re
import sys

_PATTERNS = (
    (re.compile(r"^(\s*Host:\s+)\S+", re.MULTILINE), r"\1localhost"),
    (re.compile(r"\[[A-Za-z0-9._-]+:(\d+)\]"), r"[localhost:\1]"),
    (re.compile(r"/(?:home|Users|root|scratch|work|tmp|mnt)/[^\s'\"]*"), "<path>"),
    (re.compile(r"[A-Za-z]:\\[^\s'\"]*"), "<path>"),
)

#: Left behind by nothing a clean output contains.
SUSPICIOUS = re.compile(
    r"/home/|/Users/|[A-Za-z]:\\|DESKTOP-|\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b"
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
        text = re.sub(re.escape(host), "localhost", text, flags=re.IGNORECASE)
    return text


def main(argv=None):
    """Sanitize one file; exit 1 if anything suspicious is left."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--host", action="append", default=[])
    parser.add_argument("--strip-preamble", action="store_true")
    args = parser.parse_args(argv)
    with open(args.input, encoding="utf-8", errors="replace") as f:
        text = sanitize(f.read(), args.host, args.strip_preamble)
    left = sorted({m.group(0) for m in SUSPICIOUS.finditer(text)})
    if left:
        print(f"{args.input}: still contains {left}", file=sys.stderr)
        return 1
    with open(args.output, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
