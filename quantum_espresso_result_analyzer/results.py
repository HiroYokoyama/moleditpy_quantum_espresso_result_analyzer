"""Plain helpers the hub and the result windows share; no Qt or matplotlib here."""

import math


def _angle(u, v):
    dot = sum(x * y for x, y in zip(u, v))
    cos = dot / (math.hypot(*u) * math.hypot(*v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def cell_parameters(lattice):
    """{a, b, c, alpha, beta, gamma, volume} of a 3x3 cell, or None."""
    if not lattice or len(lattice) != 3:
        return None
    a, b, c = lattice
    lengths = [math.hypot(*v) for v in (a, b, c)]
    if min(lengths) <= 0:
        return None
    cross = [
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    ]
    return {
        "a": lengths[0],
        "b": lengths[1],
        "c": lengths[2],
        "alpha": _angle(b, c),
        "beta": _angle(a, c),
        "gamma": _angle(a, b),
        "volume": abs(sum(a[k] * cross[k] for k in range(3))),
    }


def cell_rows(steps):
    """One dict per step with a cell: step number plus the COLUMNS values."""
    rows = []
    for n, step in enumerate(steps, start=1):
        params = cell_parameters(step.get("lattice"))
        if params is None:
            continue
        params["step"] = n
        params["pressure"] = step.get("pressure_kbar")
        rows.append(params)
    return rows


def cell_changes(steps):
    """Whether the cell differs between the first and the last step."""
    rows = cell_rows(steps)
    if len(rows) < 2:
        return False
    first, last = rows[0], rows[-1]
    # The angles too: a pure shear keeps a, b, c and the volume.
    keys = ("a", "b", "c", "alpha", "beta", "gamma", "volume")
    return any(abs(first[k] - last[k]) > 1e-6 for k in keys)


def dos_available(data):
    """Whether the eigenvalues come with one weight per k point of an SCF grid."""
    bands = data.get("bands")
    weights = data.get("kpoint_list") or []
    # A bands run's weights are only the path's spacing; an nscf grid's are real.
    if not bands or data.get("calculation") == "bands":
        return False
    finite = any(
        math.isfinite(v)
        for per_k in bands["eigenvalues"].values()
        for values in per_k
        for v in values
    )
    if not finite:
        return False
    return all(
        len(per_k) == len(weights) for per_k in bands["eigenvalues"].values() if per_k
    )
