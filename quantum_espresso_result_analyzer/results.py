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


def md_rows(steps):
    """One dict per MD step that pw.x printed its thermodynamics for.

    Keys: step, time_ps, temperature_k, ekin_ry, energy_ry (the SCF total
    energy, the potential energy of the ions) and constant_ry (pw.x's
    "Ekin + Etot (const)", conserved by plain Verlet dynamics).
    """
    rows = []
    for n, step in enumerate(steps, start=1):
        if step.get("temperature_k") is None and step.get("constant_ry") is None:
            continue
        rows.append(
            {
                "step": n,
                "time_ps": step.get("time_ps"),
                "temperature_k": step.get("temperature_k"),
                "ekin_ry": step.get("ekin_ry"),
                "energy_ry": step.get("energy_ry"),
                "constant_ry": step.get("constant_ry"),
            }
        )
    return rows


def md_available(steps):
    """Whether an MD run has two or more steps to plot."""
    return len(md_rows(steps)) >= 2


def drift_per_ps(rows, key="constant_ry"):
    """Least-squares slope of *key* against time, Ry per ps, or None."""
    points = [
        (r["time_ps"], r[key])
        for r in rows
        if r.get("time_ps") is not None and r.get(key) is not None
    ]
    if len(points) < 2:
        return None
    n = len(points)
    mean_t = sum(t for t, _ in points) / n
    mean_e = sum(e for _, e in points) / n
    spread = sum((t - mean_t) ** 2 for t, _ in points)
    if spread <= 0:
        return None
    return sum((t - mean_t) * (e - mean_e) for t, e in points) / spread


def mean_of(rows, key, skip=0):
    """The mean of *key* over the rows after the first *skip*, or None."""
    values = [r[key] for r in rows[skip:] if r.get(key) is not None]
    return sum(values) / len(values) if values else None
