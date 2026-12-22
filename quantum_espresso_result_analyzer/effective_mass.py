"""Effective masses at the band edges, from the curvature of the band along the path.

m* / m_e = (hbar^2 / m_e) / (d^2E/dk^2), with hbar^2 / m_e = 7.6199682 eV
Angstrom^2. Around the VBM and the CBM a parabola E = c0 + c1 d + c2 d^2
is fitted to the edge point and the next two points of the path on each
side, d being the distance along the path in 1/Angstrom; each side is one
direction. The value therefore depends on the spacing of the path: the
points must lie in the parabolic part of the band, within some tens of meV
of the edge. The mass of a hole is given positive (the band curves down).

A point where the path jumps, or a degenerate edge (two bands touching),
is handled as it is: the band index of the edge is followed, which at a
degeneracy is the upper (VBM) or lower (CBM) of the touching bands.
"""

import math

from .constants import BOHR_TO_ANGSTROM

#: hbar^2 / m_e in eV Angstrom^2.
HBAR2_OVER_ME = 7.6199682

#: Points on each side of the edge used for the fit (the edge itself is added).
FIT_POINTS = 2

#: A direction whose fitted points span more than this (eV) is flagged: the
#: path is too coarse for the parabolic part of the band.
NONPARABOLIC_EV = 0.25


def _kdist(a, b, scale):
    return math.dist(a, b) * scale


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def _side(kpoints, values, edge, step, jumps, scale):
    """[(d, E)] from the edge point along the path in direction *step* (+1 / -1)."""
    out = [(0.0, values[edge])]
    d = 0.0
    i = edge
    while len(out) <= FIT_POINTS:
        j = i + step
        if j < 0 or j >= len(kpoints):
            break
        # A jump lies between point p and p + 1 when p is in *jumps*.
        if min(i, j) in jumps or not math.isfinite(values[j]):
            break
        gap = _kdist(kpoints[i], kpoints[j], scale)
        if gap < 1e-9:  # a repeated point (end of one segment, start of the next)
            i = j
            continue
        d += gap
        out.append((d, values[j]))
        i = j
    return out


def _fit(points):
    """(c2, spread) of E = c0 + c1 d + c2 d^2 through *points*; None if under 3."""
    if len(points) < 3:
        return None
    # Normal equations of the 3-parameter least squares, solved by Cramer's rule.
    s = [sum(d**p for d, _e in points) for p in range(5)]
    t = [sum(e * d**p for d, e in points) for p in range(3)]
    m = [[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]]

    def det(a):
        return (
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        )

    full = det(m)
    if abs(full) < 1e-30:
        return None
    m2 = [row[:2] + [t[i]] for i, row in enumerate(m)]
    energies = [e for _d, e in points]
    return det(m2) / full, max(energies) - min(energies)


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def edge_masses(kpoints, band_values, edge, scale, jumps=(), hole=False):
    """[{"direction": +1/-1, "mass": m*/m_e, "points", "spread_ev", "to_index",
    "reliable"}] at one edge.

    *kpoints* are Cartesian, *scale* turns their unit into 1/Angstrom.
    """
    out = []
    for step in (-1, 1):
        points = _side(kpoints, band_values, edge, step, set(jumps), scale)
        fit = _fit(points)
        if fit is None:
            continue
        c2, spread = fit
        curvature = 2.0 * c2
        if abs(curvature) < 1e-9:
            mass = math.inf
        else:
            mass = HBAR2_OVER_ME / curvature
            if hole:
                mass = -mass
        out.append(
            {
                "direction": step,
                "mass": mass,
                "points": len(points),
                "spread_ev": spread,
                "to_index": edge + step * (len(points) - 1),
                # A negative mass: the band is not at its extremum along this
                # direction (the true edge lies between two path points).
                "reliable": 0 < mass < math.inf and spread <= NONPARABOLIC_EV,
            }
        )
    return out


def masses(data, view, jumps=()):
    """Effective masses at the VBM and CBM found along the band path *view*.

    *view* is the bands dict of a ``bands`` run, with k points in
    2 pi / alat (as pw.x prints them); the edges are those of
    the path itself, which for a path through the true extrema are the
    run's. Returns {"vbm": [...], "cbm": [...], "gap": band_gap of the
    path} (see ``edge_masses``), or None for a metal, no path or no lattice.
    """
    from .bandgap import band_gap  # pylint: disable=import-outside-toplevel

    gap = band_gap(dict(data, bands=view))
    if not gap or gap.get("metal") or not gap.get("vbm") or not gap.get("cbm"):
        return None
    alat_bohr = data.get("alat_bohr")
    if not alat_bohr:
        return None
    alat = alat_bohr * BOHR_TO_ANGSTROM
    scale = 2.0 * math.pi / alat
    kpoints = view["kpoints"]
    if len(kpoints) < 3:
        return None
    out = {"gap": gap}
    for key, hole in (("vbm", True), ("cbm", False)):
        edge = gap[key]
        per_k = view["eigenvalues"].get(edge["channel"])
        if not per_k or edge["k_index"] >= len(per_k):
            return None
        # A k point with fewer bands than the others has no value here.
        band = [
            row[edge["band"]] if edge["band"] < len(row) else math.nan for row in per_k
        ]
        out[key] = edge_masses(kpoints, band, edge["k_index"], scale, jumps, hole)
    return out
