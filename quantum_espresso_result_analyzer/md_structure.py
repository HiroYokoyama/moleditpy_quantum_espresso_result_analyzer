"""Radial distribution function and mean squared displacement of an MD run.

Both read the positions pw.x prints after every MD step (calculation='md').
pw.x keeps them as they move, but a restart or a file written by other
tools can fold them back into the cell, where an atom that crosses a face
jumps by a cell vector; the displacement between two steps is therefore
taken as the shortest one (minimum image), which is right while no atom
moves more than half a cell in one step (dt x iprint).

The cell may change from step to step (vc-md); each step uses its own.
"""

import math

try:
    import numpy as np
except ImportError:  # the host always has numpy; the GUI hides the tab without it
    np = None

#: The unit of the diffusion coefficient:
#: 1 Angstrom^2 / ps = 1e-4 cm^2 / s.
A2_PER_PS_TO_CM2_PER_S = 1e-4


def md_frames(steps):
    """[(atoms, cart coords (N, 3), lattice (3, 3), time_ps)] of the MD steps."""
    frames = []
    for step in steps:
        coords = step.get("coords")
        lattice = step.get("lattice")
        if step.get("time_ps") is None or coords is None or lattice is None:
            continue
        if len(coords) == 0 or len(lattice) != 3:
            continue
        frames.append(
            (
                step.get("atoms") or [],
                np.asarray(coords, dtype=float),
                np.asarray(lattice, dtype=float),
                float(step["time_ps"]),
            )
        )
    return frames


def structure_available(steps):
    """Whether the steps hold an MD trajectory long enough for RDF / MSD."""
    if np is None:
        return False
    return len(md_frames(steps)) >= 3


def _heights(lattice):
    """The distance between opposite faces of the cell, per cell vector."""
    volume = abs(np.linalg.det(lattice))
    a, b, c = lattice
    return np.array(
        [
            volume / np.linalg.norm(np.cross(b, c)),
            volume / np.linalg.norm(np.cross(c, a)),
            volume / np.linalg.norm(np.cross(a, b)),
        ]
    )


#: Default range of g(r), Angstrom: the first few shells of most solids and liquids.
DEFAULT_RDF_RADIUS = 6.0


def max_rdf_radius(lattice):
    """Half the smallest face-to-face distance of the cell.

    The RDF sums every periodic image, so it is right at any radius for the
    periodic system that was computed; beyond this radius an atom sees its
    own copies, which a real liquid or glass would not have.
    """
    return 0.5 * float(np.min(_heights(np.asarray(lattice, dtype=float))))


def _translations(lattice, r_max):
    """Integer cell translations that can bring an atom within *r_max* of another."""
    reach = np.ceil(r_max / _heights(lattice)).astype(int)
    ranges = [np.arange(-n, n + 1) for n in reach]
    grid = np.array(np.meshgrid(*ranges, indexing="ij")).reshape(3, -1).T
    return grid @ lattice


def _species_mask(atoms, species):
    if species in (None, "", "All"):
        return np.ones(len(atoms), dtype=bool)
    return np.array([a == species for a in atoms], dtype=bool)


# pylint: disable-next=too-many-arguments,too-many-positional-arguments,too-many-locals
def rdf(steps, species_a="All", species_b="All", r_max=None, dr=0.02, skip=0):
    """g(r) between two species, averaged over the MD steps after *skip*.

    Returns {"r": centres of the bins (Angstrom), "g": g(r), "n": the running
    coordination number (atoms of B within r of an A atom), "frames": number
    of steps averaged, "r_max"}; None when there is nothing to average.
    """
    frames = md_frames(steps)[skip:]
    if not frames:
        return None
    atoms0 = frames[0][0]
    if r_max is None:
        r_max = DEFAULT_RDF_RADIUS
    mask_a = _species_mask(atoms0, species_a)
    mask_b = _species_mask(atoms0, species_b)
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if not n_a or not n_b or r_max <= 0 or dr <= 0:
        return None
    n_bins = max(1, math.ceil(r_max / dr))
    edges = np.arange(n_bins + 1) * dr
    counts = np.zeros(n_bins)
    density_b = 0.0
    for _atoms, coords, lattice, _t in frames:
        shifts = _translations(lattice, edges[-1])
        # pw.x prints MD positions as they move, not folded back into the
        # cell: fold them first, or an atom some cells away from its
        # neighbours finds no image of them within r_max.
        frac = coords @ np.linalg.inv(lattice)
        folded = (frac - np.floor(frac)) @ lattice
        a = folded[mask_a]
        b = folded[mask_b]
        # (A, B, images, 3): every image of every B atom around every A atom.
        diff = b[None, :, None, :] + shifts[None, None, :, :] - a[:, None, None, :]
        dist = np.linalg.norm(diff, axis=-1).ravel()
        dist = dist[
            (dist > 1e-8) & (dist < edges[-1])
        ]  # an atom is not its own neighbour
        counts += np.histogram(dist, bins=edges)[0]
        density_b += n_b / abs(np.linalg.det(lattice))
    n_frames = len(frames)
    density_b /= n_frames
    shell = 4.0 / 3.0 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    per_a = counts / (n_frames * n_a)
    g = per_a / (shell * density_b)
    return {
        "r": 0.5 * (edges[1:] + edges[:-1]),
        "g": g,
        "n": np.cumsum(per_a),
        "frames": n_frames,
        "r_max": float(edges[-1]),
    }


def unwrapped(frames):
    """(T, N, 3) Cartesian positions with the jumps across the cell faces removed."""
    out = [frames[0][1]]
    # itertools.pairwise needs Python 3.10; the plugin still supports 3.9.
    for (_a0, prev, _l0, _t0), (_a1, cur, lattice, _t1) in zip(frames, frames[1:]):  # noqa: RUF007
        inv = np.linalg.inv(lattice)
        step = (cur - prev) @ inv
        step -= np.round(step)
        out.append(out[-1] + step @ lattice)
    return np.array(out)


def msd(steps, skip=0):
    """Mean squared displacement against the lag time, per species and for all atoms.

    Every step after *skip* is a time origin (a lag of k steps averages all
    pairs k apart), which assumes evenly stored steps. Returns {"t": lag
    times (ps), "msd": {species or "All": array (Angstrom^2)}}, or None.
    """
    frames = md_frames(steps)[skip:]
    if len(frames) < 2:
        return None
    pos = unwrapped(frames)
    times = np.array([f[3] for f in frames])
    atoms = frames[0][0]
    n_steps = len(frames)
    sq = np.zeros((n_steps, pos.shape[1]))
    for lag in range(1, n_steps):
        d = pos[lag:] - pos[:-lag]
        sq[lag] = (d * d).sum(axis=-1).mean(axis=0)
    out = {"All": sq.mean(axis=1)}
    for species in dict.fromkeys(atoms):
        mask = _species_mask(atoms, species)
        if mask.sum() and len(set(atoms)) > 1:
            out[species] = sq[:, mask].mean(axis=1)
    return {"t": times - times[0], "msd": out}


def diffusion_coefficient(t, values, start=0.2, stop=0.5):
    """D (cm^2/s) from the slope of the MSD over the lag window [start, stop] of the run.

    MSD = 6 D t in three dimensions. The window leaves out the ballistic
    start and the long lags that only few time origins average. Returns
    (D, slope in Angstrom^2/ps, (t0, t1), intercept in Angstrom^2), or None
    for too few points.
    """
    t = np.asarray(t, dtype=float)
    values = np.asarray(values, dtype=float)
    if len(t) < 4 or t[-1] <= 0:
        return None
    window = (t >= start * t[-1]) & (t <= stop * t[-1])
    if window.sum() < 2:
        return None
    slope, intercept = np.polyfit(t[window], values[window], 1)
    return (
        slope / 6.0 * A2_PER_PS_TO_CM2_PER_S,
        float(slope),
        (float(t[window][0]), float(t[window][-1])),
        float(intercept),
    )
