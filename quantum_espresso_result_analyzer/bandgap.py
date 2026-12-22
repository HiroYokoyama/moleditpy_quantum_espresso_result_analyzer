"""Band gap and band edges from the eigenvalues pw.x printed (no Qt).

Which bands are occupied comes from, in order:

1. the Fermi energy (a smeared run): below it is occupied, and a band with
   eigenvalues on both sides of it makes the run metallic;
2. the number of electrons (fixed occupations, or a ``bands`` run, which
   prints no Fermi energy): the lowest N/2 bands, or N bands in a
   noncollinear run, or in each spin channel the count pw.x prints for it
   when tot_magnetization fixes the split;
3. the highest occupied level pw.x printed.

The gap is only as good as the k points: a ``bands`` path or an SCF grid may
miss the true band edges, which is why the k point of each edge is given.
"""

import math
import re

#: Eigenvalues within this of the reference level count as at it (eV).
_TOLERANCE = 1e-4
#: Gaps of two spin channels closer than this are the same one (eV): the
#: eigenvalues are printed with four decimals.
_SPIN_TIE = 1e-3


def _channels(data):
    bands = data.get("bands") or {}
    return {
        channel: per_k
        for channel, per_k in (bands.get("eigenvalues") or {}).items()
        if per_k
    }


#: summary.f90 FORMAT 101: "12.00 (up:   7.00, down:   5.00)".
_SPLIT = re.compile(r"^\s*(\S+)\s*\(up:\s*(\S+),\s*down:\s*(\S+)\)")


def _electrons(data):
    """(total, {"up": n, "down": n} or None) from the summary, else (None, None)."""
    for label, value in data.get("settings") or []:
        if label != "Electrons":
            continue
        try:
            match = _SPLIT.match(str(value))
            if match:
                return float(match.group(1)), {
                    "up": float(match.group(2)),
                    "down": float(match.group(3)),
                }
            return float(value), None
        except (TypeError, ValueError):
            return None, None
    return None, None


def _whole(count):
    """*count* as an int, or None for a half-filled band."""
    if abs(count - round(count)) > 1e-6:
        return None  # half-filled band: a metal pw.x would have smeared
    return int(round(count))


def _references(data, channels):
    """{channel: level (eV)} below which bands are occupied, or {}."""
    fermi = data.get("fermi_energy_ev")
    if fermi is not None and math.isfinite(fermi):
        return {channel: fermi for channel in channels}
    both = data.get("fermi_energies_ev") or []
    if len(both) == 2 and all(v is not None and math.isfinite(v) for v in both):
        return {"up": both[0], "down": both[1], "none": max(both)}
    return {}


def _occupied_count(data, channels):
    """{channel: occupied bands per k point} from the electron count, or None."""
    electrons, split = _electrons(data)
    if set(channels) != {"none"}:
        # Spin-polarized: pw.x prints the split only when it is fixed.
        if split is None or not set(channels) <= set(split):
            return None
        counts = {channel: _whole(split[channel]) for channel in channels}
        return None if None in counts.values() else counts
    if electrons is None:
        return None
    per_band = 1 if data.get("noncollinear") else 2
    count = _whole(electrons / per_band)
    return None if count is None else {"none": count}


def _highest(edges):
    """The edge (energy, k index, band index) of highest energy, or None.

    Of touching bands it is the top one: "band 4" of silicon, not 2.
    """
    return max(edges, key=lambda e: (e[0], e[2])) if edges else None


def _lowest(edges):
    """The edge (energy, k index, band index) of lowest energy, or None."""
    return min(edges, key=lambda e: e[0]) if edges else None


def _edges_by_level(per_k, level):
    """(vbm, cbm, crossing) with each edge (energy, k index, band index) or None."""
    tops, bottoms = [], []
    crossing = False
    n_bands = min((len(v) for v in per_k), default=0)
    for band in range(n_bands):
        values = [
            (per_k[k][band], k) for k in range(len(per_k)) if math.isfinite(per_k[k][band])
        ]
        below = [(e, k, band) for e, k in values if e <= level + _TOLERANCE]
        above = [(e, k, band) for e, k in values if e > level + _TOLERANCE]
        crossing = crossing or bool(below and above)
        if below:
            tops.append(_highest(below))
        if above:
            bottoms.append(_lowest(above))
    return _highest(tops), _lowest(bottoms), crossing


def _edges_by_count(per_k, occupied):
    """(vbm, cbm, overlap) with the lowest *occupied* bands filled."""
    tops, bottoms = [], []
    for k, values in enumerate(per_k):
        if 0 < occupied <= len(values) and math.isfinite(values[occupied - 1]):
            tops.append((values[occupied - 1], k, occupied - 1))
        if occupied < len(values) and math.isfinite(values[occupied]):
            bottoms.append((values[occupied], k, occupied))
    vbm, cbm = _highest(tops), _lowest(bottoms)
    if vbm is None or cbm is None:
        return vbm, cbm, False
    # pylint: disable-next=unsubscriptable-object
    overlap = cbm[0] < vbm[0] - _TOLERANCE
    return vbm, cbm, overlap


def _smallest_direct(per_k, vbm_band, cbm_band, level=None):
    """(gap, k index) of the smallest gap at one k point, or None."""
    gaps = []
    for k, values in enumerate(per_k):
        if level is None:
            if cbm_band >= len(values):
                continue
            top, bottom = values[vbm_band], values[cbm_band]
        else:
            low = [e for e in values if e <= level + _TOLERANCE]
            high = [e for e in values if e > level + _TOLERANCE]
            if not low or not high:
                continue
            top, bottom = max(low), min(high)
        if math.isfinite(bottom - top):
            gaps.append((bottom - top, k))
    return min(gaps, key=lambda g: g[0]) if gaps else None


def band_gap(data):
    """The band gap of the run, or None when the occupations cannot be told.

    Returns a dict:

    - ``metal``: True when a band crosses the Fermi energy;
    - ``gap``: CBM - VBM in eV over every channel (None for a metal or with
      no empty band computed);
    - ``direct``: whether the VBM and CBM are at the same k point, in the
      same spin channel;
    - ``spin_flip``: whether the VBM and CBM are in different spin channels;
    - ``vbm`` / ``cbm``: {"energy", "k_index", "band", "channel"};
    - ``direct_gap``: {"gap", "k_index", "channel"}, the smallest gap at one
      k point within one spin channel;
    - ``channels``: per spin channel, the same keys without ``channels``;
    - ``method``: "Fermi energy", "electron count" or "highest occupied level".
    """
    channels = _channels(data)
    if not channels:
        return None
    references = _references(data, channels)
    occupied = None
    if references:
        method = "Fermi energy"
    else:
        occupied = _occupied_count(data, channels)
        if occupied is not None:
            method = "electron count"
        elif data.get("homo_ev") is not None:
            references = {channel: data["homo_ev"] for channel in channels}
            method = "highest occupied level"
        else:
            return None
    result = {"method": method, "channels": {}}
    for channel, per_k in channels.items():
        if occupied is not None:
            vbm, cbm, crossing = _edges_by_count(per_k, occupied[channel])
        else:
            vbm, cbm, crossing = _edges_by_level(per_k, references[channel])
        result["channels"][channel] = _summary(
            channel, per_k, vbm, cbm, crossing, references.get(channel)
        )
    # Two Fermi energies mean a fixed tot_magnetization as well: no electron
    # moves between the channels, whichever way each one's edges were found.
    two_levels = data.get("fermi_energy_ev") is None and "up" in references
    fixed_spins = (occupied is not None and "none" not in occupied) or (
        method == "Fermi energy" and two_levels
    )
    _overall(result, fixed_spins=fixed_spins)
    return result


def _edge(channel, edge):
    if edge is None:
        return None
    energy, k, band = edge
    return {"energy": energy, "k_index": k, "band": band, "channel": channel}


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def _summary(channel, per_k, vbm, cbm, crossing, level):
    out = {
        "metal": crossing,
        "vbm": _edge(channel, vbm),
        "cbm": _edge(channel, cbm),
        "gap": None,
        "direct": False,
        "direct_gap": None,
    }
    if crossing or vbm is None or cbm is None:
        return out
    out["gap"] = max(0.0, cbm[0] - vbm[0])
    out["direct"] = vbm[1] == cbm[1]
    direct = _smallest_direct(per_k, vbm[2], cbm[2], level)
    if direct:
        out["direct_gap"] = {"gap": direct[0], "k_index": direct[1], "channel": channel}
    return out


def _settle_spin_tie(result):
    """Take both edges from one spin channel when the other is no better.

    The channels of a non-magnetic or antiferromagnetic run are degenerate,
    and the last printed digit alone would put the VBM in one and the CBM in
    the other: a "spin-flip" gap that is only rounding.
    """
    if result["vbm"]["channel"] == result["cbm"]["channel"]:
        return
    own = [p for p in result["channels"].values() if p["gap"] is not None]
    best = min(own, key=lambda p: p["gap"], default=None)
    if best is not None and best["gap"] <= result["gap"] + _SPIN_TIE:
        for key in ("vbm", "cbm", "gap"):
            result[key] = best[key]


def _overall(result, fixed_spins=False):
    """The run's edges: the highest VBM and lowest CBM over every channel.

    With the electrons per spin fixed (tot_magnetization), a CBM in one
    channel below the VBM in the other is no metal: pw.x keeps each
    channel's count, and only the gaps within a channel are told.
    """
    parts = list(result["channels"].values())
    result["metal"] = any(p["metal"] for p in parts)
    vbms = [p["vbm"] for p in parts if p["vbm"]]
    cbms = [p["cbm"] for p in parts if p["cbm"]]
    result["vbm"] = max(vbms, key=lambda e: e["energy"]) if vbms else None
    result["cbm"] = min(cbms, key=lambda e: e["energy"]) if cbms else None
    result["gap"] = None
    result["direct"] = False
    result["spin_flip"] = False
    result["direct_gap"] = None
    result["inverted"] = False
    if result["metal"] or not result["vbm"] or not result["cbm"]:
        return
    if result["cbm"]["energy"] < result["vbm"]["energy"] - _TOLERANCE:
        if fixed_spins and result["cbm"]["channel"] != result["vbm"]["channel"]:
            result["inverted"] = True
        else:
            result["metal"] = True
        return
    result["gap"] = max(0.0, result["cbm"]["energy"] - result["vbm"]["energy"])
    _settle_spin_tie(result)
    # Edges in different spin channels are no vertical transition, even at one k.
    result["spin_flip"] = result["vbm"]["channel"] != result["cbm"]["channel"]
    result["direct"] = (
        not result["spin_flip"]
        and result["vbm"]["k_index"] == result["cbm"]["k_index"]
    )
    directs = [p["direct_gap"] for p in parts if p["direct_gap"] and not p["metal"]]
    if directs:
        result["direct_gap"] = min(directs, key=lambda d: d["gap"])


def gap_kind(result):
    """"direct", "indirect" or "spin-flip" for a band_gap result with a gap."""
    if result.get("spin_flip"):
        return "spin-flip"
    return "direct" if result.get("direct") else "indirect"


def kpoint_text(data, k_index):
    """The k point's coordinates in 2pi/alat, as text."""
    kpoints = (data.get("bands") or {}).get("kpoints") or []
    if 0 <= k_index < len(kpoints):
        return "(" + ", ".join(f"{v:.4f}" for v in kpoints[k_index]) + ")"
    return f"k point {k_index + 1}"


def gap_rows(data):
    """[label, value] rows for the Properties table; empty without a gap to give."""
    result = band_gap(data)
    if not result:
        return []
    if result["metal"]:
        return [["Band gap", "none: bands cross the Fermi energy (metal)"]]
    rows = []
    if result.get("inverted"):
        rows.append(
            ["Band gap", "none across spins: the fixed magnetization puts the CBM below the VBM"]
        )
        rows.extend(_channel_rows(result))
        rows.append(["Band gap from", f"the {result['method']}, over the k points computed"])
        return rows
    if result["gap"] is None:
        if result["vbm"] and not result["cbm"]:
            rows.append(["Band gap", "no empty band computed (raise nbnd)"])
        return rows
    kind = gap_kind(result)
    if kind == "spin-flip":
        kind = "spin-flip: VBM and CBM in different spin channels"
    rows.append(["Band gap", f"{result['gap']:.4f} eV ({kind})"])
    for name, key in (("Valence band maximum", "vbm"), ("Conduction band minimum", "cbm")):
        edge = result[key]
        text = (
            f"{edge['energy']:.4f} eV, band {edge['band'] + 1}, "
            f"k = {kpoint_text(data, edge['k_index'])}"
        )
        if edge["channel"] in ("up", "down"):
            text += f", spin {edge['channel']}"
        rows.append([name, text])
    direct = result.get("direct_gap")
    if direct and not result["direct"]:
        text = f"{direct['gap']:.4f} eV at k = {kpoint_text(data, direct['k_index'])}"
        if direct["channel"] in ("up", "down"):
            text += f", spin {direct['channel']}"
        rows.append(["Smallest direct gap", text])
    if len(result["channels"]) > 1:
        rows.extend(_channel_rows(result))
    rows.append(["Band gap from", f"the {result['method']}, over the k points computed"])
    return rows


def _channel_rows(result):
    """A "Band gap (spin ...)" row for each channel with a gap or a metal."""
    rows = []
    for channel, part in result["channels"].items():
        if part["metal"]:
            value = "none (metallic)"
        elif part["gap"] is None:
            continue
        else:
            value = f"{part['gap']:.4f} eV ({'direct' if part['direct'] else 'indirect'})"
        rows.append([f"Band gap (spin {channel})", value])
    return rows
