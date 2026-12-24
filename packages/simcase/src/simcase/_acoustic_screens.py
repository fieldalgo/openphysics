# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thin screens inside the gas of acoustic documents: the key ``acoustic_screens``, a cloth, a film or a wire mesh by its flow
resistance R (``specific_acoustic_impedance``, Pa s/m), its mass per area m (``surface_mass_density``, kg/m^2), or both.

The sound moves a limp screen, p1 - p2 = -i omega m v_s, and passes through it by the difference of the velocities, p1 - p2 = R (v - v_s).
Both carry the same pressure difference, so 1/Z = 1/R + 1/(-i omega m): R alone is a screen held still, m alone an airtight film.
Where a screen lies is checked, meshed and cut with the plates (``_perforated_plates.layers``)."""
import math

from .diagnostics import DocumentError
from ._porous_absorbers import accepted, note

KEYS = ("specific_acoustic_impedance", "surface_mass_density")


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


#: how a plate or a screen meets a moving frame
CONTACTS = ("bonded", "gap")


def slots(p, between):
    """``between``: the slots of where a layer lies, from ``_perforated_plates``."""
    e = f"{p}.acoustic_screens.*"
    return [{"pattern": f"{p}.acoustic_screens", "kind": "structural", "forms": ["OBJECT"]}, {"pattern": e, "kind": "structural", "forms": ["OBJECT"]},
            *({"pattern": f"{e}.{key}", "kind": "quantity", "quantity": key, "forms": ["QS", "AV"]} for key in KEYS),
            {"pattern": f"{e}.frame_contact", "kind": "enum", "values": list(CONTACTS)},
            {"pattern": f"{e}.accept", "kind": "accept"}, *between(e)]


def impedance(entry, frequency):
    """Z = (p1 - p2) / v_n of a screen, complex, exp(-i omega t). On a moving frame v_n is that of the gas through it, relative to the frame, which
    carries its mass."""
    if "frame_contact" in entry:
        return complex(float(entry["specific_acoustic_impedance"]))
    r, m = (entry.get(key) for key in KEYS)
    if m is None:
        return complex(float(r))
    mass = -2j * math.pi * frequency * float(m)
    return mass if r is None else 1 / (1 / float(r) + 1 / mass)


def check_entry(entry, where):
    if not any(key in entry for key in KEYS):
        _refuse("a screen needs a specific_acoustic_impedance (its flow resistance), a surface_mass_density (its mass per area), or both", where, "E-KEY-MISSING")
    for key in KEYS:
        value = entry.get(key)
        if key in entry and (isinstance(value, (bool, complex)) or not isinstance(value, (int, float)) or not (value > 0 and math.isfinite(value))):
            _refuse("one finite real number above 0", f"{where}.{key}", "E-DOMAIN")


def check_frame(doc, p, path, name, entry, regions, frequencies):
    """``W-POROUS-FRAME`` of every porous region of ``regions`` that the screen lies on, where it is a mass at a frequency."""
    from galerkin.porous_acoustics import SHEET_RATIO, sheet_text
    found = [f for f in frequencies if (z := impedance(entry, f)).imag < -SHEET_RATIO * z.real]
    at_rest = {region for region, own in (p.get("porous_regions") or {}).items() if own.get("frame") != "moving"}
    for region in sorted(set(regions) & at_rest) if found else ():
        note(doc, "W-POROUS-FRAME", f"{path}.porous_regions.{region}", f"acoustic_screens.{name}: {sheet_text(region)}",
             accepted(doc, path, "porous_regions", region))


def summary(p):
    from .results_common import value_object as vo
    return {name: {**({"between": list(entry["between"])} if "between" in entry else {}), **({"frame_contact": entry["frame_contact"]} if "frame_contact" in entry else {}),
                   **{key: vo(float(entry[key]), key) for key in KEYS if key in entry}}
            for name, entry in p["acoustic_screens"].items()}


def rows(p, solved, depth=None, per_depth=False, tag=""):
    """{screen: its impedance and power lost} of one solve."""
    from .results_common import complex_value, value_object as vo
    key, out = "interior_impedance_dissipation", {}
    for name in p["acoustic_screens"]:
        lost = float(getattr(solved, key + ("_per_depth" if per_depth else ""))[tag + name])
        out[name] = {"interior_transfer_impedance": complex_value(solved.interior_transfer_impedance[tag + name], "interior_transfer_impedance")}
        if per_depth:
            out[name][key + "_per_depth"] = vo(lost, key + "_per_depth")
            if depth is not None:
                out[name][key] = vo(lost * depth, key)
        else:
            out[name][key] = vo(lost, key)
    return out
