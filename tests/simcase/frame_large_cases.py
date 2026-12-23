# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents of the large-displacement frame tests (tests/simcase/test_mechanics_frame_large_displacement*.py).

Each builder returns a format 0.3 document (a dict) of ``mechanics.frame_large_displacement3d``. The models are the
engine's benchmark models (tests/galerkin/frame3d_nonlinear_cases.py and test_frame3d_nonlinear.py), written as
documents, and a cantilever column for the bifurcation sentences.
"""
import copy
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TYPE = "mechanics.frame_large_displacement3d"


def lee_example():
    return json.loads((ROOT / "examples" / "simcase" / "frame_lee_large_displacement.json").read_text(encoding="utf-8"))


def lee(force_kn=1.0, path=None, units="cm"):
    """Lee's frame of the example with the load ``force_kn`` kN and another ``path``; ``units`` "cm" (the example,
    cm, kN and GPa), "m" (m, N and Pa) or "mm" (mm, N and MPa)."""
    doc = lee_example()
    frame = doc["geometry"]["frame"]
    entry = doc["physics"]["frame"]
    if path is not None:
        entry["path"] = copy.deepcopy(path)
    entry["nodal_loads"] = [{"node": "load", "force": ["0 kN", f"{-force_kn:.17g} kN", "0 kN"]}]
    if units == "cm":
        return doc
    # every number written exactly in the other unit (decimal text), so that the SI inputs can be compared
    unit, force, modulus = {"m": ("m", "N", "7200000000 Pa"), "mm": ("mm", "N", "7200 MPa")}[units]
    per_cm = {"m": Fraction(1, 100), "mm": Fraction(10)}[units]

    def number(cm):
        value = Fraction(cm) * per_cm
        return int(value) if value.denominator == 1 else float(value)

    def text(cm, power=1):
        value = Fraction(cm) * per_cm ** power
        return f"{_decimal(value)} {unit}" + (f"^{power}" if power != 1 else "")

    frame["length_unit"] = unit
    frame["nodes"] = {k: [number(v) for v in xyz] for k, xyz in frame["nodes"].items()}
    sec = frame["sections"]["lee"]
    sec["cross_section_area"] = text(6, 2)
    sec["second_moment_of_area"] = [text(2, 4), text(2, 4)]
    sec["torsion_constant"] = text(4, 4)
    sec["section_points"] = [[text(0), text(1)], [text(0), text(-1)]]
    doc["materials"]["lee"]["youngs_modulus"] = modulus
    entry["nodal_loads"] = [{"node": "load", "force": ["0 N", f"{_decimal(Fraction(-force_kn).limit_denominator() * 1000)} N",
                                                      "0 N"]}]
    arc = entry["path"].get("arc_length") or {}
    for key in ("initial", "minimum", "maximum"):
        if key in arc:
            arc[key] = text(_cm(arc[key]))
    if "stop_displacement" in arc:
        arc["stop_displacement"]["value"] = text(_cm(arc["stop_displacement"]["value"]))
    return doc


def _cm(text):
    value, unit = text.split()
    return Fraction(value) * {"cm": 1, "mm": Fraction(1, 10), "m": 100}[unit]


def _decimal(value):
    """An exact decimal text of a fraction whose denominator divides a power of ten."""
    value = Fraction(value)
    for digits in range(40):
        scaled = value * 10 ** digits
        if scaled.denominator == 1:
            sign = "-" if scaled < 0 else ""
            s = str(abs(scaled.numerator)).rjust(digits + 1, "0")
            return sign + (s[:-digits] + "." + s[-digits:] if digits else s)
    raise ValueError(value)


def two_bar_truss(path):
    """The von Mises truss of G11: bars from (∓1, 0, 0) to the apex (0, 0.1, 0), EA = 1, a downward load of 1 N."""
    sec = {"shape": "general", "cross_section_area": "1 m^2", "second_moment_of_area": ["1 m^4", "1 m^4"],
           "torsion_constant": "1 m^4", "shear_correction_factor": [1, 1]}
    return {"openphysics": "0.3", "name": "two_bar_truss",
            "geometry": {"frame": {"version": 1, "length_unit": "m",
                                   "nodes": {"left": [-1, 0, 0], "right": [1, 0, 0], "apex": [0, 0.1, 0]},
                                   "sections": {"bar": sec},
                                   "members": {"a": {"start": "left", "end": "apex", "section": "bar",
                                                     "material": "unit", "kind": "truss"},
                                               "b": {"start": "right", "end": "apex", "section": "bar",
                                                     "material": "unit", "kind": "truss"}}}},
            "materials": {"unit": {"youngs_modulus": "1 Pa"}},
            "physics": {"frame": {"type": TYPE, "held": {"left": ["pinned"], "right": ["pinned"], "apex": ["uz"]},
                                  "nodal_loads": [{"node": "apex", "force": ["0 N", "-1 N", "0 N"]}],
                                  "path": copy.deepcopy(path)}},
            "results": {"save_fields": True}}


#: the space frame of the engine's G1/G2 (test_frame3d_nonlinear.space_frame): node positions, members (start, end,
#: section) and the seeded orientations of its beams
SPACE_NODES = [[0, 0, 0], [2.0, 0.3, 0.1], [2.2, 1.9, 0.4], [0.1, 2.1, -0.2], [1.1, 1.0, 1.8]]
SPACE_BEAMS = ((0, 1, "slender"), (1, 2, "stocky"), (2, 3, "slender"), (3, 0, "slender"), (1, 4, "slender"),
               (2, 4, "slender"))


def space_orientations():
    rng = np.random.default_rng(5)
    return [tuple(float(v) for v in rng.normal(size=3)) for _ in SPACE_BEAMS]


def space_frame(path, beams=SPACE_BEAMS, bars=((0, 4), (3, 4)), force_scale=1.0):
    """The engine gate's 3D force case (no moments): beams and truss bars in seeded orientations, one stocky beam
    (Φ ≥ 0.1); clamped at node 0, pinned at node 3; forces at nodes 4 and 2."""
    names = [f"n{k}" for k in range(len(SPACE_NODES))]
    members = {}
    for (i, j, sec), orient in zip(beams, space_orientations()):
        members[f"beam{i}{j}"] = {"start": names[i], "end": names[j], "section": sec, "material": "steel",
                                  "orientation": list(orient)}
    for i, j in bars:
        members[f"bar{i}{j}"] = {"start": names[i], "end": names[j], "section": "bar", "material": "steel",
                                 "kind": "truss"}
    f = force_scale
    return {"openphysics": "0.3", "name": "space_frame",
            "geometry": {"frame": {"version": 1, "length_unit": "m",
                                   "nodes": dict(zip(names, SPACE_NODES)),
                                   "sections": {"slender": {"shape": "rectangle", "width": "0.05 m", "height": "0.08 m"},
                                                "stocky": {"shape": "rectangle", "width": "0.5 m", "height": "0.7 m"},
                                                "bar": {"shape": "general", "cross_section_area": "0.0002 m^2",
                                                        "second_moment_of_area": ["1e-9 m^4", "1e-9 m^4"],
                                                        "torsion_constant": "1e-9 m^4",
                                                        "shear_correction_factor": [1, 1]}},
                                   "members": members}},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": {"type": TYPE, "held": {"n0": ["clamped"], "n3": ["pinned"]},
                                  "nodal_loads": [{"node": "n4", "force": [f"{3e3 * f:.17g} N", f"{-2e3 * f:.17g} N",
                                                                           f"{-5e3 * f:.17g} N"]},
                                                  {"node": "n2", "force": [f"{1e3 * f:.17g} N", f"{1e3 * f:.17g} N",
                                                                           "0 N"]}],
                                  "path": copy.deepcopy(path)}},
            "results": {"save_fields": True}}


def column(path, sideways=0.0, parts=16):
    """A steel cantilever column (2 m, 50 mm square), clamped at the base, a 1 kN axial load at the top, and a
    sideways load ``sideways`` N along x at the top."""
    load = {"node": "top", "force": [f"{sideways:.17g} N", "0 N", "-1000 N"]}
    return {"openphysics": "0.3", "name": "column",
            "geometry": {"frame": {"version": 1, "length_unit": "m", "subdivision_count": parts,
                                   "nodes": {"base": [0, 0, 0], "top": [0, 0, 2]},
                                   "sections": {"square": {"shape": "rectangle", "width": "50 mm",
                                                           "height": "50 mm"}},
                                   "members": {"column": {"start": "base", "end": "top", "section": "square",
                                                          "material": "steel", "orientation": [1, 0, 0]}}}},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": {"type": TYPE, "held": {"base": ["clamped"]}, "nodal_loads": [load],
                                  "path": copy.deepcopy(path)}},
            "results": {"save_fields": True}}
