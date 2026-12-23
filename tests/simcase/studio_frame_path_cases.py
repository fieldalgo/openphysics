# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Load paths on Studio's 3D frames page (test_studio_frame_path.py): the registered documents and helpers.

- ``DOCS``: Lee's frame (the example; and its short path, the kind's L7 path, in cm, in m/N/Pa and in mm/N/MPa), Lee at 2 kN by arc length
  (W-LOAD-ABOVE-LIMIT, snap-through), the two-bar truss (its limit below 1, not reached again), the truss by load
  control at 0.9 and 1.05 of its limit (W-PATH-JUMP), Lee by load control to λ = 2 (E-PATH-STOPPED), the perfect
  column (a bifurcation), Lee with yield_stress 0.5 of its peak stress (W-YIELD-EXCEEDED), a coarse column
  (W-COARSE-COMPRESSED-MEMBER), the kind's 3D force case, the shallow arch (the kind's review case (b), default steps)
  and, for P15, the column at 3 P_cr by load control (W-CRITICAL-POINT-PASSED), the arch with fixed 30 mm steps
  (W-CRITICAL-POINT-UNPLACED) and Lee with critical_points false. Lee with the engine's iteration limit forced to 10
  (``ITERATION_LIMITED``, three states) runs in this process (a test-only patch of the kind's engine call).
- ``skeleton``: a record with every number replaced by its JSON type and every base64 array or digest by its length
  (P11: the layout of the three linear kinds' records, against a fixture made before load paths were added).
"""
from __future__ import annotations

import copy
import functools

import frame_large_cases as cases

#: the truss's limit load factor (the kind's own tests, G11)
TRUSS_LIMIT = 3.8108719041808e-4
LEE_PAST = {"control": "load", "load_factors": {"values": [0.5, 1.0, 1.5, 2.0]}}
#: a short Lee path past its upper limit (the kind's L7 path): the yield and unit documents
SHORT = {"control": "arc_length", "arc_length": {"initial": "7 cm", "maximum": "28 cm", "max_steps": 35}}
PERFECT = {"control": "arc_length", "arc_length": {"initial": "0.00001 m", "maximum": "0.00004 m", "max_steps": 200,
                                                   "stop_load_factor": 100}}
ARCH_LONG = {"control": "arc_length", "arc_length": {"initial": "30 mm", "minimum": "30 mm", "maximum": "30 mm",
                                                     "max_steps": 6}}
#: the engine's iteration limit forced low (the kind's L5 configuration): Lee under load control keeps three states
ITERATION_LIMIT = 10


def truss(path):
    doc = cases.two_bar_truss(path)
    doc["materials"]["unit"]["youngs_modulus"] = {"value": "1 Pa", "accept": {"W-MAGNITUDE": "the unit truss"}}
    return doc


def lee_yield(peak):
    doc = cases.lee(path=SHORT)
    doc["name"] = "lee_yield"
    doc["materials"]["lee"]["yield_stress"] = f"{0.5 * peak:.17g} Pa"
    return doc


def no_search():
    doc = cases.lee(path=SHORT)
    doc["name"] = "lee_no_search"
    doc["physics"]["frame"]["critical_points"] = False
    return doc


DOCS = {
    "lee": cases.lee, "lee_short": lambda: cases.lee(path=SHORT), "lee_short_m": lambda: cases.lee(path=SHORT, units="m"),
    "lee_short_mm": lambda: cases.lee(path=SHORT, units="mm"),
    "lee_2kn": lambda: cases.lee(2.0, path={"control": "arc_length", "arc_length": {
        "initial": "7 cm", "maximum": "28 cm", "max_steps": 400, "stop_load_factor": 1}}),
    "truss": lambda: truss({"control": "arc_length", "arc_length": {"initial": "0.01 m", "maximum": "0.02 m",
                            "stop_displacement": {"node": "apex", "component": "uy", "value": "-0.25 m"}}}),
    "truss_jump": lambda: truss({"control": "load", "load_factors": {"values": [0.9 * TRUSS_LIMIT,
                                                                                 1.05 * TRUSS_LIMIT]}}),
    "lee_past": lambda: cases.lee(path=LEE_PAST),
    "column": lambda: cases.column(PERFECT),
    "coarse": lambda: cases.column({"control": "load", "load_factors": {"values": [10.0]}}, parts=2),
    "space": lambda: cases.space_frame({"control": "arc_length", "arc_length": {"initial": "0.01 m",
                                                                                "maximum": "0.05 m", "max_steps": 30}}),
    "arch": lambda: cases.parabolic_arch({"control": "arc_length", "arc_length": {}}),
    "column_passed": lambda: cases.column_at({"control": "load", "load_factors": {"values": [0.25, 0.5, 0.75, 1.0]}},
                                             3.0),
    "arch_long": lambda: cases.parabolic_arch(ARCH_LONG),
    "no_search": no_search,
}
#: run through the routes (POST /api/frame/run, a spawn child); the others' records are made in this process with the
#: route's own record_body and record_of (the same functions the child and the parent call)
ROUTE = ("lee", "lee_past", "truss_jump", "arch", "column")
#: the documents whose run stops (E-PATH-STOPPED with its converged part)
STOPPED = ("lee_past",)


def iteration_limited():
    """Lee by load control past its limit, the iteration limit forced to 10 (the kind's L5 case)."""
    return cases.lee(path=LEE_PAST)


def patched_engine(fl):
    """The kind's engine call with the iteration limit forced low; returns the original to put back."""
    import galerkin.frame3d as gf
    original = fl._engine
    fl._engine = lambda: functools.partial(gf.solve_frame_3d_nonlinear, iteration_limit=ITERATION_LIMIT)
    return original


def grid(n, levels, path, parts=4):
    """The size measurement's space grid: n × n bays of 4 m × 4.6 m, ``levels`` storeys of 3.5 m, 200 × 300 mm steel,
    every member in ``parts`` parts, clamped at the ground, 1 MN down at each top node and 1 kN along x."""
    nodes, members, name = {}, {}, (lambda i, j, k: f"n{i}_{j}_{k}")
    for k in range(levels + 1):
        for i in range(n + 1):
            for j in range(n + 1):
                nodes[name(i, j, k)] = [4 * i, 4.6 * j, 3.5 * k]
                if k < levels:
                    members[f"c{i}_{j}_{k}"] = (name(i, j, k), name(i, j, k + 1), [1, 0, 0])
                if k > 0 and i < n:
                    members[f"x{i}_{j}_{k}"] = (name(i, j, k), name(i + 1, j, k), [0, 0, 1])
                if k > 0 and j < n:
                    members[f"y{i}_{j}_{k}"] = (name(i, j, k), name(i, j + 1, k), [0, 0, 1])
    members = {key: {"start": a, "end": b, "section": "s", "material": "physmat:structural_steel", "orientation": o}
               for key, (a, b, o) in members.items()}
    return {"openphysics": "0.3", "name": f"grid_{n}x{n}x{levels}",
            "geometry": {"frame": {"version": 1, "length_unit": "m", "subdivision_count": parts, "nodes": nodes,
                                   "sections": {"s": {"shape": "rectangle", "width": "200 mm", "height": "300 mm"}},
                                   "members": members}},
            "physics": {"frame": {"type": cases.TYPE,
                                  "held": {name(i, j, 0): ["clamped"] for i in range(n + 1) for j in range(n + 1)},
                                  "nodal_loads": [{"node": name(i, j, levels), "force": ["1000 N", "0 N", "-1000000 N"]}
                                                  for i in range(n + 1) for j in range(n + 1)],
                                  "path": copy.deepcopy(path)}},
            "results": {"save_fields": True}}


#: the record's base64 arrays and digests (their bits differ with the BLAS kernel): (top-level key, inner keys or None
#: for every string below it)
ARRAYS = {"stations": None, "nodal": None, "modes": None, "prestress_normal_force": None, "result_sha256": None,
          "normal_stress_points": None,
          "model": {"nodes", "axes", "member_ends", "connectivity", "member_of_element", "element_part"}}


def skeleton(record):
    """The record with every number replaced by its JSON type and every base64 array or digest by its length: what a
    change of the record's layout changes and a change of the BLAS kernel does not."""
    def walk(tree, top, key):
        if isinstance(tree, dict):
            return {k: walk(v, top or k, k if top else None) for k, v in tree.items()}
        if isinstance(tree, list):
            return [walk(v, top, key) for v in tree]
        if isinstance(tree, bool) or tree is None:
            return tree
        if isinstance(tree, (int, float)):
            return type(tree).__name__
        if top in ARRAYS and key != "factor_name" and (ARRAYS[top] is None or key in ARRAYS[top]):
            return f"<{len(tree)} characters>"
        return tree
    return walk(copy.deepcopy(record), None, None)
