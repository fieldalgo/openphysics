# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents of the Studio large-displacement frame checks: Lee's frame with its members split, the space grid of
the cost fit, and the held-out pyramid (H-3D)."""
import copy

import frame_large_cases as cases

TYPE = "mechanics.frame_large_displacement3d"


def lee_parts(parts, path=None):
    """Lee's frame of the example (40 members) with every member split in ``parts``; another ``path`` if given."""
    doc = cases.lee_example()
    if parts > 1:
        doc["geometry"]["frame"]["subdivision_count"] = parts
    if path is not None:
        doc["physics"]["frame"]["path"] = copy.deepcopy(path)
    return doc


def space_grid(parts, n=4, factors=(0.25, 0.5, 0.75, 1.0)):
    """An n × n grid of 3 m steel columns, clamped at the base and joined at the top by beams in x and y (n² + 2n(n-1)
    members, 40 for n = 4), each split in ``parts``; vertical loads at the top nodes with a 2 % sideways part; load
    control by ``factors``."""
    nodes, members = {}, {}
    for i in range(n):
        for j in range(n):
            nodes[f"b{i}_{j}"] = [3.0 * i, 3.0 * j, 0.0]
            nodes[f"t{i}_{j}"] = [3.0 * i, 3.0 * j, 3.0]
            members[f"c{i}_{j}"] = {"start": f"b{i}_{j}", "end": f"t{i}_{j}", "section": "column",
                                    "material": "steel", "orientation": [1, 0, 0]}
            if i + 1 < n:
                members[f"x{i}_{j}"] = {"start": f"t{i}_{j}", "end": f"t{i + 1}_{j}", "section": "beam",
                                        "material": "steel", "orientation": [0, 0, 1]}
            if j + 1 < n:
                members[f"y{i}_{j}"] = {"start": f"t{i}_{j}", "end": f"t{i}_{j + 1}", "section": "beam",
                                        "material": "steel", "orientation": [0, 0, 1]}
    frame = {"version": 1, "length_unit": "m", "nodes": nodes,
             "sections": {"column": {"shape": "rectangle", "width": "0.2 m", "height": "0.2 m"},
                          "beam": {"shape": "rectangle", "width": "0.15 m", "height": "0.3 m"}},
             "members": members}
    if parts > 1:
        frame["subdivision_count"] = parts
    return {"openphysics": "0.3", "name": f"space_grid_{n}x{n}",
            "geometry": {"frame": frame},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": {"type": TYPE, "held": {f"b{i}_{j}": ["clamped"] for i in range(n) for j in range(n)},
                                  "nodal_loads": [{"node": f"t{i}_{j}", "force": ["4 kN", "2 kN", "-200 kN"]}
                                                  for i in range(n) for j in range(n)],
                                  "path": {"control": "load", "load_factors": list(factors)}}},
            "results": {"save_fields": True}}


def pyramid(path=None):
    """H-3D: a square pyramid of 4 truss bars (2 m base, apex 0.2 m up) on 4 steel beam columns 1 m tall at the base
    corners (clamped at the ground, each column in 4 parts), a downward apex load with 10 % of it in x and 5 % in y, by arc length to an apex
    displacement of -0.4 m."""
    corners = {"a": [0.0, 0.0], "b": [2.0, 0.0], "c": [2.0, 2.0], "d": [0.0, 2.0]}
    nodes = {"apex": [1.0, 1.0, 1.2]}
    members = {}
    for k, (x, y) in corners.items():
        nodes[f"g{k}"] = [x, y, 0.0]
        nodes[k] = [x, y, 1.0]
        members[f"col_{k}"] = {"start": f"g{k}", "end": k, "section": "column", "material": "steel",
                               "orientation": [1, 0, 0], "subdivision_count": 4}
        members[f"bar_{k}"] = {"start": k, "end": "apex", "section": "bar", "material": "steel", "kind": "truss"}
    frame = {"version": 1, "length_unit": "m", "nodes": nodes,
             "sections": {"column": {"shape": "rectangle", "width": "0.06 m", "height": "0.06 m"},
                          "bar": {"shape": "general", "cross_section_area": "0.0004 m^2",
                                  "second_moment_of_area": ["1e-8 m^4", "1e-8 m^4"], "torsion_constant": "1e-8 m^4",
                                  "shear_correction_factor": [1, 1]}},
             "members": members}
    p = path or {"control": "arc_length",
                 "arc_length": {"stop_displacement": {"node": "apex", "component": "uz", "value": "-0.4 m"},
                                "max_steps": 400}}
    return {"openphysics": "0.3", "name": "pyramid_on_columns",
            "geometry": {"frame": frame},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": {"type": TYPE, "held": {f"g{k}": ["clamped"] for k in corners},
                                  "nodal_loads": [{"node": "apex", "force": ["10 kN", "5 kN", "-100 kN"]}],
                                  "path": copy.deepcopy(p)}},
            "results": {"save_fields": True}}
