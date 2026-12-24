# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far off the infiltrated amount of a ``flow.richards2d`` run is because of the elements at its wetting front.

Where a given head lets the water in, the mean conductivity of the element at the front lets the front run ahead by a part ``c`` of the
element's height ``dz``, so the amount is off by ``c dz / d`` with ``d`` the depth of the wet soil: too large, except where the
elements are several capillary lengths high. ``c`` was fitted to 1,054 columns, layered columns and strips: a polynomial in the logarithms of ``dz / L``, ``K_0 / K_wet`` and ``|h_0| / dz``, with
``L = int K dh / (K_wet - K_0)`` the capillary length between the initial and the wet head. Very few steps leave an error of
their own. docs/packages/simcase/richards2d.md has what it was judged on.
"""
from __future__ import annotations

import numpy as np

#: c = sum of these times (1, a, a^2, k, k^2, a k, h, h^2): a, k, h the decimal logarithms of dz/L, K_0/K_wet and |h_0|/dz
FITTED = (0.152, 0.048, -0.278, -0.014, -0.010, -0.075, 0.096, 0.116)
#: the least c, and the least log10(K_0/K_wet) that the fit has seen
LEAST, DRIEST = 0.2, -9.0
#: the error that n steps leave is taken as this over n
FEW_STEPS = 0.12
#: where the held boundary ends on a straight side the flux is singular: this times height over length, for each such end
FREE_END = 0.2
#: the estimate above which W-RICHARDS-FRONT-RESOLUTION is given, and what the named element height aims at
LIMIT, AIM = 0.05, 0.03


def _distance(points, ends):
    """(P,) the distance of each point from the nearest of the segments ``ends`` (E, 2, 2)."""
    best = np.full(len(points), np.inf)
    for a, b in ends:
        along = b - a
        s = np.clip((points - a) @ along / (along @ along), 0.0, 1.0)
        best = np.minimum(best, np.linalg.norm(points - a - s[:, None] * along, axis=1))
    return best


def _free_ends(mesh, edges, held) -> int:
    """How many ends of the boundary ``edges`` go on, less than 45 degrees off, as a boundary outside the nodes ``held``."""
    nodes, triangles = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    sides = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    sides, times = np.unique(sides, axis=0, return_counts=True)
    outer, count = sides[times == 1], 0
    ends, uses = np.unique(edges, return_counts=True)
    for end in ends[uses == 1]:
        inside = nodes[end] - nodes[next(int(n) for edge in edges if end in edge for n in edge if n != end)]
        for edge in outer[(outer == end).any(axis=1)]:
            other = int(edge[0] if edge[1] == end else edge[1])
            on = nodes[other] - nodes[end]
            if other not in held and on @ inside > np.sqrt(0.5) * np.linalg.norm(on) * np.linalg.norm(inside):
                count += 1
    return count


def fronts(result) -> dict:
    """``{name: dict(height, depth, length, dry, wet, conductivity_ratio, steps, free_ends, width)}`` of the boundaries that hold a head and take
    water into soil that was unsaturated, at the last instant."""
    s, mesh, given = result.solved, result.mesh, result.solver_arguments
    heads, tags = np.asarray(s.pressure_head), {}
    for key in ("prescribed_pressure_head", "water_level_elevation"):
        for name in given.get(key) or {}:
            if float(np.asarray(s.cumulative_inflow_per_depth[name])[-1]) > 0:
                tags[name] = np.asarray(mesh.boundary_edges[name])
    if not tags:
        return {}
    nodes, triangles = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    corners = nodes[triangles]
    one, two = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area, middle = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0]) / 2, corners.mean(axis=1)
    soil = given["soil"]
    region = np.zeros(len(triangles), dtype=int) if not isinstance(soil, dict) else np.asarray(mesh.regions)
    soils = [soil] if not isinstance(soil, dict) else [soil[n] for n in mesh.region_names]
    gained = np.zeros(len(triangles))
    for i, law in enumerate(soils):
        mine = region == i
        gained[mine] = np.mean(law.water_content(pressure_head=heads[-1][triangles[mine]]) - law.water_content(pressure_head=heads[0][triangles[mine]]), axis=1)
    gained = np.maximum(gained, 0.0) * area
    far = {name: _distance(middle, nodes[edges]) for name, edges in tags.items()}
    nearest = np.argmin(np.stack(list(far.values())), axis=0)
    held = {int(n) for edges in tags.values() for n in edges.ravel()}
    out = {}
    for j, (name, edges) in enumerate(tags.items()):
        mine = nearest == j
        total = gained[mine].sum()
        if not total > 0:
            continue
        depth = 2 * float(gained[mine] @ far[name][mine]) / total
        ends = _distance(nodes, nodes[edges])[triangles]
        low, high = ends.min(axis=1), ends.max(axis=1)
        at = mine & (low <= depth) & (high >= depth)
        if not at.any():
            continue
        height = float(np.median((high - low)[at]))
        law = soils[int(np.bincount(region[at]).argmax())]
        # the initial head of the soil that took the water, by how much it took
        dry = float(gained[mine] @ np.minimum(heads[0][triangles[mine]], 0.0).mean(axis=1) / total)
        wet = min(float(np.mean(heads[-1][np.unique(edges)])), 0.0)
        if not dry < wet:
            continue
        curve = -np.geomspace(-dry, max(-wet, 1e-9), 2000)
        k = np.asarray(law.conductivity(pressure_head=curve))
        if not k[-1] > k[0]:
            continue
        rate = np.diff(np.asarray(s.cumulative_inflow_per_depth[name])) > 0
        out[name] = dict(height=height, depth=depth, length=float(np.trapezoid(k, curve) / (k[-1] - k[0])), dry=dry, wet=wet,
                         conductivity_ratio=float(k[0] / k[-1]), steps=int(np.sum(rate)),
                         free_ends=_free_ends(mesh, edges, held), width=float(np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1).sum()))
    return out


def estimated_error(front) -> tuple[float, float]:
    """``(because of the elements, because of the steps)`` the relative errors of the infiltrated amount."""
    a = np.log10(front["height"] / front["length"])
    k = max(np.log10(max(front["conductivity_ratio"], 1e-300)), DRIEST)
    h = np.log10(-front["dry"] / front["height"])
    c = max(float(np.dot(FITTED, (1.0, a, a * a, k, k * k, a * k, h, h * h))), LEAST)
    ends = FREE_END * front["free_ends"] * front["height"] / front["width"]
    return c * front["height"] / front["depth"] + ends, FEW_STEPS / max(front["steps"], 1)


def advice(front) -> tuple[float, int]:
    """``(element height, steps)`` that bring both estimates to ``AIM``; the run's own where they already are."""
    height, steps = front["height"], front["steps"]
    while estimated_error({**front, "height": height})[0] > AIM:
        height *= 0.95
    return height, max(steps, int(np.ceil(FEW_STEPS / AIM)))


def text(name, front) -> str:
    """The sentence for one boundary: how far off, why, and what would do."""
    elements, steps = estimated_error(front)
    out = (f"the water that entered at {name!r} is estimated to be about {100 * max(elements, steps):.2g} % off"
           + (", mostly too much" if elements >= steps else ""))
    out += (f": the wet soil is {front['depth']:.3g} m deep, {front['depth'] / front['height']:.2g} elements of "
            f"{front['height']:.3g} m" if elements >= steps else f": it entered in {front['steps']} step{'s' * (front['steps'] > 1)}")
    if max(elements, steps) > LIMIT:
        height, count = advice(front)
        out += f". Elements {height:.2g} m high at the front" + (f" and {count} steps" if count > front["steps"] else "") + (
            f" should bring this to about {100 * AIM:.0f} %")
    return out
