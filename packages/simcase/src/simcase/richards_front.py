# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far off the infiltrated amount of a ``flow.richards2d`` run is because of the elements at its wetting front.

Where a given head lets the water in, the mean conductivity of the element at the front lets the front run ahead by a part ``c`` of the
element's height ``dz``, so the amount is off by ``c dz / d`` with ``d`` the depth of the wet soil: too large, except where the
elements are several capillary lengths high. ``c`` was fitted to 1,054 columns, layered columns and strips: a polynomial in the logarithms of ``dz / L``, ``K_0 / K_wet`` and ``|h_0| / dz``, with
``L = int K dh / (K_wet - K_0)`` the capillary length between the initial and the wet head. Very few steps leave an error of
their own, and so does a head that changes within the steps, which take its value at their ends. A soil that the front has
passed keeps the error of its own elements, by the share of the resistance to the flow, or of the head lost, that it holds. docs/packages/simcase/richards2d.md has what it was judged on.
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
#: this times the part of the water that flowed out again is added: the outflow has an error of its own
BACK = 0.3
#: a part of the error that the message mentions
SAID = 0.01
#: the points within a step at which the course of a boundary's head is read
WITHIN = 40


def _distance(points, ends):
    """(P,) the distance of each point from the nearest of the segments ``ends`` (E, 2, 2)."""
    best = np.full(len(points), np.inf)
    for a, b in ends:
        along = b - a
        s = np.clip((points - a) @ along / (along @ along), 0.0, 1.0)
        best = np.minimum(best, np.linalg.norm(points - a - s[:, None] * along, axis=1))
    return best


def _free_ends(mesh, edges, held, whole) -> int:
    """How many ends of the boundary ``edges`` go on, less than 45 degrees off, as a boundary outside the nodes ``held``. An end
    that is none of the ``whole`` boundary is the water line of a level: the head falls to zero there, and it does not count."""
    nodes, triangles = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    sides = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    sides, times = np.unique(sides, axis=0, return_counts=True)
    outer, count = sides[times == 1], 0
    ends, uses = np.unique(edges, return_counts=True)
    all_ends, all_uses = np.unique(whole, return_counts=True)
    for end in np.intersect1d(ends[uses == 1], all_ends[all_uses == 1]):
        inside = nodes[end] - nodes[next(int(n) for edge in edges if end in edge for n in edge if n != end)]
        for edge in outer[(outer == end).any(axis=1)]:
            other = int(edge[0] if edge[1] == end else edge[1])
            on = nodes[other] - nodes[end]
            if other not in held and on @ inside > np.sqrt(0.5) * np.linalg.norm(on) * np.linalg.norm(inside):
                count += 1
    return count


def _held(result, key, name):
    """``(the edges of the boundary name that hold a head at some time, course)``: ``course(nodes, t)`` is the head that the
    boundary gives each node, -inf above a water level; None where it never changes."""
    given, edges = result.solver_arguments, np.asarray(result.mesh.boundary_edges[name])
    value, x, time = given[key][name], np.asarray(result.mesh.nodes), given["time"]
    if key == "prescribed_pressure_head":
        return edges, (lambda at, t: np.asarray(value(x[at], t), dtype=float)) if callable(value) else None
    g = np.asarray(given["gravity_direction"], dtype=float)
    z = -(x @ g) / np.linalg.norm(g)
    slack = 1e-9 * max(float(np.ptp(z)), float(np.abs(x).max()))

    def course(at, t):
        head = value(t) - z[at]
        return np.where(head >= -slack, np.maximum(head, 0.0), -np.inf)
    under = z <= max(value(t) if callable(value) else float(value) for t in time) + slack
    whole = under[edges].all(axis=1)
    return edges[whole if whole.any() else under[edges].any(axis=1)], course if callable(value) else None


def _drive(law, dry, at, course, time) -> float:
    """How much more the heads at the ends of the steps draw in than the heads that the boundary goes through: the sum of
    ``F = int K dh`` from the initial head over the steps against its integral over time. 1 for a constant head."""
    curve = -np.geomspace(-dry, 1e-6 * -dry, 2000)
    k = np.asarray(law.conductivity(pressure_head=curve))
    f = np.concatenate([[0.0], np.cumsum((k[1:] + k[:-1]) / 2 * np.diff(curve))])

    def draws(t):
        head = course(at, t)
        return float(np.mean(np.interp(np.minimum(head, 0.0), curve, f) + k[-1] * np.maximum(head, 0.0)))
    ends, whole = 0.0, 0.0
    for a, b in zip(time[:-1], time[1:]):
        values = [draws(t) for t in np.linspace(a, b, WITHIN + 1)]
        ends += values[-1] * (b - a)
        whole += (sum(values) - (values[0] + values[-1]) / 2) * (b - a) / WITHIN
    return ends / whole if whole > 0 else 1.0


def _capillary(law, dry, wet):
    """``(L, K_0 / K_wet, K_wet)`` between the initial head ``dry`` and the head ``wet`` behind the front; None without a contrast."""
    if not dry < min(wet, 0.0):
        return None
    curve = -np.geomspace(-dry, max(-wet, 1e-9), 2000)
    k = np.asarray(law.conductivity(pressure_head=curve))
    return (float(np.trapezoid(k, curve) / (k[-1] - k[0])), float(k[0] / k[-1]), float(k[-1])) if k[-1] > k[0] else None


def _passed(depth, whole_loss, at_front, soils, names, region, mine, ends, triangles, heads, z) -> list:
    """The soils between the boundary and the front's own one: ``dict(name, height, depth, length, dry, conductivity_ratio, share)``
    with ``depth`` the thickness of the layer and ``share`` the larger of two parts that it holds of the whole wet depth: of the
    resistance (thickness over the conductivity at the highest head that its near side has had), and of the total head lost at the
    last instant (``whole_loss``, from the boundary to the dry soil at the front)."""
    low, high = ends[triangles].min(axis=1), ends[triangles].max(axis=1)
    out, whole, total_head = [], 0.0, heads[-1] + z
    for i in np.unique(region[mine]):
        own = np.flatnonzero(mine & (region == i) & (low < depth))
        if not len(own):
            continue
        near, far = float(low[own].min()), min(float(high[own].max()), depth)
        nodes = np.unique(triangles[own])
        entry = nodes[ends[nodes] <= near + 1e-6 * depth]
        wet = float(np.minimum(heads[1:, entry], 0.0).mean(axis=1).max())
        dry = float(np.minimum(heads[0][triangles[own]], 0.0).mean())
        found = _capillary(soils[i], dry, wet)
        conductivity = found[2] if found else float(np.asarray(soils[i].conductivity(pressure_head=np.array([wet])))[0])
        leaving = nodes[np.abs(ends[nodes] - far) <= 1e-6 * depth]
        loss = float(total_head[entry].mean() - total_head[leaving].mean()) / whole_loss if len(leaving) and whole_loss > 0 else 0.0
        whole += (far - near) / conductivity
        if found and i != at_front:
            out.append(dict(name=names[i], height=float(np.median((high - low)[own])), depth=float(far - near), length=found[0], dry=dry,
                            conductivity_ratio=found[1], share=float((far - near) / conductivity), loss=min(max(loss, 0.0), 1.0)))
    return [{**layer, "share": max(layer["share"] / whole, layer["loss"])} for layer in out]


def fronts(result) -> dict:
    """``{name: dict(height, depth, length, dry, wet, conductivity_ratio, steps, largest_step, drive, free_ends, width, passed)}`` of the
    boundaries that hold a head and take water into soil that was unsaturated, at the last instant."""
    s, mesh, given = result.solved, result.mesh, result.solver_arguments
    heads, tags, courses = np.asarray(s.pressure_head), {}, {}
    for key in ("prescribed_pressure_head", "water_level_elevation"):
        for name in given.get(key) or {}:
            if float(np.asarray(s.cumulative_inflow_per_depth[name])[-1]) > 0:
                edges, course = _held(result, key, name)
                if len(edges):
                    tags[name], courses[name] = edges, course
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
    g = np.asarray(given["gravity_direction"], dtype=float)
    z = -(nodes @ g) / (np.linalg.norm(g) or 1.0)          # (0, 0) is no gravity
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
        here = int(np.bincount(region[at]).argmax())
        law = soils[here]
        # the initial head of the soil that took the water, by how much it took
        dry = float(gained[mine] @ np.minimum(heads[0][triangles[mine]], 0.0).mean(axis=1) / total)
        at_boundary = np.unique(edges)
        wet = float(np.minimum(heads[1:, at_boundary], 0.0).mean(axis=1).max())          # a head may have fallen again since
        capillary = _capillary(law, dry, wet)
        if capillary is None:
            continue
        fall = float(z[at_boundary].mean() - z[triangles[at]].mean()) / float(far[name][at].mean())          # of height, per distance
        lost = float(heads[-1, at_boundary].mean()) + fall * depth - dry
        flow = np.diff(np.asarray(s.cumulative_inflow_per_depth[name]))
        entered = np.maximum(flow, 0.0)
        time = np.asarray(given["time"], dtype=float)
        out[name] = dict(height=height, depth=depth, length=capillary[0], dry=dry, wet=wet,
                         conductivity_ratio=capillary[1], steps=int(np.sum(entered > 0)), largest_step=float(entered.max() / entered.sum()), returned=float(entered.sum() / flow.sum() - 1),
                         drive=_drive(law, dry, at_boundary, courses[name], time) if courses[name] else 1.0,
                         free_ends=_free_ends(mesh, edges, held, np.asarray(mesh.boundary_edges[name])), width=float(np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1).sum()),
                         passed=[] if len(soils) == 1 else _passed(depth, lost, here, soils, list(mesh.region_names), region, mine,
                                                                   _distance(nodes, nodes[edges]), triangles, heads, z))
    return out


def _ahead(front) -> float:
    """``c dz / d``: how far the elements let the front run ahead, over its depth (or the thickness of a layer that it passed)."""
    a = np.log10(front["height"] / front["length"])
    k = max(np.log10(max(front["conductivity_ratio"], 1e-300)), DRIEST)
    h = np.log10(-front["dry"] / front["height"])
    c = max(float(np.dot(FITTED, (1.0, a, a * a, k, k * k, a * k, h, h * h))), LEAST)
    return c * front["height"] / front["depth"]


def _worst_passed(front):
    """``(error, layer)`` of the passed soil whose own elements leave the largest error; ``(0.0, None)`` without one."""
    return max(((layer["share"] * _ahead(layer), layer) for layer in front.get("passed", ())), key=lambda one: one[0], default=(0.0, None))


def estimated_error(front) -> dict:
    """The parts of the relative error of the infiltrated amount: ``elements`` (at the front), ``passed`` (in a soil that the front has
    passed) and ``steps``, of which the largest counts, and beside them ``course``, the steps' part where the head changes within
    them, and ``back``, for water that flowed out again."""
    ends = FREE_END * front["free_ends"] * front["height"] / front["width"]
    return {"elements": _ahead(front) + ends, "passed": _worst_passed(front)[0], "steps": FEW_STEPS / max(front["steps"], 1),
            "course": abs(np.sqrt(front["drive"]) - 1.0), "back": BACK * front["returned"]}


def total(front) -> float:
    """The estimated relative error of the infiltrated amount."""
    e = estimated_error(front)
    return float(max(e["elements"], e["passed"], e["steps"]) + e["course"] + e["back"])


def unsure(front):
    """The passed soil that keeps an estimate below ``LIMIT`` only by its share, which is read roughly; None without one."""
    if total(front) > LIMIT:
        return None
    layer = max(front.get("passed", ()), key=_ahead, default=None)
    whole = {**front, "passed": [{**layer, "share": 1.0}]} if layer else front
    return layer if total(whole) > LIMIT else None


def unsure_text(name, front) -> str:
    """The sentence for a boundary with such a soil."""
    layer = unsure(front)
    return (f"how far off the water that entered at {name!r} is was not judged: the front has passed {layer['name']!r}, "
            f"{layer['depth']:.3g} m thick and {layer['depth'] / layer['height']:.2g} elements of {layer['height']:.3g} m, and how much "
            f"of its elements' error (about {100 * _ahead(layer):.2g} %) stays in the amount is not known; halve the elements there, "
            "or set resolution_check: true")


def advice(front) -> tuple[float, int, int]:
    """``(element height, steps, how many times shorter)`` that bring the estimate to about ``AIM``; the run's own height and
    steps, and 1, where they already do. What the course of the head leaves falls with the length of the steps, what flowed
    out again with both. The height is for the front and for the soils that it passed."""
    parts, height = estimated_error(front), front["height"]
    varies = parts["course"] + parts["back"]
    times = int(np.ceil(varies / (AIM / 2))) if varies > AIM / 2 else 1
    goal = AIM / 2 if times > 1 else AIM
    while estimated_error({**front, "height": height})["elements"] + parts["back"] * height / front["height"] > goal:
        height *= 0.95
    while any(layer["share"] * _ahead({**layer, "height": min(height, layer["height"])}) > goal for layer in front.get("passed", ())):
        height *= 0.95
    return height, max(front["steps"], int(np.ceil(FEW_STEPS / AIM))), times


def text(name, front) -> str:
    """The sentence for one boundary: how far off, why, and what would do."""
    e, off, layer = estimated_error(front), total(front), _worst_passed(front)[1]
    by_elements, by_passed = e["elements"] >= e["steps"], e["passed"] > max(e["elements"], e["steps"])
    out = (f"the water that entered at {name!r} is estimated to be about {100 * off:.2g} % off"
           + (", mostly too much" if (by_elements or by_passed) and front["drive"] >= 1 and not front["returned"] > 0.01 else ""))
    if by_passed:
        out += (f": the front has passed {layer['name']!r}, which holds {100 * layer['share']:.2g} % of the resistance to the flow and is "
                f"{layer['depth']:.3g} m thick, {layer['depth'] / layer['height']:.2g} elements of {layer['height']:.3g} m")
    elif by_elements:
        out += f": the wet soil is {front['depth']:.3g} m deep, {front['depth'] / front['height']:.2g} elements of {front['height']:.3g} m"
    else:
        out += f": it entered in {front['steps']} step{'s' * (front['steps'] > 1)}"
    if e["course"] > SAID:
        out += f"; the head there changes within the steps, which take its value at their ends ({100 * e['course']:.2g} %)"
    if e["back"] > SAID:
        out += f"; {100 * front['returned'] / (1 + front['returned']):.2g} % of the water flowed out again"
    if off > LIMIT:
        height, count, times = advice(front)
        where = "at the front" + (f" and in {layer['name']!r}" if e["passed"] > AIM / 2 else "")
        does = ([f"elements {height:.2g} m high {where}"] if height < front["height"] or times == 1 else []) + (
            [f"steps {times} times shorter where the head changes"] if times > 1 else [f"{count} steps"] if count > front["steps"] else [])
        does = " and ".join(does)
        out += f". {does[0].upper()}{does[1:]} should bring this to about {100 * AIM:.0f} %"
    return out
