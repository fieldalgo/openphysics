# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The mean pressure of a boundary whose prescribed velocity jumps at a corner: an inlet beside a wall.

Near the corner the flow is slow, and in the frame of the boundary it is Taylor's scraper: with the neighbour at the angle
0 and the boundary at the angle a, u_r = f', u_theta = -f and f = A cos t + B sin t + C t cos t + D t sin t, the pressure is
p = (2 mu / r) (C cos t + D sin t). It is 2.1409 mu U / r on an inlet at a right angle to a wall at rest. The mean over the
boundary then grows with the logarithm of the element size, by ln 2 times the sum of r p over its corners, divided by its length,
for each halving, without a limit. In 3D the corners are edges, weighted by their lengths over the boundary's area.

That is the value of a slow flow. Where U h / nu is above about 1, inertia adds to it: INERTIA is fitted to four rows of a
channel at Reynolds numbers of 60 and 200 (lab, studies/conjugate-inlets, amendment 1)."""
from __future__ import annotations

import math

import numpy as np

#: the change of one halving is taken as the slow flow's times 1 + U h / (INERTIA nu)
INERTIA = 8.0


def corner_factor(jump_along, jump_into, angle) -> float:
    """r p / mu on the boundary at ``angle`` (rad, in the fluid) from its neighbour; the jump is the boundary's velocity minus
    the neighbour's, with its component along the neighbour, away from the corner, and the one from the neighbour into the fluid."""
    c, s = math.cos(angle), math.sin(angle)
    # f(0) = jump_into, f'(0) = -jump_along, f(angle) = f'(angle) = 0
    system = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 1.0, 0.0], [c, s, angle * c, angle * s],
              [-s, c, c - angle * s, s + angle * c]]
    _a, _b, big_c, big_d = np.linalg.solve(system, [jump_into, -jump_along, 0.0, 0.0])
    return float(2.0 * (big_c * c + big_d * s))


def _unit(v):
    return v / np.linalg.norm(v)


def _corner(jump, along_wall, along_boundary, inside):
    """``corner_factor`` from the directions, away from the corner, of the neighbour and of the boundary, and one from the
    neighbour to the ``inside`` of the fluid: the angle is the fluid's, from 0 to 2 pi (180 degrees: a slot in a flat wall)."""
    into = _unit(inside - (inside @ along_wall) * along_wall)
    angle = math.atan2(float(along_boundary @ into), float(along_boundary @ along_wall)) % (2.0 * math.pi)
    return corner_factor(float(jump @ along_wall), float(jump @ into), angle)


def _entry(total, size, reynolds):
    return {"per_halving": math.log(2.0) * total / size, "cell_reynolds_number": reynolds}


def _join(corners, size):
    """``corners``: [(weight mu factor, jump h / nu)]; None without a jump."""
    if not corners:
        return None
    slow = sum(c for c, _re in corners)
    out = _entry(slow, size, max(re for _c, re in corners))
    out["estimate"] = math.log(2.0) * sum(c * (1.0 + re / INERTIA) for c, re in corners) / size
    return out


def corners_2d(mesh, exterior, velocities, value_at, viscosity, density) -> dict:
    """``{tag: {"per_halving", "estimate" (Pa), "cell_reynolds_number"}}`` of the boundary tags whose edges have a velocity of
    ``velocities`` (first owner first) that jumps at a corner of the fluid, also of a side that holds a named inlet. ``exterior``: {(low, high): (a, b, triangle)}; ``value_at(value, point)``;
    ``viscosity`` and ``density`` (None: a flow without inertia) by region name."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    keys = {tag: {tuple(sorted(e)) for e in np.asarray(mesh.boundary_edges[tag], dtype=int).tolist()} for tag in velocities}
    owner = {}
    for tag, edges in keys.items():
        for e in edges:
            owner.setdefault(e, tag)
    at_node = {}
    for e in exterior:
        for n in e:
            at_node.setdefault(n, []).append(e)
    scale = max((float(np.linalg.norm(value_at(v, nodes[n]))) for t, v in velocities.items() for e in keys[t] for n in e),
                default=0.0)
    out = {}
    for tag, held in mesh.boundary_edges.items():
        edges, corners = {tuple(sorted(e)) for e in np.asarray(held, dtype=int).tolist()}, []
        for e in edges & owner.keys():
            for n in e:
                others = [o for o in at_node[n] if o != e]
                if len(others) != 1 or others[0] not in owner or owner[others[0]] == owner[e]:
                    continue                                                  # inside one name, or beside an open boundary
                other = others[0]
                jump = value_at(velocities[owner[e]], nodes[n]) - value_at(velocities[owner[other]], nodes[n])
                if np.linalg.norm(jump) <= 1e-9 * scale:
                    continue
                far = [nodes[k[0] if k[1] == n else k[1]] - nodes[n] for k in (other, e)]
                region = mesh.region_names[int(mesh.regions[exterior[e][2]])]
                inside = nodes[np.asarray(mesh.triangles[exterior[other][2]], dtype=int)].mean(axis=0) - nodes[n]
                rate = _corner(jump, _unit(far[0]), _unit(far[1]), inside)
                re = 0.0 if density is None else float(np.linalg.norm(jump) * np.linalg.norm(far[1]) * density[region]
                                                       / viscosity[region])
                corners.append((viscosity[region] * rate, re))
        size = sum(float(np.linalg.norm(nodes[a] - nodes[b])) for a, b in edges)
        joined = _join(corners, size)
        if joined:
            out[tag] = joined
    return out


def corners_3d(mesh, velocities, viscosity, density) -> dict:
    """As ``corners_2d`` on the tagged faces of a ``Mesh3D``, with constant velocities."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    owner, at_edge = {}, {}
    for tag, faces in mesh.tagged_faces.items():
        for f in np.asarray(faces, dtype=int).tolist():
            key = tuple(sorted(f))
            owner[key] = tag
            for a, b in ((0, 1), (0, 2), (1, 2)):
                at_edge.setdefault((key[a], key[b]), []).append(key)
    region_of, centre_of = {}, {}
    for t, r in zip(np.sort(np.asarray(mesh.tets, dtype=int), axis=1).tolist(), np.asarray(mesh.regions).tolist()):
        for skip in range(4):
            key = tuple(t[:skip] + t[skip + 1:])
            if key in owner:
                region_of[key], centre_of[key] = mesh.region_names[int(r)], nodes[t].mean(axis=0)
    scale = max((float(np.linalg.norm(v)) for v in velocities.values()), default=0.0)
    corners, areas = {}, {}
    for key, tag in owner.items():
        a, b, c = nodes[list(key)]
        areas[tag] = areas.get(tag, 0.0) + 0.5 * float(np.linalg.norm(np.cross(b - a, c - a)))
    for (i, j), faces in at_edge.items():
        if len(faces) != 2 or owner[faces[0]] == owner[faces[1]]:
            continue
        tags = [owner[f] for f in faces]
        if any(t not in velocities for t in tags):
            continue
        jump = np.asarray(velocities[tags[0]], dtype=float) - np.asarray(velocities[tags[1]], dtype=float)
        if np.linalg.norm(jump) <= 1e-9 * scale:
            continue
        line, length = _unit(nodes[j] - nodes[i]), float(np.linalg.norm(nodes[j] - nodes[i]))
        away = []
        for f in faces:
            v = nodes[next(k for k in f if k not in (i, j))] - nodes[i]
            away.append(v - (v @ line) * line)
        across = jump - (jump @ line) * line
        for mine, other, sign in ((0, 1, 1.0), (1, 0, -1.0)):
            region = region_of[faces[mine]]
            inside = centre_of[faces[other]] - nodes[i]
            rate = _corner(sign * across, _unit(away[other]), _unit(away[mine]), inside - (inside @ line) * line)
            re = 0.0 if density is None else float(np.linalg.norm(jump) * np.linalg.norm(away[mine]) * density[region]
                                                   / viscosity[region])
            corners.setdefault(tags[mine], []).append((length * viscosity[region] * rate, re))
    return {tag: _join(found, areas[tag]) for tag, found in corners.items()}
