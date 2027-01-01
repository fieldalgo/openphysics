# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What linear elements leave out of a steady temperature: its bend along every edge of the mesh.

The heat balance is solved again for the edge functions 4 l_i l_j alone, with the temperatures of the nodes kept. Their
amplitudes are how far the temperature at the middle of each edge is off the straight line between its ends. Unlike
q h^2/(8 k) with the smallest height h of an element, this knows the way the heat takes: along a wire whose elements are
longer than the wire is thick, and across a thin film. ``flag`` tells of it in the steady Joule documents, with the code and the
limit of ``source_resolution``."""
from __future__ import annotations

from math import factorial

import numpy as np

from .source_resolution import BEND_LIMIT, CODE, _by_element, ambients

#: conjugate gradients stop at this relative residual, or after so many steps: an estimate needs no more
RESIDUAL, STEPS = 1e-2, 200


def natural_faces(tagged, arguments):
    """``edge_bends``'s ``natural`` of the galerkin ``arguments`` of a heat solve: [(faces, W/(m^2 K), ambient K, W/m^2 in)]."""
    return [(tagged[tag], float(h), float(ambient), 0.0) for tag, (h, ambient) in (arguments.get("convection") or {}).items()] + [
        (tagged[tag], 0.0, 0.0, float(flux)) for tag, flux in (arguments.get("inward_heat_flux") or {}).items()]


def on_faces(edges, faces, size, count):
    """(M,) whether each of ``edges`` is an edge of ``faces``, (F, size) nodes. Two nodes of given temperature are not enough: an
    edge between two cold walls has both ends on one, and its middle is free."""
    faces = np.sort(np.asarray(faces, dtype=int).reshape(-1, size), axis=1)
    a, b = np.triu_indices(size, 1)
    return np.isin(edges.min(axis=1) * count + edges.max(axis=1), (faces[:, a] * count + faces[:, b]).ravel())


def sides(mesh, tag):
    """(F, 2) nodes of the edges that a 2D document's boundary name holds: a side, or a selection, which can lie inside."""
    chosen = mesh.boundary_edges[tag] if tag in mesh.boundary_edges else (getattr(mesh, "selection_edges", None) or {}).get(tag, ())
    return np.asarray(chosen, dtype=int).reshape(-1, 2)


def _areas(nodes, faces):
    """(F,) the length of each segment or the area of each triangle."""
    sides = nodes[faces[:, 1:]] - nodes[faces[:, :1]]
    return np.linalg.norm(sides[:, 0], axis=1) if nodes.shape[1] == 2 else 0.5 * np.linalg.norm(np.cross(sides[:, 0], sides[:, 1]), axis=1)


def _mean(corners, *which):
    """The mean over a segment or triangle of the product of its barycentric coordinates ``which``."""
    powers = np.prod([factorial(which.count(c)) for c in range(corners)])
    return factorial(corners - 1) * powers / factorial(corners - 1 + len(which))


def edge_bends(mesh, conductivity, source, temperature, prescribed, natural):
    """``(edges (M, 2), bend (M,))``: node pairs and K. ``conductivity`` W/(m K) and ``source`` W/m^3 per element,
    ``prescribed`` the faces (their nodes) of given temperature, on whose edges the bend is 0, ``natural`` the exterior faces with
    convection or a heat flux, as ``natural_faces`` gives them; the other faces are insulated."""
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import cg
    nodes, temperature = np.asarray(mesh.nodes, dtype=float), np.asarray(temperature, dtype=float)
    most = float(np.max(conductivity))                                                   # any conductivity stays in range
    conductivity, source = conductivity / most, source / most
    solid = nodes.shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=int)
    size, corners = nodes.shape[1], cells.shape[1]
    sides = nodes[cells[:, 1:]] - nodes[cells[:, :1]]
    volume = np.abs(np.linalg.det(sides)) / (6.0 if solid else 2.0)
    inner = np.swapaxes(np.linalg.inv(sides), 1, 2)                                      # (E, d, d) gradients of l_1 ...
    gradient = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)        # (E, d + 1, d)
    first, second = np.triu_indices(corners, 1)
    pairs = np.sort(np.stack([cells[:, first], cells[:, second]], axis=2), axis=2)       # (E, P, 2)
    key = pairs[..., 0] * len(nodes) + pairs[..., 1]
    found, place = np.unique(key, return_inverse=True)
    place = place.reshape(key.shape)
    edges = np.column_stack([found // len(nodes), found % len(nodes)])

    dot = np.einsum("eid,ejd->eij", gradient, gradient)
    equal = np.eye(corners)
    weight = conductivity * volume
    share = 1.0 / ((size + 1) * (size + 2))
    local = np.zeros((len(cells), len(first), len(first)))
    for p, (i, j) in enumerate(zip(first, second)):
        for r, (m, n) in enumerate(zip(first, second)):
            local[:, p, r] = 16 * share * weight * (
                (1 + equal[i, m]) * dot[:, j, n] + (1 + equal[i, n]) * dot[:, j, m]
                + (1 + equal[j, m]) * dot[:, i, n] + (1 + equal[j, n]) * dot[:, i, m])
    slope = np.einsum("ei,eid->ed", temperature[cells], gradient)
    flow = np.einsum("ed,eid->ei", slope, gradient)
    load = 4 * share * (source * volume)[:, None] - 4 * (weight / (size + 1))[:, None] * (flow[:, first] + flow[:, second])

    free = np.ones(len(edges), dtype=bool)
    for faces in prescribed:
        free &= ~on_faces(edges, faces, size, len(nodes))
    right = np.bincount(place.ravel(), load.ravel(), len(edges))
    rows, columns, values = [np.repeat(place, len(first), axis=1).ravel()], [np.tile(place, (1, len(first))).ravel()], [local.ravel()]
    a, b = np.triu_indices(size, 1)
    for faces, coefficient, ambient, flux in natural:                       # h (ambient - T) + q over the edge functions there
        faces = np.sort(np.asarray(faces, dtype=int).reshape(-1, size), axis=1)
        own = np.searchsorted(found, faces[:, a] * len(nodes) + faces[:, b])
        area = _areas(nodes, faces) / most
        inward = coefficient * (ambient - temperature[faces]) + flux                                      # (F, d) at the nodes
        moment = np.array([[4 * _mean(size, i, j, c) for c in range(size)] for i, j in zip(a, b)])
        right += np.bincount(own.ravel(), (area[:, None] * (inward @ moment.T)).ravel(), len(edges))
        mass = np.array([[16 * _mean(size, i, j, m, n) for m, n in zip(a, b)] for i, j in zip(a, b)])
        rows.append(np.repeat(own, len(a), axis=1).ravel())
        columns.append(np.tile(own, (1, len(a))).ravel())
        values.append((coefficient * area[:, None, None] * mass).ravel())
    out = np.zeros(len(edges))
    if not free.any():
        return edges, out
    number = np.cumsum(free) - 1
    right, rows, columns, values = right[free], *map(np.concatenate, (rows, columns, values))
    keep = free[rows] & free[columns]
    matrix = coo_matrix((values[keep], (number[rows[keep]], number[columns[keep]])), shape=(len(right),) * 2).tocsr()
    size = float(np.max(np.abs(right)))
    if 0 < size < np.inf:                                                                # any heat stays in range
        out[free] = size * cg(matrix, right / size, rtol=RESIDUAL, maxiter=STEPS, M=diags(1.0 / matrix.diagonal()))[0]
    return edges, out


def _through(nodes, cells, natural, temperature):
    """(E,) W/m^3: the heat through the faces ``natural`` of each element, in or out, over its volume; roughly, for the check that
    saves the solve: at the node of a face where it is least."""
    at_node = np.zeros(len(nodes))
    for faces, coefficient, ambient, flux in natural:
        faces = np.asarray(faces, dtype=int)
        at_node[faces] = np.maximum(at_node[faces], np.abs(coefficient * (ambient - temperature[faces]) + flux))
    sides = nodes[cells[:, 1:]] - nodes[cells[:, :1]]
    volume = np.abs(np.linalg.det(sides)) / factorial(nodes.shape[1])
    loss = np.zeros(len(cells))
    for left_out in range(cells.shape[1]):
        face = np.delete(cells, left_out, axis=1)
        loss += _areas(nodes, face) * at_node[face].min(axis=1)
    return loss / volume


def flag(doc, mesh, arguments, temperature, joule_power_density, prescribed, coupled=False, looped=False, beyond=()):
    """Add ``W-SOURCE-RESOLUTION`` to ``doc`` for a Joule solve: the mesh with the tags of its heat, the galerkin ``arguments`` of the
    heat, its nodal ``temperature`` (N,), the ``joule_power_density`` (E,) of its elements and the faces of given temperature.
    ``coupled``: the heat solve of a physics entry whose source per element came through a coupling; the warning is then at
    that entry's ``heat_source_density`` and names the coupled source. ``looped``: the conductivity behind that source follows
    this temperature (a loop of a multiphysics document); the warning then names the current too. ``beyond``: temperatures of
    the same solve outside ``mesh``, which is then a part of its mesh; they count for the span."""
    nodes, temperature = np.asarray(mesh.nodes, dtype=float), np.asarray(temperature, dtype=float)
    solid = nodes.shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=int)
    source = np.asarray(joule_power_density, dtype=float)
    conductivity = np.array(_by_element(arguments["thermal_conductivity"], mesh, len(cells), None), dtype=float)
    name, entry = next(iter(doc.si["physics"].items()))
    around = [*ambients(entry), *beyond]
    span = max([float(temperature.max()), *around]) - min([float(temperature.min()), *around])
    corners = nodes[cells]
    longest = np.max([np.sum((corners[:, i] - corners[:, j]) ** 2, axis=1) for i in range(cells.shape[1]) for j in range(i)], axis=0)
    natural = natural_faces(mesh.tagged_faces if solid else mesh.boundary_edges, arguments)
    if not float(np.max((source + _through(nodes, cells, natural, temperature)) * longest / (8.0 * conductivity))) > BEND_LIMIT * span:
        return                                                                                    # no edge can bend as much
    edges, bend = edge_bends(mesh, conductivity, source, temperature, prescribed, natural)
    worst = int(np.argmax(np.abs(bend)))
    most = float(np.abs(bend[worst]))
    if not np.isfinite(most) or not most > BEND_LIMIT * span:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    beside = np.flatnonzero(np.isin(cells, edges[worst]).sum(axis=1) == 2)
    region = mesh.region_names[int(mesh.regions[beside[np.argmax(source[beside])]])] if getattr(mesh, "region_names", None) else None
    along = np.abs(nodes[edges[worst, 0]] - nodes[edges[worst, 1]])
    length, cell = float(np.linalg.norm(along)), float(along.max())        # an element size is that of the cells, not of their diagonals
    span = max(span, most)                                    # one element between two cold walls: the nodes know no rise at all
    finer = 1.5 * (most / (BEND_LIMIT * span)) ** 0.5                       # a margin: the span moves with the answer
    if coupled:
        heat = "the coupled heat source" + (" and the heat through the surface" if natural else "")
        report_late(doc, Diagnostic(CODE, f"physics.{name}.heat_source_density", (
            f"{heat} in {f'region {region!r}' if region else 'the body'} bends the temperature by {most:.3g} K along one "
            f"element edge ({length:.3g} m long), {100 * most / span:.3g} % of the temperature span of {span:.4g} K, and a linear element is "
            "straight: the temperatures there are off by about as much"
            + (", and so is the current, whose conductivity follows the temperature; close to the end of the steady states both "
               "errors are larger than this" if looped else "")
            + f". Use elements of about {cell / finer:.2g} m there")))
        return
    heat = "the heat of the current" + (" and the heat through the surface" if natural else "")
    report_late(doc, Diagnostic(CODE, f"physics.{name}.prescribed_electric_potential", (
        f"{heat} in {f'region {region!r}' if region else 'the body'} bends the temperature by {most:.3g} K along one "
        f"element edge ({length:.3g} m long), {100 * most / span:.3g} % of the temperature span of {span:.4g} K, and a linear element is "
        "straight: the temperatures there are off by about as much, and so is the current where the conductivity follows the "
        f"temperature. Use elements of about {cell / finer:.2g} m there")))
