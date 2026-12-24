# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What linear elements leave out of a steady temperature: its bend along every edge of the mesh.

The heat balance is solved again for the edge functions 4 l_i l_j alone, with the temperatures of the nodes kept. Their
amplitudes are how far the temperature at the middle of each edge is off the straight line between its ends. Unlike
q h^2/(8 k) with the smallest height h of an element, this knows the way the heat takes: along a wire whose elements are
longer than the wire is thick, and across a thin film. ``flag`` tells of it in the steady Joule documents, with the code and the
limit of ``source_resolution``."""
from __future__ import annotations

import numpy as np

from .source_resolution import BEND_LIMIT, CODE, _by_element, ambients

#: conjugate gradients stop at this relative residual, or after so many steps: an estimate needs no more
RESIDUAL, STEPS = 1e-2, 200


def edge_bends(mesh, conductivity, source, temperature, prescribed, natural):
    """``(edges (M, 2), bend (M,))``: node pairs and K. ``conductivity`` W/(m K) and ``source`` W/m^3 per element,
    ``prescribed`` the node sets of the boundaries of given temperature, ``natural`` the node tuples of the exterior faces with a
    heat flux or convection. On boundaries with a condition the bend is left at 0; the others are insulated."""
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
    for held in prescribed:
        given = np.zeros(len(nodes), dtype=bool)
        given[np.asarray(held, dtype=int)] = True
        free &= ~given[edges].all(axis=1)
    for faces in natural:
        faces = np.sort(np.asarray(faces, dtype=int).reshape(-1, size), axis=1)
        for a, b in zip(*np.triu_indices(size, 1)):
            free &= ~np.isin(found, faces[:, a] * len(nodes) + faces[:, b])
    out = np.zeros(len(edges))
    if not free.any():
        return edges, out
    number = np.cumsum(free) - 1
    right = np.bincount(place.ravel(), load.ravel(), len(edges))[free]
    rows, columns = np.repeat(place, len(first), axis=1).ravel(), np.tile(place, (1, len(first))).ravel()
    keep = free[rows] & free[columns]
    matrix = coo_matrix((local.ravel()[keep], (number[rows[keep]], number[columns[keep]])), shape=(len(right),) * 2).tocsr()
    out[free] = cg(matrix, right, rtol=RESIDUAL, maxiter=STEPS, M=diags(1.0 / matrix.diagonal()))[0]
    return edges, out


def flag(doc, mesh, arguments, temperature, joule_power_density):
    """Add ``W-SOURCE-RESOLUTION`` to ``doc`` for a Joule solve: the galerkin ``arguments`` of its heat, its nodal ``temperature``
    (N,) and the ``joule_power_density`` (E,) of its elements."""
    nodes, temperature = np.asarray(mesh.nodes, dtype=float), np.asarray(temperature, dtype=float)
    solid = nodes.shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=int)
    source = np.asarray(joule_power_density, dtype=float)
    conductivity = np.array(_by_element(arguments["thermal_conductivity"], mesh, len(cells), None), dtype=float)
    name, entry = next(iter(doc.si["physics"].items()))
    around = ambients(entry)
    span = max([float(temperature.max()), *around]) - min([float(temperature.min()), *around])
    corners = nodes[cells]
    longest = np.max([np.sum((corners[:, i] - corners[:, j]) ** 2, axis=1) for i in range(cells.shape[1]) for j in range(i)], axis=0)
    if not float(np.max(source * longest / (8.0 * conductivity))) > BEND_LIMIT * span:            # no edge can bend as much
        return
    tagged = mesh.tagged_faces if solid else mesh.boundary_edges
    natural = [tagged[tag] for key in ("convection", "inward_heat_flux") for tag in arguments.get(key) or ()]
    sets = [mesh.boundary.get(tag) for tag in entry.get("prescribed_temperature") or ()]
    prescribed = [list(arguments["prescribed_temperature"])] if any(s is None for s in sets) else sets
    edges, bend = edge_bends(mesh, conductivity, source, temperature, prescribed, natural)
    worst = int(np.argmax(np.abs(bend)))
    most = float(np.abs(bend[worst]))
    if not np.isfinite(most) or not most > BEND_LIMIT * span:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    beside = np.flatnonzero(np.isin(cells, edges[worst]).sum(axis=1) == 2)
    region = mesh.region_names[int(mesh.regions[beside[np.argmax(source[beside])]])] if getattr(mesh, "region_names", None) else None
    length = float(np.linalg.norm(nodes[edges[worst, 0]] - nodes[edges[worst, 1]]))
    span = max(span, most)                                    # one element between two cold walls: the nodes know no rise at all
    finer = 1.5 * (most / (BEND_LIMIT * span)) ** 0.5                       # a margin: the span moves with the answer
    report_late(doc, Diagnostic(CODE, f"physics.{name}.prescribed_electric_potential", (
        f"the heat of the current in {f'region {region!r}' if region else 'the body'} bends the temperature by {most:.3g} K along one "
        f"element edge ({length:.3g} m long), {100 * most / span:.3g} % of the temperature span of {span:.4g} K, and a linear element is "
        "straight: the temperatures there are off by about as much, and so is the current where the conductivity follows the "
        f"temperature. Use elements of about {length / finer:.2g} m there")))
