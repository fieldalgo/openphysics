# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether a contact solve had enough elements (package-private; ``mechanics.contact2d`` and ``mechanics.contact3d``).

``W-CONTACT-RESOLUTION`` says one of two things about a pair. The surfaces overlap and yet no slave node carries a
pressure: the solve judges contact by the gap averaged around a node, and a zone smaller than an element leaves that
average open. Or the contact zone holds few elements, or the pressures of neighbouring nodes alternate, and the largest
one (with few elements the force too) depends on the mesh. Nothing here changes the answer."""
from __future__ import annotations

import numpy as np

WARNING = "W-CONTACT-RESOLUTION"
#: elements from the middle of the contact zone to its edge below which a pair is reported
ELEMENTS = 6.0
#: overlap, as a fraction of the model's size, above which a pair without a contact node is reported
OVERLAP = 1e-9
#: how far the largest nodal pressure may stand above the average around its node, as a fraction
ALTERNATING = 0.12
_CHUNK = 256


def _facets(body, tag):
    """The slave or master facets of a body, wound outward: (F, 2) edges or (F, 3) triangles."""
    mesh = body.mesh
    if np.shape(mesh.nodes)[1] == 3:
        return np.asarray(mesh.tagged_faces[tag], dtype=int)
    edges = np.array(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    third = {}
    for t in np.asarray(mesh.triangles, dtype=int).tolist():
        for i in range(3):
            third[frozenset((t[i], t[i - 1]))] = t[i - 2]
    x = np.asarray(mesh.nodes, dtype=float)
    inside = x[[third[frozenset(e)] for e in edges.tolist()]] - x[edges[:, 0]]
    along = x[edges[:, 1]] - x[edges[:, 0]]
    turned = along[:, 1] * inside[:, 0] - along[:, 0] * inside[:, 1] > 0        # the body lies left of an edge
    edges[turned] = edges[turned][:, ::-1]
    return edges


def _outward(points):
    """Unit normals of (F, d, d) facets: right of an edge, by the right-hand rule of a triangle."""
    side = points[:, 1:] - points[:, :1]
    n = np.stack([side[:, 0, 1], -side[:, 0, 0]], 1) if points.shape[2] == 2 else np.cross(side[:, 0], side[:, 1])
    return n / np.maximum(np.linalg.norm(n, axis=1), np.finfo(float).tiny)[:, None]


def _size(points):
    """The element size of (F, d, d) facets: an edge's length, a triangle's leg."""
    side = points[:, 1:] - points[:, :1]
    if points.shape[2] == 2:
        return np.linalg.norm(side[:, 0], axis=1)
    return np.sqrt(np.linalg.norm(np.cross(side[:, 0], side[:, 1]), axis=1))


def _deepest(points, facets, normals):
    """How far one of ``points`` lies behind one of the facets it projects onto; at most the facet's size counts."""
    worst, size = 0.0, _size(facets)
    side = np.swapaxes(facets[:, 1:] - facets[:, :1], 1, 2)                     # (F, d, d - 1)
    solve = np.linalg.pinv(side)
    for first in range(0, len(points), _CHUNK):
        away = points[first:first + _CHUNK, None] - facets[None, :, 0]
        depth = -np.einsum("pfk,fk->pf", away, normals)
        at = np.einsum("fik,pfk->pfi", solve, away)
        on = (at >= -1e-9).all(2) & (at.sum(2) <= 1 + 1e-9) & (depth <= size)
        worst = max(worst, float(np.where(on, depth, 0.0).max(initial=0.0)))
    return worst


def overlap(bodies, pair, displacement, tip=None):
    """m: how deep the two surfaces of a pair reach into each other in the solved state, 0 when they do not. ``tip`` is
    the point of a round rigid surface that is nearest the slave, before its motion."""
    k, tag = pair.slave
    x = np.asarray(bodies[k].mesh.nodes, dtype=float) + np.asarray(displacement[k], dtype=float)
    slave = _facets(bodies[k], tag)
    if hasattr(pair.master, "prescribed_displacement"):
        move = np.asarray(pair.master.prescribed_displacement, dtype=float)
        y = np.asarray(pair.master.nodes, dtype=float) + move
        master = np.asarray(pair.master.triangles, dtype=int) if x.shape[1] == 3 else np.stack(
            [np.arange(len(y) - 1), np.arange(1, len(y))], 1)
        points = y if tip is None else np.vstack((y, np.asarray(tip, dtype=float) + move))
    else:
        j, other = pair.master
        y = np.asarray(bodies[j].mesh.nodes, dtype=float) + np.asarray(displacement[j], dtype=float)
        master = _facets(bodies[j], other)
        points = y[np.unique(master)]
    front, n = x[slave], _outward(x[slave])
    back, m = y[master], _outward(y[master])
    if x.shape[1] == 2 and hasattr(pair.master, "prescribed_displacement") and (m @ n.mean(0)).mean() > 0:
        back, m = back[:, ::-1], -m                                             # a rigid polyline runs either way
    return max(_deepest(points, front, n), _deepest(x[np.unique(slave)], back, m))


def elements_to_edge(body, tag, nodes, active):
    """The largest distance from a node in contact to the nearest one that is open, in elements: the radius or half
    width of the contact zone. Infinite when no paired node is open, 0 when none is in contact."""
    active = np.asarray(active, dtype=bool)
    if not active.any():
        return 0.0
    if active.all():
        return np.inf
    x, nodes = np.asarray(body.mesh.nodes, dtype=float), np.asarray(nodes, dtype=int)
    facets = _facets(body, tag)
    held = np.zeros(len(x), bool)
    held[nodes[active]] = True
    size = float(_size(x[facets[held[facets].any(1)]]).mean())
    far, still = 0.0, x[nodes[~active]]
    inside = x[nodes[active]]
    for first in range(0, len(inside), _CHUNK):
        gap = np.linalg.norm(inside[first:first + _CHUNK, None] - still[None], axis=2).min(1)
        far = max(far, float(gap.max()))
    return far / size


def above_average(body, tag, nodes, pressure):
    """How far the largest nodal pressure stands above the largest average around a node (weighted by the node's shape
    function), as a fraction. Neighbours that alternate raise it; a smooth peak over many elements does not."""
    x = np.asarray(body.mesh.nodes, dtype=float)
    facets = _facets(body, tag)
    p = np.zeros(len(x))
    p[np.asarray(nodes, dtype=int)] = np.asarray(pressure, dtype=float)
    d = facets.shape[1]
    area = _size(x[facets]) ** (d - 1)
    total, weight = np.zeros(len(x)), np.zeros(len(x))
    for i in range(d):                                       # the integrals of phi_i phi_j and of phi_i on a facet
        np.add.at(total, facets[:, i], area / (d + 1) * (p[facets].sum(1) + p[facets[:, i]]))
        np.add.at(weight, facets[:, i], area)
    average = float((total[weight > 0] / weight[weight > 0]).max(initial=0.0))
    return float(p.max(initial=0.0)) / average - 1.0 if average > 0.0 else 0.0


def in_contact(contact):
    """The mask of the nodes of an engine's contact surface that carry a pressure."""
    if hasattr(contact, "state"):
        return np.asarray(contact.state) > 0
    return np.isin(np.asarray(contact.nodes), np.asarray(contact.active))


def messages(names, steps, solved, extent, element_size, tips):
    """``[(pair name, text)]`` for the pairs of a run. ``steps``: ``[(bodies, contact pairs)]`` and ``solved``, the
    engine's ``[(displacement of each body, contact of each pair)]``, one per load step."""
    out = []
    for k, name in enumerate(names):
        missed = 0.0
        for (bodies, pairs), (displacement, contact) in zip(steps, solved):
            if not in_contact(contact[k]).any():
                missed = max(missed, overlap(bodies, pairs[k], displacement, tips.get(name)))
        if missed > OVERLAP * extent:
            out.append((name, f"contact.{name}: the surfaces overlap by {missed:.3g} m and yet no node is in contact, so "
                              "the pair carries no force: the contact zone is smaller than an element. Refine the mesh "
                              f"there (mesh.element_size is {element_size:.3g} m) until the zone holds several elements"))
            continue
        bodies, pairs = steps[-1]
        slave, tag = pairs[k].slave
        last = solved[-1][1][k]
        found = elements_to_edge(bodies[slave], tag, last.nodes, in_contact(last))
        if 0.0 < found < ELEMENTS:
            force = ("the force by about 10 % at 2 and 30 % or more below 1" if len(bodies[slave].mesh.nodes[0]) == 3
                     else "the force by up to 10 % at 1 and more below")
            out.append((name, f"contact.{name}: the contact zone is only about {found:.2g} elements from its middle to its "
                              "edge. With so few the largest pressure depends on the mesh, by 10 to 50 % at 4 elements and "
                              f"by a factor of up to 3 at 1 to 2, and {force}. Before using them, refine the mesh there to "
                              f"about {element_size * found / ELEMENTS:.2g} m"))
        elif ELEMENTS <= found < np.inf:
            above = above_average(bodies[slave], tag, last.nodes, last.contact_pressure)
            if above > ALTERNATING:
                out.append((name, f"contact.{name}: the largest pressure is {100 * above:.2g} % above the average around its "
                                  "node: the pressures of neighbouring nodes alternate, as they do with linear elements at a "
                                  "Poisson's ratio near 0.5. The largest pressure is too high by that much or more; the "
                                  "contact force is not affected in this way"))
    return out
