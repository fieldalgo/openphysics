# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-ACTUATION-MESH`` of ``em.electrostatic_actuation2d``: a limit voltage that a coarse mesh puts too high.

One or two elements through a beam bend it well enough for pull-in, but not for the stress at its supports, where a thin beam
gives way to short waves first: its limit came out up to 96 % too high, on the unsafe side, and called pull-in. The curve is
followed once more with every triangle split in four, and the two limits are compared. Short waves are judged point by point
from the stress, so a limit that they set can fall long after the bending has settled; it is compared on finer meshes too, there
with only the triangles split at the corners where a support meets the surface."""
from __future__ import annotations

import numpy as np

from .diagnostics import SOLVE_FAILED, not_checked

CODE = "W-ACTUATION-MESH"
#: how much higher than that of the split mesh the limit may be
LIMIT = 0.015
#: the limit is compared on a mesh with at most this many element layers in the solid
LAYERS = 2
#: ... and, where short waves set it, on one of at most this many nodes: above it only the corners that hold the solid are split
MOST_NODES = 250
#: how far from those corners the split may reach, in elements: none more, one, two, until the curve finds a limit
CORNER_LAYERS = 3


def split(mesh, points=None, reach=0.0):
    """``mesh`` with every triangle cut in four at the middles of its sides, or only those with a node within ``reach`` of one of the
    ``points`` (P, 2) and what the cut sides ask of their neighbours: a triangle with two or three is cut in four, one with one in two."""
    from galerkin.mesh import Mesh
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    count = len(nodes)
    sides = np.sort(np.stack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]], axis=1), axis=2)
    found, place = np.unique(sides[..., 0] * count + sides[..., 1], return_inverse=True)
    place = place.reshape(-1, 3)
    four = np.ones(len(triangles), dtype=bool)
    if points is not None:
        gap = np.min(np.linalg.norm(nodes[:, None] - np.asarray(points, dtype=float)[None], axis=2), axis=1)
        four = np.any(gap[triangles] <= reach, axis=1)
    while True:
        cut = np.zeros(len(found), dtype=bool)
        cut[place[four]] = True
        more = ~four & (np.count_nonzero(cut[place], axis=1) >= 2)
        if not np.any(more):
            break
        four |= more
    middle = np.full(len(found), -1)
    middle[cut] = count + np.arange(np.count_nonzero(cut))
    a, b, c = triangles[four].T
    ab, bc, ca = middle[place[four]].T
    parts, owner = [np.column_stack(t) for t in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))], [np.flatnonzero(four)] * 4
    for k in range(3):                                                             # one cut side: two triangles
        two = np.flatnonzero(~four & cut[place[:, k]])
        first, second, third = triangles[two][:, [k, (k + 1) % 3, (k + 2) % 3]].T
        m = middle[place[two, k]]
        parts += [np.column_stack([first, m, third]), np.column_stack([m, second, third])]
        owner += [two, two]
    whole = np.flatnonzero(~four & ~np.any(cut[place], axis=1))
    parts.append(triangles[whole])
    owner = np.concatenate([*owner, whole])
    edges = {}
    for tag, pairs in mesh.boundary_edges.items():
        pairs = np.asarray(pairs, dtype=int).reshape(-1, 2)
        m = middle[np.searchsorted(found, pairs.min(axis=1) * count + pairs.max(axis=1))]
        halved = m >= 0
        edges[tag] = np.vstack([np.column_stack([pairs[halved, 0], m[halved]]), np.column_stack([m[halved], pairs[halved, 1]]),
                                pairs[~halved]])
    return Mesh(np.vstack([nodes, (nodes[found[cut] // count] + nodes[found[cut] % count]) / 2]), np.vstack(parts),
                {tag: np.unique(pairs) for tag, pairs in edges.items()}, edges,
                None if mesh.regions is None else np.asarray(mesh.regions)[owner], mesh.region_names)


def held_corners(result):
    """``((P, 2) nodes at which the surface on the gap meets a support, the longest side of a triangle there)``."""
    model = result.model_mesh
    nodes, triangles = np.asarray(model.nodes, dtype=float), np.asarray(model.triangles, dtype=int)
    solid = np.asarray(model.regions) == list(model.region_names).index("solid")
    held = [np.asarray(pairs, dtype=int).ravel() for tag, pairs in model.boundary_edges.items() if tag.startswith("support:")]
    ids = np.intersect1d(np.intersect1d(triangles[solid], triangles[~solid]), np.concatenate(held))
    x = nodes[triangles[np.any(np.isin(triangles, ids), axis=1)]]
    return nodes[ids], float(np.linalg.norm(x - np.roll(x, 1, axis=1), axis=2).max(initial=0.0))


def wanted(result) -> str | None:
    """What of the mesh is split to compare the limit: ``"all"``, the triangles at the ``"corners"`` that hold it, or None."""
    waves = result.curve.stability_limit_reason == "short_waves"
    if result.solid_element_layers <= LAYERS or waves and len(result.mesh.nodes) <= MOST_NODES:
        return "all"
    return "corners" if waves and len(held_corners(result)[0]) else None


def _followed(result, mesh, maximum_travel):
    """``(limit, reason)`` of the curve on ``mesh``, the limit None when there is none up to ``maximum_travel``. A curve that stopped
    before it found one raises the solver's error."""
    import warnings

    from galerkin.electrostatic_actuation import ActuationConvergenceError, electrostatic_actuation_path_2d

    from .em_electrostatic_actuation2d import solver_arguments
    model, arguments, _layers = solver_arguments(result.doc, mesh, result.region_materials)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            curve = electrostatic_actuation_path_2d(model, maximum_travel=maximum_travel, **arguments)
        except ActuationConvergenceError as exc:                # a curve that stopped beyond the limit has answered
            curve = exc.path
            if curve is None or curve.stability_limit_electric_potential is None:
                raise
    return curve.stability_limit_electric_potential, curve.stability_limit_reason


def flag(result, maximum_travel):
    """Add the warning to the document of a run's ``result``."""
    from .em_electrostatic_actuation2d import common
    which = wanted(result)
    if which is None:
        return
    doc = result.doc
    try:
        if which == "all":
            finer, reason = _followed(result, split(result.mesh), maximum_travel)
        else:
            points, side = held_corners(result)
            for layers in range(CORNER_LAYERS):                 # Newton's method may stop on one mesh and not on the next
                try:
                    finer, reason = _followed(result, split(result.mesh, points, layers * side), maximum_travel)
                except SOLVE_FAILED:
                    if layers == CORNER_LAYERS - 1:
                        raise
                    continue
                if finer is not None:
                    break
    except SOLVE_FAILED as exc:
        not_checked(doc, "mesh.element_size", "the error that the mesh leaves in the limit voltage", exc)
        return
    if finer is None:
        return
    limit = result.usable_limit
    if limit is not None and limit <= finer * (1.0 + LIMIT):
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    _name, _p, path = common.entry(doc)
    first = "no limit was found up to maximum_travel" if limit is None else f"the limit is {limit:.6g} V"
    share = "" if limit is None else f", {100 * (1 - finer / limit):.2g} % lower,"
    waves = (" There short waves set it, judged from the stress at single points of the surface, and it can keep falling as the mesh is refined."
             if reason == "short_waves" else "")
    report_late(doc, Diagnostic(CODE, path, (
        f"the mesh is too coarse for the limit: {first} on it, and {finer:.6g} V{share} with {'every element' if which == 'all' else 'the elements at the held corners'} split in four. The first is too "
        f"high, on the unsafe side, and the real one may be lower than both.{waves} Halve mesh.element_size and compare "
        f"the two limits yourself: a finer mesh is not always checked, so that this warning goes proves nothing")))
