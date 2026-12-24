# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-ACTUATION-MESH`` of ``em.electrostatic_actuation2d``: a limit voltage that a coarse mesh puts too high.

One or two elements through a beam bend it well enough for pull-in, but not for the stress at its supports, where a thin beam
gives way to short waves first: its limit came out up to 96 % too high, on the unsafe side, and called pull-in. The curve is
followed once more with every triangle split in four, and the two limits are compared. Short waves are judged point by point
from the stress, so a limit that they set can fall long after the bending has settled; it is compared on finer meshes too."""
from __future__ import annotations

import numpy as np

CODE = "W-ACTUATION-MESH"
#: how much higher than that of the split mesh the limit may be
LIMIT = 0.015
#: the limit is compared on a mesh with at most this many element layers in the solid
LAYERS = 2
#: ... and, where short waves set it, on one of at most this many nodes: more take minutes
MOST_NODES = 250


def split(mesh):
    """``mesh`` with every triangle cut in four at the middles of its sides."""
    from galerkin.mesh import Mesh
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    count = len(nodes)
    sides = np.sort(np.stack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]], axis=1), axis=2)
    found, place = np.unique(sides[..., 0] * count + sides[..., 1], return_inverse=True)
    a, b, c = triangles.T
    ab, bc, ca = (count + place.reshape(-1, 3)).T
    edges = {}
    for tag, pairs in mesh.boundary_edges.items():
        pairs = np.asarray(pairs, dtype=int).reshape(-1, 2)
        middle = count + np.searchsorted(found, pairs.min(axis=1) * count + pairs.max(axis=1))
        edges[tag] = np.vstack([np.column_stack([pairs[:, 0], middle]), np.column_stack([middle, pairs[:, 1]])])
    return Mesh(np.vstack([nodes, (nodes[found // count] + nodes[found % count]) / 2]),
                np.vstack([np.column_stack(t) for t in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))]),
                {tag: np.unique(pairs) for tag, pairs in edges.items()}, edges,
                None if mesh.regions is None else np.tile(np.asarray(mesh.regions), 4), mesh.region_names)


def wanted(result) -> bool:
    """Whether the mesh is coarse enough, or the limit local enough, to be compared."""
    return result.solid_element_layers <= LAYERS or (
        result.curve.stability_limit_reason == "short_waves" and len(result.mesh.nodes) <= MOST_NODES)


def flag(result, maximum_travel):
    """Add the warning to the document of a run's ``result``."""
    import warnings

    from galerkin.electrostatic_actuation import ActuationConvergenceError, electrostatic_actuation_path_2d

    from .em_electrostatic_actuation2d import common, solver_arguments
    if not wanted(result):
        return
    doc = result.doc
    model, arguments, _layers = solver_arguments(doc, split(result.mesh), result.region_materials)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            curve = electrostatic_actuation_path_2d(model, maximum_travel=maximum_travel, **arguments)
        except ActuationConvergenceError as exc:                # a curve that stopped beyond the limit has answered
            curve = exc.path
        except (ValueError, RuntimeError, MemoryError):
            return
    finer = None if curve is None else curve.stability_limit_electric_potential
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
             if curve.stability_limit_reason == "short_waves" else "")
    report_late(doc, Diagnostic(CODE, path, (
        f"the mesh is too coarse for the limit: {first} on it, and {finer:.6g} V{share} with every element split in four. The first is too "
        f"high, on the unsafe side, and the real one may be lower than both.{waves} Halve mesh.element_size and compare "
        f"the two limits yourself: a finer mesh is not always checked, so that this warning goes proves nothing")))
