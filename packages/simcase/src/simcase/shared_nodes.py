# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The current, charge or heat of a node that several boundary names hold at one value, divided between them.

A finite element solve gives one number per node of a fixed boundary: what the constraint puts in there. Where two
names meet, that number belongs to both, in proportion to the length (in 3D the area) of each name's facets at the
node, as ``galerkin.electrochemistry`` divides it. Two terminals side by side on a flat face then get equal currents."""
import numpy as np


def measures(nodes, facets, axisymmetric=False):
    """Length of the edges (F, 2), or area of the triangles (F, 3), of ``facets`` in the coordinates ``nodes``; the area
    an edge sweeps around the axis when ``axisymmetric``."""
    p = np.asarray(nodes, dtype=float)[np.asarray(facets, dtype=np.int64)]
    if p.shape[1] == 2:
        length = np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
        return length * 2.0 * np.pi * p[:, :, 0].mean(axis=1) if axisymmetric else length
    a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return 0.5 * np.linalg.norm(np.cross(a, b), axis=1)


def divided(facets, sizes, values, levels=None):
    """``{name: total}`` of the nodal ``values`` for the names that share a node with another; the other names are
    left out (their total is a plain sum, which the caller has).

    ``facets`` is ``{name: (F, n) node or dof ids}`` and ``sizes`` ``{name: (F,)}`` (``measures``). With ``levels``,
    ``{name: prescribed value}``, a node whose names prescribe different values is not divided: it goes whole to the
    first name, the one whose value it holds."""
    values = np.asarray(values)
    weight, holders = {}, {}
    for name, ids in facets.items():
        ids = np.asarray(ids, dtype=np.int64)
        lumped = np.zeros(len(values))
        np.add.at(lumped, ids.ravel(), np.repeat(np.asarray(sizes[name], dtype=float), ids.shape[1]))
        weight[name] = lumped
        for node in np.unique(ids).tolist():
            holders.setdefault(node, []).append(name)
    shared = {node: names for node, names in holders.items() if len(names) > 1}
    touching = {name for names in shared.values() for name in names}
    out = {}
    for name in facets:
        if name not in touching:
            continue
        own = np.flatnonzero(weight[name])
        share = np.ones(len(values))
        for node in own.tolist():
            names = shared.get(node)
            if names is None:
                continue
            if levels is not None and len({levels[n] for n in names}) > 1:
                share[node] = float(name == names[0])
            else:
                share[node] = weight[name][node] / sum(weight[n][node] for n in names)
        out[name] = np.sum(values[own] * share[own]).item()
    return out
