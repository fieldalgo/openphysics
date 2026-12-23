# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Holes through a tetrahedral mesh, as a tree-cotree gauge meets them (package-private).

A field of edge values that is curl-free, 0 on the flux walls and 0 in the conductors is the gradient of a potential,
which the tree removes, unless the mesh has a loop that neither walls nor conductors close: a void shaped like a ring.
Each independent loop leaves one more such field h on the cotree edges. It is in the kernel of K + c M for every c, so
the cotree block is singular, and a sparse LU need not notice.

For an edge load b, ``b @ h`` is its net current through the hole. A problem with a net current has no solution (a
winding around a core of infinite permeability); one without has a unique field B, and holding one edge per field h at
0 makes the matrix regular. Loads of the form K a or M a have no net current.

The fields are found from the faces alone, in integers: values known to be 0 determine others face by face; where that
stops, an edge gets a symbol and the relations between the symbols are solved exactly.
"""
from __future__ import annotations

from fractions import Fraction
from math import lcm

import numpy as np
import scipy.linalg as la

from .core.spaces import EdgeSpace3D, edge_ids

#: a load links a hole when its net current through it exceeds this part of its largest entry: rounding stays below
#: 1e-12, one turn through the hole gives about 6 and still 1e-6 beside 1e8 turns elsewhere
LINKED = 1e-8
#: every direct solve must reach this relative residual; a singular matrix with a net current gives 0.3 and more, sound
#: ones stay below 1e-10 in general, 3e-8 at a relative permeability of 1e6 and 3e-5 at 1e9
RESIDUAL = 1e-3

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"holes": True, "residual": True}

_SIGN = np.array([1, 1, -1])                                       # d(i, j) + d(j, k) - d(i, k) = 0 on a face i < j < k


def _faces(space: EdgeSpace3D) -> np.ndarray:
    """(F, 3) edges (i, j), (j, k), (i, k) of every face i < j < k."""
    t = np.sort(space.mesh.tets, axis=1)
    f = np.unique(np.concatenate([t[:, [0, 1, 2]], t[:, [0, 1, 3]], t[:, [0, 2, 3]], t[:, [1, 2, 3]]]), axis=0)
    return np.stack([edge_ids(space, f[:, pair]) for pair in ([0, 1], [1, 2], [0, 2])], axis=1)


def _null_space(relations) -> np.ndarray:
    """(p, h) integer basis of the solutions of relations @ x = 0, by exact elimination."""
    count, pivots = relations.shape[1], {}

    def subtract(row, factor, other, pivot):
        for k, v in other.items():
            if k != pivot:
                row[k] = row.get(k, 0) - factor*v
                if not row[k]:
                    del row[k]
    for values in relations.tolist():
        row = {j: Fraction(v) for j, v in enumerate(values) if v}
        for j in sorted(pivots):
            if j in row:
                subtract(row, row.pop(j), pivots[j], j)
        if row:
            j = min(row)
            row = {k: v/row[j] for k, v in row.items()}
            for other in pivots.values():
                if j in other:
                    subtract(other, other.pop(j), row, j)
            pivots[j] = row
    free = [j for j in range(count) if j not in pivots]
    basis = np.zeros((count, len(free)), dtype=np.int64)
    for n, j in enumerate(free):
        column = {j: Fraction(1), **{i: -row[j] for i, row in pivots.items() if j in row}}
        scale = lcm(*(v.denominator for v in column.values()))
        for i, v in column.items():
            basis[i, n] = int(v*scale)
    return basis


def hole_fields(space: EdgeSpace3D, zero_edges) -> np.ndarray:
    """(E, h) integer edge values of the curl-free fields that are 0 on ``zero_edges``: the edges of the flux walls, of
    the tree and of the conducting tetrahedra. h = 0 without a hole."""
    faces = _faces(space)
    known = np.zeros(space.num_edges, dtype=bool)
    known[zero_edges] = True
    value = np.zeros((space.num_edges, 0), dtype=np.int64)
    pending = np.arange(len(faces))
    while True:
        while len(pending):
            missing = ~known[faces[pending]]
            count = missing.sum(axis=1)
            single = count == 1
            if not single.any():
                break
            face, at = pending[single], np.argmax(missing[single], axis=1)
            edge, first = np.unique(faces[face, at], return_index=True)
            face, at = face[first], at[first]
            rest = np.einsum("j,fjp->fp", _SIGN, value[faces[face]])         # the unknown edge still holds 0
            value[edge] = -rest*_SIGN[at][:, None]
            known[edge] = True
            pending = pending[count > 0]
        left = np.flatnonzero(~known)
        if not len(left):
            break
        value = np.concatenate([value, np.zeros((len(value), 1), dtype=np.int64)], axis=1)
        value[left[0], -1] = 1
        known[left[0]] = True
        pending = np.flatnonzero(np.any(~known[faces], axis=1))
    if not value.shape[1]:
        return value
    return value @ _null_space(np.unique(np.einsum("j,fjp->fp", _SIGN, value[faces]), axis=0))


def net_currents(fields, load) -> np.ndarray:
    """(h,) the net current of an edge load through each hole.

    Compare it with the largest entry of the load. The terms of the sum itself are no measure: where the load at the
    hole is only rounding, they are as small as the sum."""
    return load @ fields


def held_edges(fields, edges) -> np.ndarray:
    """One of ``edges`` per field, such that no combination of the fields is 0 on all of them."""
    if not fields.shape[1]:
        return np.zeros(0, dtype=int)
    _, _, order = la.qr(fields[edges].T.astype(float), mode="economic", pivoting=True)
    return np.sort(np.asarray(edges)[order[:fields.shape[1]]])


def regular_edges(space: EdgeSpace3D, gauge, loads, *, conducting=None, per_ampere=True, measure=None) -> np.ndarray:
    """The cotree edges to solve for: all of them, or one less per hole through the mesh.

    loads: {name of the source: (E,) edge load}. A load with a net current through a hole is refused. conducting: (T,)
    mask of the tetrahedra whose conductivity takes part in the matrix. measure(load, fields): what the net current is
    compared with, instead of the largest entry (for tests)."""
    edges = gauge.cotree_edges
    if not INJECT["holes"]:
        return edges
    zero = [gauge.wall_edges, gauge.tree_edges]
    if conducting is not None:
        zero.append(np.unique(space.tet_edges[conducting]))
    fields = hole_fields(space, np.concatenate(zero))
    if not fields.shape[1]:
        return edges
    for name, load in loads.items():
        net = net_currents(fields, load)
        linked = np.flatnonzero(np.abs(net) > LINKED*(measure(load, fields) if measure else np.max(np.abs(load))))
        if len(linked):
            amount = f"{abs(net[linked[0]]):.4g} ampere-turns" + (" per ampere" if per_ampere else "")
            raise ValueError(
                f"{name} links a hole through the mesh: {amount} go through a void shaped like a ring that no flux "
                f"wall{'' if conducting is None else ' and no conductor'} closes. Its "
                "inductance would be infinite, as around a core of infinite permeability. Mesh the void with its "
                "material; or, if coils in series cancel there, give them as one coil with the sum of their current "
                "densities")
    return np.setdiff1d(edges, held_edges(fields, edges))


def checked(matrix, x, b, error=ValueError, what="the field system"):
    """x if matrix @ x = b to RESIDUAL, column by column; a sparse LU of a singular matrix need not fail."""
    size, left = np.linalg.norm(b, axis=0), np.linalg.norm(matrix @ x - b, axis=0)
    if INJECT["residual"] and not np.all(left <= RESIDUAL*size):
        worst = float(np.max(left/np.where(size > 0, size, 1.0)))
        raise error(f"{what} was solved to a relative residual of {worst:.3g} only (needed: {RESIDUAL:g}): the matrix "
                    "is singular or nearly so; check the mesh for extreme element sizes and the model for a part "
                    "without a unique solution")
    return x
