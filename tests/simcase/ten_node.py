# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A finite-element field at a point of one tetrahedron, without shape functions: the one polynomial of the element's degree
through its nodal values, fitted in x, y and z."""
import numpy as np


def field_at(result, tetrahedron, point, name, entry=...):
    """``result.name`` (nodes on the last but one axis) at ``point`` (m) of element ``tetrahedron`` of its own mesh."""
    mesh = result.quadratic if result.quadratic is not None else result.mesh
    nodes = np.asarray(mesh.tets)[tetrahedron]
    x = np.asarray(mesh.nodes)[nodes]
    centre, size = x.mean(axis=0), np.ptp(x)

    def terms(p):
        a, b, c = np.moveaxis((np.asarray(p) - centre) / size, -1, 0)
        linear = [np.ones_like(a), a, b, c]
        return np.stack(linear if len(nodes) == 4 else [*linear, a * a, b * b, c * c, a * b, b * c, c * a], axis=-1)
    return terms(point) @ np.linalg.solve(terms(x), np.asarray(getattr(result, name))[entry][nodes])
