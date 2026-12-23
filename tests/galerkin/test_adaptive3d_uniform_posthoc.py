# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc: uniform bisection of Kuhn meshes gives the finer grid's nodes and congruent Kuhn tetrahedra (U′).

POST HOC. Written after the registered check U ("three bisection sweeps of box_mesh(n) give box_mesh(2n)'s
tetrahedra") was seen to fail, and committed to the project's private research notes before it was run. U's
verdict stays "registered, not met": newest-vertex bisection arranges the half-size Kuhn tetrahedra as the
reflected Kuhn triangulation, not as box_mesh's. U′ accepts that arrangement. After k rounds of three bisection
sweeps of every tetrahedron, for box_mesh(1,1,1,n,n,n) (n = 1, 2; k = 1, 2) and the Fichera kuhn_mesh with cell 0.5
(k = 1):
1. the node set equals the finer Kuhn mesh's node set (bitwise; the coordinates are dyadic);
2. there are 8^k times as many tetrahedra;
3. every tetrahedron's vertices order into three single-axis steps of +-h along distinct axes (congruent to the
   finer grid's Kuhn simplex, mirror images included), compared exactly;
4. every volume is exactly h^3/6, measured exactly: each node maps to integer grid coordinates
   I = round((x - x0) / h) with x0 + h I equal to the node bitwise, and each tetrahedron's edge vectors in grid
   units have the integer determinant +-1 (computed in integers). The floating-point volume sum is reported only
   (it is within 1e-15 of the domain's here). The first post-hoc run checked the floating-point volumes against
   1e-15 instead (largest deviation 9.99e-16); the same property is now measured exactly, threshold unchanged;
5. Mesh3D.validate() reports nothing.
"""
from itertools import permutations

import numpy as np
import pytest

from adaptive3d_cases import fichera_cells
from galerkin import adaptive3d
from galerkin.adaptive3d import kuhn_mesh
from galerkin.mesh3d import box_mesh


def _refine(mesh, rounds):
    state = adaptive3d.KuhnBisection(mesh)
    for _ in range(3 * rounds):
        state.refine(np.arange(len(state.tets)))
    return state.mesh()


def _is_signed_kuhn_path(points, h):
    for order in permutations(range(4)):
        steps = np.diff(points[list(order)], axis=0)                   # (3, 3)
        nonzero = steps != 0.0
        if np.all(nonzero.sum(axis=1) == 1) and np.all(np.abs(steps[nonzero]) == h) \
                and len(set(np.argmax(nonzero, axis=1))) == 3:
            return True
    return False


def _integer_determinants(nodes, tets, origin, h):
    """Grid coordinates (checked to reproduce every node bitwise) and each tetrahedron's integer determinant."""
    grid = np.rint((nodes - origin) / h).astype(np.int64)
    assert np.array_equal(origin + h * grid.astype(float), nodes), "a node is not a grid point"
    e = grid[tets[:, 1:]] - grid[tets[:, :1]]                         # (T, 3, 3) integer edge vectors
    return (e[:, 0, 0] * (e[:, 1, 1] * e[:, 2, 2] - e[:, 1, 2] * e[:, 2, 1])
            - e[:, 0, 1] * (e[:, 1, 0] * e[:, 2, 2] - e[:, 1, 2] * e[:, 2, 0])
            + e[:, 0, 2] * (e[:, 1, 0] * e[:, 2, 1] - e[:, 1, 1] * e[:, 2, 0]))


def _fichera(cell):
    return kuhn_mesh(fichera_cells(cell), element_size=cell, position=(-1.0, -1.0, -1.0))


CASES = [("box n=1 k=1", lambda: box_mesh(1, 1, 1, 1, 1, 1), 1, lambda: box_mesh(1, 1, 1, 2, 2, 2), 1 / 2, 1.0, 0.0),
         ("box n=1 k=2", lambda: box_mesh(1, 1, 1, 1, 1, 1), 2, lambda: box_mesh(1, 1, 1, 4, 4, 4), 1 / 4, 1.0, 0.0),
         ("box n=2 k=1", lambda: box_mesh(1, 1, 1, 2, 2, 2), 1, lambda: box_mesh(1, 1, 1, 4, 4, 4), 1 / 4, 1.0, 0.0),
         ("box n=2 k=2", lambda: box_mesh(1, 1, 1, 2, 2, 2), 2, lambda: box_mesh(1, 1, 1, 8, 8, 8), 1 / 8, 1.0, 0.0),
         ("fichera 0.5 k=1", lambda: _fichera(0.5), 1, lambda: _fichera(0.25), 1 / 4, 7.0, -1.0)]


@pytest.mark.parametrize("label,initial,rounds,finer,h,volume,origin", CASES, ids=[c[0] for c in CASES])
def test_u_prime_posthoc_uniform_bisection_gives_congruent_kuhn_tetrahedra(label, initial, rounds, finer, h, volume,
                                                                            origin, record_property):
    start = initial()
    mesh = _refine(start, rounds)
    reference = finer()
    assert sorted(map(tuple, mesh.nodes)) == sorted(map(tuple, reference.nodes))                       # 1
    assert len(mesh.tets) == 8 ** rounds * len(start.tets)                                            # 2
    assert all(_is_signed_kuhn_path(mesh.nodes[t], h) for t in mesh.tets)                            # 3
    det = _integer_determinants(mesh.nodes, mesh.tets, origin, h)                                   # 4
    assert np.all(np.abs(det) == 1)
    record_property(f"u_prime_volume_sum_{label}", f"{abs(mesh.volumes().sum() - volume) / volume:.2e}")  # report
    assert mesh.validate() == []                                                                     # 5
