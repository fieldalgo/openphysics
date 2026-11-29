# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat: the observed order on a smooth field (slice 4, Q4).

T = sin(pi x) sin(pi y) sinh(sqrt(2) pi z) / sinh(sqrt(2) pi) on the unit cube: harmonic, so there
is no source, and k = 1. Every face is prescribed. The public input is nodal and linear along an
edge, which would cap the order at 2 here, so the test gives the mid-edge dofs of the boundary
their exact values through the private ``prescribed_edge_temperature`` (``analysis``).

Pre-registered (coordinator decisions 2026-11-29; the numbers were fixed from theory before any
run and sent to the coordinator first). Observed order = log2 of the error ratio of a pair of
``box_mesh(1, 1, 1, n, n, n)`` meshes; the errors are integrated with a degree-7 rule.

| Quantity | Theory | PR pair n = 4 -> 8 | Main pair n = 8 -> 16 |
| L2 error of T | 3 | >= 2.5 | >= 2.8 |
| H1-seminorm error | 2 | >= 1.7 | >= 1.9 |

The coarse pair is expected to be pre-asymptotic (half a sine period across four cells), which is
why its numbers are lower. A third quantity, the heat rate through one face, was registered and
then shown, before any run, to be first order by construction for any element order (the dofs on
the face's boundary edges also carry the neighbouring prescribed faces' flux); its re-statement is
the coordinator's decision and it is not measured here.
"""
import os

import numpy as np
import pytest

from galerkin import box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.core.tets import tet_gradients

MAIN = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
ROOT2PI = np.sqrt(2.0) * np.pi


def exact(points):
    x, y, z = points[..., 0], points[..., 1], points[..., 2]
    return np.sin(np.pi * x) * np.sin(np.pi * y) * np.sinh(ROOT2PI * z) / np.sinh(ROOT2PI)


def exact_gradient(points):
    x, y, z = points[..., 0], points[..., 1], points[..., 2]
    s = np.sinh(ROOT2PI)
    return np.stack([np.pi * np.cos(np.pi * x) * np.sin(np.pi * y) * np.sinh(ROOT2PI * z) / s,
                     np.pi * np.sin(np.pi * x) * np.cos(np.pi * y) * np.sinh(ROOT2PI * z) / s,
                     ROOT2PI * np.sin(np.pi * x) * np.sin(np.pi * y) * np.cosh(ROOT2PI * z) / s], axis=-1)


def tet_rule(n=5):
    """A collapsed (Duffy) Gauss rule on the tetrahedron: barycentric points (Q, 4) and weights summing
    to 1, exact to degree 2 n - 3 (7 for n = 5)."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = 0.5 * (g + 1), 0.5 * w
    u, v, t = (a.ravel() for a in np.meshgrid(g, g, g, indexing="ij"))
    wu, wv, wt = (a.ravel() for a in np.meshgrid(w, w, w, indexing="ij"))
    x, y, z = u, v * (1 - u), t * (1 - u) * (1 - v)
    weights = wu * wv * wt * (1 - u) ** 2 * (1 - v) * 6          # the reference volume is 1/6
    return np.stack([1 - x - y - z, x, y, z], axis=1), weights


def analysis(n):
    """(L2 error, H1-seminorm error, unknowns) of the quadratic solve on the n x n x n Kuhn mesh."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    space = p2.space(mesh)
    exterior = mesh.boundary_faces()
    nodes = np.unique(exterior)
    prescribed = {int(i): float(v) for i, v in zip(nodes, exact(mesh.nodes[nodes]))}
    lifted = p2.lift_faces(space, exterior)
    points = p2.dof_points(mesh, space)
    edge_values = {tuple(int(i) for i in space.edges[d - space.nodes]): float(exact(points[d]))
                   for d in np.unique(lifted[:, 3:])}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed,
                                    prescribed_edge_temperature=edge_values)
    bary, weights = tet_rule()
    grad, volume = tet_gradients(mesh)
    corners = mesh.nodes[mesh.tets]                                          # (T, 4, 3)
    where = np.einsum("qa,tad->tqd", bary, corners)                          # (T, Q, 3)
    local = solution.full_temperature[space.cells]                           # (T, 10)
    value = np.einsum("qi,ti->tq", p2.basis(bary), local)
    gradient = np.einsum("tqid,ti->tqd", p2.basis_gradients(grad, bary), local)
    w = weights[None, :] * volume[:, None]
    l2 = np.sqrt((w * (value - exact(where)) ** 2).sum())
    h1 = np.sqrt((w * ((gradient - exact_gradient(where)) ** 2).sum(axis=2)).sum())
    return l2, h1, solution.unknowns


def test_the_rule_integrates_degree_seven_exactly():
    bary, weights = tet_rule()
    assert abs(weights.sum() - 1) <= 1e-14
    # the integral of lambda_1^a lambda_2^b lambda_3^c over the reference tetrahedron is a! b! c! / (a+b+c+3)!
    from math import factorial
    for a, b, c in ((7, 0, 0), (3, 2, 2), (1, 5, 1), (2, 2, 3)):
        want = factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 3) * 6
        got = (weights * bary[:, 1] ** a * bary[:, 2] ** b * bary[:, 3] ** c).sum()
        assert abs(got - want) <= 1e-13 * want


def orders(coarse, fine):
    (l2a, h1a, na), (l2b, h1b, nb) = analysis(coarse), analysis(fine)
    found = np.log2(l2a / l2b), np.log2(h1a / h1b)
    print(f"Q4 n = {coarse} -> {fine}: L2 {l2a:.4e} -> {l2b:.4e} (order {found[0]:.3f}); "
          f"H1 {h1a:.4e} -> {h1b:.4e} (order {found[1]:.3f}); unknowns {na} -> {nb}")
    return found


def test_q4_order_on_the_pair_4_to_8():
    l2, h1 = orders(4, 8)
    assert l2 >= 2.5, l2
    assert h1 >= 1.7, h1


if MAIN:
    @pytest.mark.slow
    def test_q4_order_on_the_pair_8_to_16():
        l2, h1 = orders(8, 16)
        assert l2 >= 2.8, l2
        assert h1 >= 1.9, h1
