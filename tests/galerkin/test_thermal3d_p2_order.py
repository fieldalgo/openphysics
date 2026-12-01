# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat: the observed order on a smooth field (Q4).

T = sin(pi x) sin(pi y) sinh(sqrt(2) pi z) / sinh(sqrt(2) pi) on the unit cube: harmonic, so there
is no source, and k = 1. Every face is prescribed, node by node of the quadratic space: the vertices
and the mid-edge nodes of the boundary take the exact field there (``analysis``). Mid-edge values
at the mean of their endpoints would cap the order at 2 here.

Pre-registered (2026-11-29; the numbers were fixed from theory before any
run). Observed order = log2 of the error ratio of a pair of
``box_mesh(1, 1, 1, n, n, n)`` meshes; the errors are integrated with a degree-7 rule.

| Quantity | Theory | PR pair n = 4 -> 8 | Main pair n = 8 -> 16 |
| L2 error of T | 3 | >= 2.5 | >= 2.8 |
| H1-seminorm error | 2 | >= 1.7 | >= 1.9 |
| heat rate through z0 (reaction sum over its dofs), P2 | see below | >= 3.5 | >= 3.8 |
| the same sum for the P1 solver | see below | >= 1.8 | >= 1.9 |

The two heat-rate rows are guards CHOSEN AFTER THE MEASUREMENT (2026-11-29),
not blind thresholds: the first registration (>= 1.7 and >= 1.8, from an expected order of 2) was
met at 3.851 and 3.960 and would have passed a drop to order 2. The measured P1 orders are 1.927
and 1.986.

The coarse pair is expected to be pre-asymptotic (half a sine period across four cells), which is
why its numbers are lower.

The face heat rate. A first registration, the rate through z1 at order >= 2.0, was withdrawn
before any run: that gate was ill-posed. The reaction sum over a face's dofs includes the dofs on
its boundary edges, which also lie on the neighbouring prescribed faces and carry their flux
through a strip one element high. Beside z1 the side faces' flux is O(1), so the sum reaches z1's
true rate at order 1, for any element order. Towards z0 the side faces' flux vanishes linearly, so
the strip contributes O(h^2): z0's rate is the re-stated quantity. Its gates (1.7 and 1.8) were
fixed before any run from an expected order of 2 and are not raised after seeing the value. That
expectation was wrong: the measured orders are 3.851 and 3.960 for P2 and 1.927 and 1.986 for P1,
twice the element's degree, which holds here only because the side faces' flux vanishes towards
z0 in this field. The gates therefore sit far below what is observed and would pass a drop to
order 2 (noted by the independent review), so they were replaced by the guards of the table.
The z1 sum's observed order is REPORTED for P1 and P2, without a gate, as
the measured row behind the statement that a per-face rate summed from reactions is exact for the
union of the prescribed faces, and for one face alone only when it shares no edge with another.
"""
import os

import numpy as np
import pytest

from galerkin import QuadraticMesh3D, box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.core.tets import tet_gradients
from galerkin.thermal3d import solve_steady_heat_3d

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


# the heat rate into the domain through a face is the integral of k dT/dn (n outward) over it;
# the integral of sin(pi x) sin(pi y) over the unit square is (2 / pi)^2
RATE_Z0 = -ROOT2PI / np.sinh(ROOT2PI) * (2 / np.pi) ** 2
RATE_Z1 = ROOT2PI / np.tanh(ROOT2PI) * (2 / np.pi) ** 2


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


def linear_rates(n):
    """The P1 solver's reaction sums over the nodes of z0 and of z1, with exact nodal data."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    nodes = np.unique(mesh.boundary_faces())
    result = solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={
        int(i): float(v) for i, v in zip(nodes, exact(mesh.nodes[nodes]))})
    return tuple(float(result.reaction_heat_rate[mesh.boundary[tag]].sum()) for tag in ("z0", "z1"))


def analysis(n):
    """(L2 error, H1-seminorm error, unknowns, the reaction sums over z0's and over z1's dofs) of the
    quadratic solve on the n x n x n Kuhn mesh."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    space = QuadraticMesh3D(mesh)
    dofs = np.unique(space.lift_faces(mesh.boundary_faces()))
    prescribed = {int(d): float(v) for d, v in zip(dofs, exact(space.nodes[dofs]))}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed)
    bary, weights = tet_rule()
    grad, volume = tet_gradients(mesh)
    corners = mesh.nodes[mesh.tets]                                          # (T, 4, 3)
    where = np.einsum("qa,tad->tqd", bary, corners)                          # (T, Q, 3)
    local = solution.full_temperature[space.tets]                           # (T, 10)
    value = np.einsum("qi,ti->tq", p2.basis(bary), local)
    gradient = np.einsum("tqid,ti->tqd", p2.basis_gradients(grad, bary), local)
    w = weights[None, :] * volume[:, None]
    l2 = np.sqrt((w * (value - exact(where)) ** 2).sum())
    h1 = np.sqrt((w * ((gradient - exact_gradient(where)) ** 2).sum(axis=2)).sum())
    rates = tuple(float(solution.full_reaction_heat_rate[np.unique(space.lift_faces(mesh.tagged_faces[tag]))].sum())
                  for tag in ("z0", "z1"))
    return l2, h1, solution.unknowns, rates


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
    (l2a, h1a, na, ra), (l2b, h1b, nb, rb) = analysis(coarse), analysis(fine)
    z0a, z0b = abs(ra[0] - RATE_Z0), abs(rb[0] - RATE_Z0)
    found = np.log2(l2a / l2b), np.log2(h1a / h1b), np.log2(z0a / z0b)
    print(f"Q4 n = {coarse} -> {fine}: L2 {l2a:.4e} -> {l2b:.4e} (order {found[0]:.3f}); "
          f"H1 {h1a:.4e} -> {h1b:.4e} (order {found[1]:.3f}); unknowns {na} -> {nb}")
    print(f"Q4 n = {coarse} -> {fine}: heat rate through z0, exact {RATE_Z0:.6e} W: error {z0a:.4e} -> {z0b:.4e} "
          f"(order {found[2]:.3f})")
    # reported, not gated: the z1 sum, whose rim dofs carry the side faces' flux, for both orders
    la, lb = linear_rates(coarse), linear_rates(fine)
    linear_z0 = np.log2(abs(la[0] - RATE_Z0) / abs(lb[0] - RATE_Z0))
    for name, a, b in (("P2", ra, rb), ("P1", la, lb)):
        ea, eb = abs(a[1] - RATE_Z1), abs(b[1] - RATE_Z1)
        print(f"reported n = {coarse} -> {fine}: {name} reaction sum over z1, exact {RATE_Z1:.6e} W: error {ea:.4e} -> "
              f"{eb:.4e} (order {np.log2(ea / eb):.3f}); over z0: {abs(a[0] - RATE_Z0):.4e} -> "
              f"{abs(b[0] - RATE_Z0):.4e} (order {np.log2(abs(a[0] - RATE_Z0) / abs(b[0] - RATE_Z0)):.3f})")
    return (*found, linear_z0)


def test_q4_order_on_the_pair_4_to_8():
    l2, h1, z0, linear_z0 = orders(4, 8)
    assert l2 >= 2.5, l2
    assert h1 >= 1.7, h1
    assert z0 >= 3.5, z0                    # guards chosen after the measurement (3.851; P1 1.927)
    assert linear_z0 >= 1.8, linear_z0      # the linear solver's row, chosen after the measurement too


if MAIN:
    @pytest.mark.slow
    def test_q4_order_on_the_pair_8_to_16():
        l2, h1, z0, linear_z0 = orders(8, 16)
        assert l2 >= 2.8, l2
        assert h1 >= 1.9, h1
        assert z0 >= 3.8, z0                # guards chosen after the measurement (3.960; P1 1.986)
        assert linear_z0 >= 1.9, linear_z0  # the linear solver's row, chosen after the measurement too
