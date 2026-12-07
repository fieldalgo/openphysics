# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A heated cylinder radiating across a gap to a cooled annulus, galerkin against scikit-fem (O6).

The disk (k = 5 W/(m K), 2e5 W/m^3) and the annulus (k = 2 W/(m K), outer side at 300 K) of the O4
case, 16 sides, with grey emissivities 0.6 and 0.8 on the gap's sides. Galerkin's view factors past
the obstacle are crossed strings and its visible-interval integral; the reference's are the
independent direct double integral of test_thermal_enclosure_obstacle.py (a visibility indicator
by segment clipping, skipped when a patch lies on the obstacle, its transitions by bisection,
adaptive quadrature; adjacent wall patches, whose kernel is not smooth at the shared corner, take
the triangle closed form once the obstacle is shown clear of the triangle), computed for i < j and
completed by reciprocity, with its own dense radiosity system and Newton loop on scikit-fem's P1
conduction. The gate is 1e-8 on the nodal temperature, fixed before the results.

Post-result (the reference was corrected after its first runs; galerkin was not changed): as
registered it gave no value in 16 minutes (rays from obstacle patches graze the obstacle and the
indicator flickered under round-off: they now skip the obstacle test); then none in 10 minutes
(adjacent wall pairs, 50-110 s each under adaptive quadrature: they now take the triangle closed
form); then an error in its own triangle check (np.cross of 2-vectors); then 1.5e-2 (the obstacle's
corners in edge storage order, a wrong polygon: they are now sorted by angle). The 3.5e-15 measured
since is against the corrected reference.
Code-to-code evidence only; the analytical gates are in test_thermal_enclosure_obstacle.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from test_thermal_enclosure_obstacle import CYL, Reference, _blocked, cylinders, solve_cylinders

GATE = 1e-8


def _cross2(u, v):
    return u[0] * v[1] - u[1] * v[0]


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


@pytest.mark.slow
def test_cylinder_in_annulus_same_mesh(skfem):
    from skfem.helpers import dot, grad
    c = CYL
    mesh, off = cylinders(16, 2)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_cylinders(mesh)
    with clock("reference"):
        m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        element = skfem.ElementTriP1()
        disk = np.flatnonzero(np.asarray(mesh.regions) == 0)
        ring = np.flatnonzero(np.asarray(mesh.regions) == 1)

        @skfem.BilinearForm
        def conduction(u, v, w):
            return dot(grad(u), grad(v))

        @skfem.LinearForm
        def unit(v, w):
            return v
        K = (c["k1"] * conduction.assemble(skfem.Basis(m, element, elements=disk))
             + c["k2"] * conduction.assemble(skfem.Basis(m, element, elements=ring))).toarray()
        f = c["Q"] * unit.assemble(skfem.Basis(m, element, elements=disk))
        # patches with the cavity on their left: the wall counterclockwise, the obstacle clockwise
        rows = []
        for tag, outward in (("ring_in", False), ("disk", True)):
            e = np.asarray(mesh.boundary_edges[tag])
            a, b = mesh.nodes[e[:, 0]], mesh.nodes[e[:, 1]]
            ccw = (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) > 0
            e = np.where((ccw != outward)[:, None], e, e[:, ::-1])
            rows.append(e)
        edges = np.vstack(rows)
        eps = np.r_[np.full(len(rows[0]), c["eps2"]), np.full(len(rows[1]), c["eps1"])]
        a, b = mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]
        normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        L = np.linalg.norm(b - a, axis=1)
        V = a[len(rows[0]):]                                         # the obstacle's corners, counterclockwise
        V = V[np.argsort(np.arctan2(V[:, 1] - V[:, 1].mean(), V[:, 0] - V[:, 0].mean()))]
        ref = Reference(a, b, normal, V, 1e-14, on_obstacle=range(len(rows[0]), n_patches := len(edges)))
        n = n_patches
        F = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                behind = max(np.dot(a[j] - a[i], normal[i]), np.dot(b[j] - a[i], normal[i])) <= 0 or \
                    max(np.dot(a[i] - a[j], normal[j]), np.dot(b[i] - a[j], normal[j])) <= 0
                if behind:
                    continue
                shared = {*edges[i]} & {*edges[j]}
                if shared:
                    # adjacent wall patches: the kernel is not smooth at the shared corner, so the
                    # triangle closed form (L_i + L_j - L_3) / (2 L_i), once the obstacle is shown clear
                    # of the triangle (no side crossed, no obstacle corner inside)
                    corner = mesh.nodes[shared.pop()]
                    p = a[i] if np.allclose(b[i], corner) else b[i]
                    q = a[j] if np.allclose(b[j], corner) else b[j]
                    sides = [(p, corner), (corner, q), (p, q)]
                    assert not any(_blocked(u, w, V)[0] for u, w in sides)
                    inside = [np.all([_cross2(w - u, v - u) > 0 for u, w in ((p, corner), (corner, q), (q, p))])
                              or np.all([_cross2(w - u, v - u) < 0 for u, w in ((p, corner), (corner, q), (q, p))])
                              for v in V]
                    assert not any(inside)
                    F[i, j] = (L[i] + L[j] - np.linalg.norm(q - p)) / (2 * L[i])
                else:
                    F[i, j] = ref.pair(i, j) / L[i]
                F[j, i] = F[i, j] * L[i] / L[j]
        x, wq = np.polynomial.legendre.leggauss(5)
        s, wq = (x + 1) / 2, wq / 2
        A = np.eye(n) - (1 - eps)[:, None] * F

        def net(T):
            Tq = np.outer(T[edges[:, 0]], 1 - s) + np.outer(T[edges[:, 1]], s)
            J = np.linalg.solve(A, eps * SIGMA * (Tq ** 4 @ wq))
            q = J - F @ J
            R = np.zeros(len(T))
            np.add.at(R, edges[:, 0], q * L / 2)
            np.add.at(R, edges[:, 1], q * L / 2)
            dmean = 4 * Tq ** 3 * wq
            D = np.zeros((n, len(T)))
            D[np.arange(n), edges[:, 0]] += dmean @ (1 - s)
            D[np.arange(n), edges[:, 1]] += dmean @ s
            dq = (np.eye(n) - F) @ np.linalg.solve(A, eps[:, None] * SIGMA * D)
            P = np.zeros((len(T), n))
            P[edges[:, 0], np.arange(n)] += L / 2
            P[edges[:, 1], np.arange(n)] += L / 2
            return R, P @ dq
        fixed = np.unique(mesh.boundary_edges["ring_out"])
        free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
        T = np.full(mesh.num_nodes, 450.0)
        T[fixed] = c["T_out"]
        for _ in range(50):
            R, Jac = net(T)
            r = K @ T + R - f
            d = np.zeros_like(T)
            d[free] = np.linalg.solve((K + Jac)[np.ix_(free, free)], -r[free])
            T = T + d
            if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
                break
    emit(make_record(
        case="heat-p1-enclosure-radiation-cylinder-in-annulus", stopwatch=clock,
        analytical_acceptance="tests/galerkin/test_thermal_enclosure_obstacle.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        physics="2D steady conduction in a heated cylinder radiating across a gap to a cooled annulus",
        api="galerkin.thermal.solve_steady_heat (enclosure_radiation=, one obstacle)",
        discretization="P1 triangles; one radiosity patch per boundary edge, crossed strings and the "
                       "visible-interval integral past the obstacle, four-point Gauss <T^4>, Newton",
        tool="scikit-fem", tool_discretization="ElementTriP1 conduction; direct double-integral view factors with "
                                                "a visibility indicator, own dense radiosity system and Newton loop, "
                                                "five-point Gauss <T^4>",
        matched=["same nodes and triangles (disk r 0.03 m, annulus 0.05-0.08 m, 16 sides, 2 rings each)",
                 "same patches (the gap's sides), oriented with the gap on their left",
                 "k 5 and 2 W/(m K); 2e5 W/m^3 in the disk; outer side 300 K; emissivity 0.6 and 0.8"],
        not_matched=["view factors: crossed strings and a 16-point visible-interval rule in galerkin, adaptive "
                     "double integral with a bisected visibility indicator in the reference"],
        observables=[observable("nodal temperature", "K", "max relative difference",
                                relative_difference(ours.temperature, T), GATE)]))
