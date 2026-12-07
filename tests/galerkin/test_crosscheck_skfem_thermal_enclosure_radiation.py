# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Two conducting blocks exchanging radiation across a gap, galerkin against scikit-fem (E6).

Two blocks (k = 2 W/(m K)) face each other across a gap open to 300 K surroundings; their back
faces are held at 900 K and 400 K and their facing faces are grey (emissivity 0.6 and 0.8). The
reference assembles the conduction with scikit-fem's P1 forms on the same mesh and solves the
radiosity system with its own Newton loop, using view factors computed independently: the
point-to-segment form (sin b - sin a)/2 integrated over each patch by adaptive quadrature
(not the crossed-strings rule). Its patch temperature is the edge mean of T^4 by five-point Gauss
(exact for the quartic, like galerkin's four-point rule). The gate is 1e-8 on the nodal
temperature, fixed before the results because the quadrature view factors carry about 1e-10.
Code-to-code evidence only; the analytical gates are in test_thermal_enclosure_radiation.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.thermal import solve_steady_heat
from test_thermal_enclosure_radiation import _independent, two_blocks

GATE = 1e-8
CASE = dict(w=0.08, g=0.01, d=0.01, k=2.0, T1=900.0, T2=400.0, Ta=300.0, eps1=0.6, eps2=0.8)


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def test_two_blocks_enclosure_same_mesh(skfem):
    from skfem.helpers import dot, grad
    c = CASE
    mesh, off = two_blocks(c["w"], c["g"], c["d"], 16, 4)
    backs = {int(i): c["T1"] for i in np.unique(mesh.boundary_edges["back1"])}
    backs.update({int(i): c["T2"] for i in np.unique(mesh.boundary_edges["back2"])})
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_steady_heat(mesh, thermal_conductivity=c["k"], prescribed_temperature=backs,
                                 enclosure_radiation={"surfaces": {"face1": c["eps1"], "face2": c["eps2"]},
                                                      "ambient_temperature": c["Ta"]})
    with clock("reference"):
        m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        basis = skfem.Basis(m, skfem.ElementTriP1())

        @skfem.BilinearForm
        def conduction(u, v, w):
            return c["k"] * dot(grad(u), grad(v))
        K = conduction.assemble(basis).tocsr()
        # patches with the cavity on their left (face1 normal +y, face2 normal -y)
        edges = np.vstack([np.asarray(mesh.boundary_edges["face1"]), np.asarray(mesh.boundary_edges["face2"])])
        eps = np.r_[np.full(len(mesh.boundary_edges["face1"]), c["eps1"]),
                    np.full(len(mesh.boundary_edges["face2"]), c["eps2"])]
        a, b = mesh.nodes[edges[:, 0]].copy(), mesh.nodes[edges[:, 1]].copy()
        normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
        expected = np.where(mesh.nodes[edges[:, 0], 1] < c["g"] / 2, 1.0, -1.0)
        flip = np.sign(normal[:, 1]) != expected
        edges[flip] = edges[flip][:, ::-1]
        a, b = mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]
        normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        n = len(edges)
        F = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                if np.dot(a[j] - a[i], normal[i]) > 0 or np.dot(b[j] - a[i], normal[i]) > 0:
                    F[i, j] = _independent(a, b, normal, i, j)
        F_amb = 1 - F.sum(axis=1)
        L = np.linalg.norm(b - a, axis=1)
        x, wq = np.polynomial.legendre.leggauss(5)
        s, wq = (x + 1) / 2, wq / 2
        A = np.eye(n) - (1 - eps)[:, None] * F
        ambient = (1 - eps) * F_amb * SIGMA * c["Ta"] ** 4

        def net(T):
            Tq = np.outer(T[edges[:, 0]], 1 - s) + np.outer(T[edges[:, 1]], s)
            mean4 = Tq ** 4 @ wq
            J = np.linalg.solve(A, eps * SIGMA * mean4 + ambient)
            q = J - F @ J - F_amb * SIGMA * c["Ta"] ** 4
            R = np.zeros(len(T))
            np.add.at(R, edges[:, 0], q * L / 2)
            np.add.at(R, edges[:, 1], q * L / 2)
            dmean = 4 * Tq ** 3 * wq                                     # d mean4 / d T at the points
            D = np.zeros((n, len(T)))
            D[np.arange(n), edges[:, 0]] += dmean @ (1 - s)
            D[np.arange(n), edges[:, 1]] += dmean @ s
            dq = (np.eye(n) - F) @ np.linalg.solve(A, eps[:, None] * SIGMA * D)
            P = np.zeros((len(T), n))
            P[edges[:, 0], np.arange(n)] += L / 2
            P[edges[:, 1], np.arange(n)] += L / 2
            return R, P @ dq
        fixed = np.array(sorted(backs))
        free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
        T = np.full(mesh.num_nodes, 650.0)
        T[fixed] = [backs[i] for i in fixed]
        Kd = K.toarray()
        for _ in range(50):
            R, Jac = net(T)
            r = Kd @ T + R
            d = np.zeros_like(T)
            d[free] = np.linalg.solve((Kd + Jac)[np.ix_(free, free)], -r[free])
            T = T + d
            if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
                break
    emit(make_record(
        case="heat-p1-enclosure-radiation-two-blocks", stopwatch=clock,
        analytical_acceptance="tests/galerkin/test_thermal_enclosure_radiation.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        physics="2D steady conduction in two blocks exchanging grey diffuse radiation across an open gap",
        api="galerkin.thermal.solve_steady_heat (enclosure_radiation=)",
        discretization="P1 triangles; one radiosity patch per boundary edge, crossed-strings view factors, "
                       "four-point Gauss <T^4>, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization="ElementTriP1 conduction; quadrature view factors, own dense "
                                                "radiosity system and Newton loop, five-point Gauss <T^4>",
        matched=["same nodes and triangles (two rectangles 0.08 m x 0.01 m, 16 x 4, gap 0.01 m)",
                 "same patches (the facing edges), oriented with the gap on their left",
                 "k = 2 W/(m K); back faces 900 K and 400 K; emissivity 0.6 and 0.8; surroundings 300 K"],
        not_matched=["view factors: crossed strings in galerkin, adaptive point-to-segment quadrature in the reference "
                     "(about 1e-10 apart)"],
        observables=[observable("nodal temperature", "K", "max relative difference",
                                relative_difference(ours.temperature, T), GATE)]))
