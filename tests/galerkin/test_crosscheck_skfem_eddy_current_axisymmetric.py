# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X-E5: independent scikit-fem axisymmetric forms, assembly and solve of a coil over a plate, same mesh.

The stiffness is that of the mean fields of a triangle, found here from the flux r A through its sides without galerkin's closed forms: on a side
r A is linear in r^2 (in z where r is constant) and integrated with 12 Gauss points; int r and int 1/r come from scikit-fem's order-19 rule on each
of 4 x 4 subtriangles (from the corner outwards where one lies on the axis), which also assembles the plate's sigma u v 2 pi r and the coil's (N/S) v 2 pi r. The axis and the box are held at
A = 0, and Z = i omega F^T (K + i omega M)^-1 F is formed here. Same discretization: Z within 1e-10.
"""
import numpy as np
from scipy.sparse.linalg import splu

import eddy_current_axisymmetric_cases as cases
from axisymmetric_flux_form import flux_stiffness
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix


def _composite_rule(sk, pieces):
    from skfem.quadrature import get_quadrature
    x0, w0 = get_quadrature(sk.MeshTri().elem.refdom, 19)
    points, weights = [], []
    for i in range(pieces):
        for j in range(pieces - i):
            corners = [[(i, j), (i + 1, j), (i, j + 1)]]
            if i + j < pieces - 1:
                corners.append([(i + 1, j), (i + 1, j + 1), (i, j + 1)])
            for tri in corners:
                v = np.array(tri, dtype=float) / pieces
                jac = np.stack([v[1] - v[0], v[2] - v[0]], axis=1)
                points.append(v[0][:, None] + jac @ x0)
                weights.append(w0 / pieces ** 2)
    return np.concatenate(points, axis=1), np.concatenate(weights)


def test_coil_over_plate_matches_independent_axisymmetric_forms():
    sk = require_tool("scikit-fem")
    delta = 1e-3
    f = cases.frequency_for(delta, sigma=cases.PLATE_SIGMA)
    omega = 2 * np.pi * f
    mesh = cases.plate_mesh(delta, 0, thickness=1e-3, box=160e-3)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = coil_impedance_matrix(mesh, frequency=f,
                                     electrical_conductivity={"coil": 0.0, "plate": cases.PLATE_SIGMA, "air": 0.0},
                                     coils={"coil": ("coil", 100)}, prescribed_magnetic_vector_potential={"box": 0.0})
    with clock("reference"):
        m = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        basis = sk.Basis(m, sk.ElementTriP1(), quadrature=_composite_rule(sk, 4))
        regions = np.asarray(mesh.regions)

        def field(values):
            return np.repeat(values[:, None], basis.X.shape[1], axis=1)

        @sk.BilinearForm
        def mass(u, v, w):
            return w.sigma * u * v * 2 * np.pi * w.x[0]

        @sk.LinearForm
        def load(v, w):
            return w.j * v * 2 * np.pi * w.x[0]

        K = flux_stiffness(mesh.nodes, mesh.triangles, basis)
        M = mass.assemble(basis, sigma=field(np.where(regions == 1, cases.PLATE_SIGMA, 0.0)))
        area = basis.dx.sum(axis=1)
        F = load.assemble(basis, j=field(np.where(regions == 0, 100 / area[regions == 0].sum(), 0.0)))
        fixed = np.union1d(mesh.boundary["box"], np.flatnonzero(mesh.nodes[:, 0] == 0))
        free = np.setdiff1d(np.arange(basis.N), fixed)
        x = splu((K + 1j * omega * M)[free][:, free].tocsc()).solve(F[free].astype(complex))
        Z = np.conj(1j * omega * F[free] @ x)                       # to the public exp(-i omega t)
    obs = [observable("coil impedance", "Ohm", "relative difference",
                      relative_difference(ours.impedance[0, 0, 0], Z), 1e-10)]
    emit(make_record(case="eddy-current-axisymmetric-p1-coil-plate", physics="axisymmetric time-harmonic eddy currents",
                     api="galerkin.eddy_current_axisymmetric.coil_impedance_matrix", discretization="P1 triangles",
                     tool="scikit-fem", tool_discretization="ElementTriP1, order-19 rule on 4 x 4 subtriangles",
                     matched=["same mesh; independent axisymmetric stiffness (the flux through the sides by quadrature), mass and coil load",
                              "axis and box held at A = 0; the impedance formed outside galerkin"],
                     not_matched=["the integrals over sides and of 1/r: closed forms in galerkin, quadrature here"],
                     observables=obs, stopwatch=clock,
                     analytical_acceptance="tests/galerkin/test_eddy_current_axisymmetric_solver.py"))
