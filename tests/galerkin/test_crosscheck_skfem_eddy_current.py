# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent scikit-fem forms, assembly and solve of the eddy-current impedance, same mesh.

The two-strip case C-E2 (pre-registered; docs/packages/galerkin/eddy_current.md) on one P1
mesh: scikit-fem assembles the reluctivity stiffness, the conductor mass and load forms with
its own quadrature and P1 basis, then the same Schur complement Z = (D - i omega Q^T S^-1 Q)^-1
(exp(+i omega t)) is formed here. Same discretization, so Z, R' and L' must agree to 1e-10.
The different-discretization study (scikit-fem P2 convergence series against galerkin's P1
series) is research evidence kept outside this repository.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

import eddy_current_cases as cases
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.eddy_current import impedance_matrix


def test_two_strip_impedance_matches_independent_p1_forms():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad

    delta = 0.1e-3
    f = cases.frequency_for(delta)
    omega = 2 * np.pi * f
    mesh = cases.strips_mesh(delta, 0)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = impedance_matrix(mesh, frequency=f, electrical_conductivity=cases.SIGMA,
                                conductors={"left": "strip0", "right": "strip1"},
                                prescribed_magnetic_vector_potential={"box": 0.0})
    with clock("reference"):
        m = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        basis = sk.Basis(m, sk.ElementTriP1())
        regions = np.asarray(mesh.regions)

        @sk.BilinearForm
        def stiffness(u, v, w):
            return dot(grad(u), grad(v)) / mu_0

        @sk.BilinearForm
        def mass(u, v, w):
            return w.sigma * u * v

        @sk.LinearForm
        def load(v, w):
            return w.sigma * v

        def field(values):
            return np.repeat(values[:, None], basis.X.shape[1], axis=1)

        K = stiffness.assemble(basis)
        sigma = np.where(regions < 2, cases.SIGMA, 0.0)
        M = mass.assemble(basis, sigma=field(sigma))
        Q = np.column_stack([load.assemble(basis, sigma=field(np.where(regions == k, cases.SIGMA, 0.0)))
                             for k in range(2)])
        D = np.diag([cases.SIGMA * np.sum(basis.dx[regions == k]) for k in range(2)])
        box = mesh.boundary["box"]
        free = np.setdiff1d(np.arange(basis.N), box)
        X = splu((K + 1j * omega * M)[free][:, free].tocsc()).solve(Q[free].astype(complex))
        Z = np.conj(np.linalg.inv(D - 1j * omega * (Q[free].T @ X)))     # to the public exp(-i omega t)
    obs = [observable(name, unit, "max relative difference", relative_difference(a, b), 1e-10)
           for name, unit, a, b in [("impedance per length", "Ohm/m", ours.impedance_per_length[0], Z),
                                    ("resistance per length", "Ohm/m", ours.resistance_per_length[0], Z.real),
                                    ("inductance per length", "H/m", ours.inductance_per_length[0],
                                     -Z.imag / omega)]]
    emit(make_record(case="eddy-current-p1-two-strips", physics="2D time-harmonic eddy currents",
                     api="galerkin.eddy_current.impedance_matrix", discretization="P1 triangles",
                     tool="scikit-fem", tool_discretization="ElementTriP1, default quadrature",
                     matched=["same mesh coordinates/connectivity; independent stiffness, mass and load forms",
                              "SI units, conductivity per conductor, flux wall A = 0 on the box",
                              "the conductor-constraint Schur complement formed outside galerkin"],
                     not_matched=[], observables=obs, stopwatch=clock,
                     analytical_acceptance="tests/galerkin/test_eddy_current_solver.py"))
