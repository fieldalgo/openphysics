# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X: independent scikit-fem assembly of the induction-heating chain on the same mesh.

scikit-fem assembles the axisymmetric eddy-current forms (nu ((dA/dz)(dv/dz) + (dA/dr + A/r)(dv/dr +
v/r)) 2 pi r, sigma u v 2 pi r and the coil's (N I/S) v 2 pi r) by quadrature (its order-19 triangle
rule on each of 4 x 4 subtriangles; galerkin integrates the A/r term exactly), solves A, forms the element
loss density 1/2 omega^2 sigma int_e |A|^2 2 pi r / int_e 2 pi r with its own quadrature, then assembles
the axisymmetric heat stiffness k grad u . grad v 2 pi r and the load q_e v 2 pi r and solves T with the
outer wall held. Same discretization: loss density within 1e-10 max q and temperature within
1e-10 (max T - T_wall) (pre-registered criterion X). The comparison code has the same author as the
engine (a limit of its independence).
"""
import numpy as np
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

import induction_heating_cases as cases
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.induction_heating import solve_steady_induction_heat
from test_crosscheck_skfem_eddy_current_axisymmetric import _composite_rule


def test_loss_density_and_temperature_match_independent_axisymmetric_forms():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad

    mu_r, ratio = 1.0, 0.3
    f = cases.frequency(mu_r, ratio)
    omega = 2 * np.pi * f
    mesh = cases.mesh(mu_r, ratio, 1)
    regions = np.asarray(mesh.regions)
    sigma = np.where(regions == 0, cases.cases.SIGMA, 0.0)
    conductivity = np.where(regions == 0, cases.K_CYLINDER, cases.K_OUTSIDE)
    wall = mesh.boundary["wall"]
    clock = Stopwatch()
    with clock("openphysics"):
        eddy = solve_axisymmetric_eddy_current(mesh, frequency=f, current={"coil": cases.CURRENT},
                                               **cases.eddy_arguments(mu_r))
        ours = solve_steady_induction_heat(mesh, eddy_current_result=eddy,
                                           thermal_conductivity=cases.thermal_conductivity(),
                                           prescribed_temperature=cases.wall_temperature(mesh))
    with clock("reference"):
        m = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        basis = sk.Basis(m, sk.ElementTriP1(), quadrature=_composite_rule(sk, 4))

        def field(values):
            return np.repeat(values[:, None], basis.X.shape[1], axis=1)

        @sk.BilinearForm
        def stiffness(u, v, w):
            r, gu, gv = w.x[0], grad(u), grad(v)
            return (gu[1] * gv[1] + (gu[0] + u / r) * (gv[0] + v / r)) * 2 * np.pi * r / mu_0

        @sk.BilinearForm
        def mass(u, v, w):
            return w.sigma * u * v * 2 * np.pi * w.x[0]

        @sk.LinearForm
        def load(v, w):
            return w.j * v * 2 * np.pi * w.x[0]

        @sk.BilinearForm
        def conduction(u, v, w):
            return w.k * dot(grad(u), grad(v)) * 2 * np.pi * w.x[0]

        K = stiffness.assemble(basis)
        M = mass.assemble(basis, sigma=field(sigma))
        area = basis.dx.sum(axis=1)
        coil = regions == 2
        density = cases.CYL["turns"] * cases.CURRENT / area[coil].sum()
        F = load.assemble(basis, j=field(np.where(coil, density, 0.0)))
        axis = np.flatnonzero(mesh.nodes[:, 0] == 0)
        free = np.setdiff1d(np.arange(basis.N), axis)
        a = np.zeros(basis.N, dtype=complex)
        a[free] = splu((K + 1j * omega * M)[free][:, free].tocsc()).solve(F[free].astype(complex))
        a_re, a_im = basis.interpolate(a.real), basis.interpolate(a.imag)
        r_q = np.asarray(basis.mapping.F(basis.X))[0]                  # (elements, points) radii
        weight = 2 * np.pi * r_q * basis.dx
        q = 0.5 * omega ** 2 * sigma * ((np.asarray(a_re) ** 2 + np.asarray(a_im) ** 2) * weight).sum(axis=1) / weight.sum(axis=1)
        A = conduction.assemble(basis, k=field(conductivity))
        b = load.assemble(basis, j=field(q))
        t = np.zeros(basis.N)
        t[wall] = cases.T_WALL
        inner = np.setdiff1d(np.arange(basis.N), wall)
        t[inner] = splu(A[inner][:, inner].tocsc()).solve(b[inner] - A[inner][:, wall] @ t[wall])
    rise = float(t.max() - cases.T_WALL)
    loss_difference = float(np.max(abs(eddy.joule_power_density - q)) / np.max(q))
    temperature_difference = float(np.max(abs(ours.thermal.temperature - t)) / rise)
    obs = [observable("element loss density", "W/m^3", "max difference / max q", loss_difference, 1e-10),
           observable("temperature", "K", "max difference / (max T - T_wall)", temperature_difference, 1e-10),
           observable("total loss", "W", "relative difference",
                      relative_difference(eddy.joule_power, float(np.sum(q * weight.sum(axis=1)))), 1e-10)]
    emit(make_record(case="induction-heating-axisymmetric-p1-cylinder", physics="axisymmetric induction heating",
                     api="galerkin.induction_heating.solve_steady_induction_heat", discretization="P1 triangles",
                     tool="scikit-fem", tool_discretization="ElementTriP1, order-19 rule on 4 x 4 subtriangles",
                     matched=["same mesh; independent axisymmetric eddy-current forms, loss density and heat forms",
                              "axis held at A = 0, the outer wall at T = 300 K"],
                     not_matched=["the A/r term: exact in galerkin, quadrature in scikit-fem",
                                  "the loss density's |A|^2 moment: exact in galerkin, quadrature in scikit-fem"],
                     observables=obs, stopwatch=clock,
                     analytical_acceptance="tests/galerkin/test_induction_heating.py"))
    assert loss_difference <= 1e-10
    assert temperature_difference <= 1e-10
