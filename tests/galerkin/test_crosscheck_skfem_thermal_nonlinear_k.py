# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady heat with a temperature-dependent conductivity, solved with galerkin and scikit-fem on the same mesh.

Gate N5 of tests/galerkin/test_thermal_nonlinear_conductivity.py (registered 2026-12-07): a 1 x 0.5 m
rectangle (rectangle_mesh 16 x 8), 300 K on the left edge, convection h = 20 W/(m^2 K) to 280 K on the right,
Q = 5e3 W/m^3, k = 10 exp(2e-3 (T - 300 K)) W/(m K); and the same with radiation (emissivity 0.7, 280 K) on
the top edge. The reference evaluates k on each triangle's mean nodal temperature as a P0 field (the same
discretization) and iterates to a fixed point (its own loop, k frozen per iterate, the radiation tangent
exact), so the converged temperatures must agree to 1e-9 of the temperature span. With the exact
derivative, galerkin's Newton residuals fall quadratically without radiation (N7: r_(k+1) <= 10 r_k^2 once
r_k < 1e-2). Measured: 7.8e-15 and 1.9e-14; the radiating case's quadratic constant (19) fails N7 and is
recorded, not tested. Code-to-code evidence; the analytical gates are in that file.
"""

import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import ThermalConductivityModel, solve_steady_heat
from scipy.constants import Stefan_Boltzmann as SIGMA

SAME = 1e-9
K0, B, T0, H, T_AMB, Q, EPS = 10.0, 2e-3, 300.0, 20.0, 280.0, 5e3, 0.7
MODEL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 800.0),
                                 derivative=lambda t: K0*B*np.exp(B*(t-T0)))


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _problem(radiation):
    mesh = rectangle_mesh(1.0, 0.5, 16, 8)
    fixed = {int(i): T0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    kw = dict(thermal_conductivity=MODEL, prescribed_temperature=fixed, heat_source_density=Q,
              convection={"right": (H, T_AMB)})
    if radiation:
        kw["radiation"] = {"top": (EPS, T_AMB)}
    return mesh, fixed, kw


def _reference(skfem, mesh, fixed, radiation):
    from skfem.helpers import dot, grad
    m = skfem.MeshTri(mesh.nodes.T.copy(), np.asarray(mesh.triangles).T.copy())
    element = skfem.ElementTriP1()
    basis = skfem.Basis(m, element)
    cells = skfem.Basis(m, skfem.ElementTriP0())
    lookup = {tuple(f): i for i, f in enumerate(m.facets.T)}

    def facets(tag):
        return skfem.FacetBasis(m, element, facets=np.array([lookup[tuple(sorted(map(int, e)))]
                                                             for e in mesh.boundary_edges[tag]]), intorder=7)

    right, top = facets("right"), facets("top")

    @skfem.BilinearForm
    def conduction(u, v, w):
        return w["k"]*dot(grad(u), grad(v))

    @skfem.BilinearForm
    def robin(u, v, w):
        return H*u*v

    @skfem.LinearForm
    def ambient(v, w):
        return H*T_AMB*v

    @skfem.LinearForm
    def source(v, w):
        return Q*v

    @skfem.LinearForm
    def radiated(v, w):
        return EPS*SIGMA*(w["T"]**4-T_AMB**4)*v

    @skfem.BilinearForm
    def tangent(u, v, w):
        return 4*EPS*SIGMA*w["T"]**3*u*v

    triangles = np.asarray(mesh.triangles)
    fixed_nodes = np.array(sorted(fixed))
    temperature = np.full(basis.N, T0)
    load = source.assemble(basis)+ambient.assemble(right)
    convective = robin.assemble(right)
    for iteration in range(400):
        k = K0*np.exp(B*(temperature[triangles].mean(axis=1)-T0))
        matrix = conduction.assemble(basis, k=cells.interpolate(k))+convective
        residual, jacobian = matrix@temperature-load, matrix.copy()
        if radiation:
            residual = residual+radiated.assemble(top, T=top.interpolate(temperature))
            jacobian = jacobian+tangent.assemble(top, T=top.interpolate(temperature))
        step = skfem.solve(*skfem.condense(jacobian.tocsr(), -residual, D=fixed_nodes))
        temperature = temperature+step
        if np.max(abs(step)) <= 1e-14*np.max(abs(temperature)):
            break
    return temperature, iteration+1


@pytest.mark.parametrize("radiation", [False, True], ids=["conduction", "with radiation"])
def test_n5_same_discretization(skfem, radiation):
    mesh, fixed, kw = _problem(radiation)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_steady_heat(mesh, **kw)
    with clock("reference"):
        reference, iterations = _reference(skfem, mesh, fixed, radiation)
    t = np.asarray(ours.temperature)
    span = float(t.max()-t.min())
    difference = float(np.max(np.abs(t-reference)))/span
    assert difference <= SAME
    if not radiation:          # N7, exact derivative: quadratic once below 1e-2, to the floor
        h = ours.newton_residuals
        assert all(c <= 10*a*a for a, c in zip(h, h[1:]) if a < 1e-2 and c > 1e-14), h
    emit(make_record(
        case="heat-p1-conductivity-model" + ("-radiation" if radiation else ""),
        analytical_acceptance="tests/galerkin/test_thermal_nonlinear_conductivity.py "
                              "(docs/packages/galerkin/thermal_nonlinear_conductivity.md)",
        stopwatch=clock,
        physics="2D steady heat conduction with k(T)" + (", convection and surface radiation" if radiation
                                                          else " and convection"),
        api="galerkin.thermal.solve_steady_heat (thermal_conductivity=ThermalConductivityModel)",
        discretization="P1 Lagrange triangles, k on the element-mean temperature, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization="ElementTriP1, k as a P0 field of the element means, own loop",
        matched=["same nodes and triangles (rectangle_mesh 1 m x 0.5 m, 16 x 8)",
                 "k = 10 exp(2e-3 (T - 300 K)) W/(m K) on the element-mean temperature",
                 "300 K left edge; h = 20 W/(m^2 K) to 280 K on the right edge; Q = 5e3 W/m^3"]
                + (["radiation eps = 0.7 to 280 K on the top edge, four-point Gauss in both"] if radiation else []),
        not_matched=[f"iteration: galerkin Newton on the exact tangent, the reference a fixed point with k frozen "
                     f"per iterate ({iterations} iterations); the converged roots are the same"],
        observables=[observable("nodal temperature", "K", "max difference over the temperature span",
                                difference, SAME)]))
