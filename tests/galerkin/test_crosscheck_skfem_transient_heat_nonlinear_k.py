# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 2D heat with k(T), solved with galerkin and scikit-fem on the same discretization.

Gate T5 of tests/galerkin/test_transient_heat_nonlinear_conductivity.py (registered 2026-12-07): a 1 x 0.5 m
rectangle (rectangle_mesh 16 x 8), 300 K on the left edge, convection h = 20 W/(m^2 K) to 280 K on the right,
Q = 5e3 W/m^3, k = 10 exp(2e-3 (T - 300 K)) W/(m K), c = 1e6 J/(m^3 K), 300 K initially, ten backward-Euler
steps of 100 s; and the same with radiation (emissivity 0.7, 280 K) on the top edge. The reference uses
ElementTriP1 with the consistent mass, k on each triangle's mean nodal temperature as a P0 field, and per step
its own fixed point (k frozen per iterate, the radiation tangent exact): every stored temperature must agree
to 1e-9 of the temperature span. T6 on this case: <= 6 corrections per step; without radiation
r_(k+1) <= 1e4 r_k^2 once r_k < 1e-3, until the floor. Measured 4.9e-14 and 3.8e-14; 4 corrections; constants
at most 2.5e-3.
"""

import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.transient_heat import solve_transient_heat
from scipy.constants import Stefan_Boltzmann as SIGMA

SAME = 1e-9
K0, B, T0, H, T_AMB, Q, EPS, C = 10.0, 2e-3, 300.0, 20.0, 280.0, 5e3, 0.7, 1e6
TIMES = np.arange(0.0, 1001.0, 100.0)
MODEL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                 derivative=lambda t: K0*B*np.exp(B*(t-T0)))


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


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
    def capacity(u, v, w):
        return C*u*v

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
    mass = capacity.assemble(basis)
    load = source.assemble(basis)+ambient.assemble(right)
    convective = robin.assemble(right)
    temperature = np.full(basis.N, T0)
    history, most = [temperature.copy()], 0
    for step in np.diff(TIMES):
        previous = temperature.copy()
        for iteration in range(400):
            k = K0*np.exp(B*(temperature[triangles].mean(axis=1)-T0))
            matrix = conduction.assemble(basis, k=cells.interpolate(k))+convective+mass/step
            residual, jacobian = matrix@temperature-load-mass@previous/step, matrix.copy()
            if radiation:
                residual = residual+radiated.assemble(top, T=top.interpolate(temperature))
                jacobian = jacobian+tangent.assemble(top, T=top.interpolate(temperature))
            correction = skfem.solve(*skfem.condense(jacobian.tocsr(), -residual, D=fixed_nodes))
            temperature = temperature+correction
            if np.max(abs(correction)) <= 1e-14*np.max(abs(temperature)):
                break
        most = max(most, iteration+1)
        history.append(temperature.copy())
    return np.array(history), most


@pytest.mark.parametrize("radiation", [False, True], ids=["conduction", "with radiation"])
def test_t5_same_discretization(skfem, radiation):
    mesh = rectangle_mesh(1.0, 0.5, 16, 8)
    fixed = {int(i): T0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    kw = dict(thermal_conductivity=MODEL, volumetric_heat_capacity=C, time=TIMES,
              initial_temperature=np.full(len(mesh.nodes), T0), prescribed_temperature=fixed,
              heat_source_density=Q, convection={"right": (H, T_AMB)})
    if radiation:
        kw["radiation"] = {"top": (EPS, T_AMB)}
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_transient_heat(mesh, **kw)
    with clock("reference"):
        reference, iterations = _reference(skfem, mesh, fixed, radiation)
    span = float(ours.temperature.max()-ours.temperature.min())
    difference = float(np.max(np.abs(ours.temperature-reference)))/span
    assert difference <= SAME
    assert all(len(h)-1 <= 6 for h in ours.newton_residuals)                      # T6
    if not radiation:
        for h in ours.newton_residuals:
            assert all(c <= 1e4*a*a for a, c in zip(h, h[1:]) if a < 1e-3 and c > 1e-14), h
    emit(make_record(
        case="transient-heat-p1-conductivity-model" + ("-radiation" if radiation else ""),
        analytical_acceptance="tests/galerkin/test_transient_heat_nonlinear_conductivity.py "
                              "(docs/packages/galerkin/thermal_nonlinear_conductivity.md)",
        stopwatch=clock,
        physics="2D transient heat conduction with k(T)" + (", convection and surface radiation" if radiation
                                                             else " and convection"),
        api="galerkin.transient_heat.solve_transient_heat (thermal_conductivity=ThermalConductivityModel)",
        discretization="P1 triangles, consistent mass, backward Euler, k on the element-mean temperature, "
                       "Newton on the exact tangent per step",
        tool="scikit-fem",
        tool_discretization="ElementTriP1, consistent mass, backward Euler, k as a P0 field of the element means, "
                            "own loop per step",
        matched=["same nodes and triangles (rectangle_mesh 1 m x 0.5 m, 16 x 8)",
                 "k = 10 exp(2e-3 (T - 300 K)) W/(m K) on the element-mean temperature, c = 1e6 J/(m^3 K)",
                 "300 K left edge; h = 20 W/(m^2 K) to 280 K on the right edge; Q = 5e3 W/m^3",
                 "300 K initially; ten steps of 100 s"]
                + (["radiation eps = 0.7 to 280 K on the top edge, four-point Gauss in both"] if radiation else []),
        not_matched=[f"iteration: galerkin Newton on the exact tangent, the reference a fixed point with k frozen "
                     f"per iterate (at most {iterations} iterations per step); the converged steps are the same"],
        observables=[observable("nodal temperature history", "K", "max difference over the temperature span",
                                difference, SAME)]))
