# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat with k(T), solved with galerkin and scikit-fem on the same tetrahedra.

Gate M4 of tests/galerkin/test_thermal3d_nonlinear_conductivity.py (registered 2026-12-07): box_mesh(1, 0.5,
0.5, 8, 4, 4), 300 K on x0, convection h = 20 W/(m^2 K) to 280 K on x1, Q = 5e3 W/m^3,
k = 10 exp(2e-3 (T - 300 K)) W/(m K); and the same with radiation (emissivity 0.7, 280 K) on y1. The reference
takes k on each tetrahedron's mean nodal temperature as a P0 field (the same discretization), the facet terms
with intorder 6 (galerkin's seven-point triangle rule), and iterates to a fixed point with k frozen per iterate
and the radiation tangent exact; the temperatures must agree to 1e-9 of the span. M7 on M4 (exact derivative):
r_(k+1) <= 1e4 r_k^2 once r_k < 1e-3. Measured 2.0e-14 and 2.2e-14; constants 5.8 and 6.3.
"""

import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d
from scipy.constants import Stefan_Boltzmann as SIGMA

SAME = 1e-9
FACET_ORDER = 6
K0, B, T0, H, T_AMB, Q, EPS = 10.0, 2e-3, 300.0, 20.0, 280.0, 5e3, 0.7
MODEL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                 derivative=lambda t: K0*B*np.exp(B*(t-T0)))


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _reference(skfem, mesh, fixed, radiation):
    from skfem.helpers import dot, grad
    m = skfem.MeshTet(mesh.nodes.T.copy(), np.asarray(mesh.tets).T.copy())
    element = skfem.ElementTetP1()
    basis = skfem.Basis(m, element)
    cells = basis.with_element(skfem.ElementTetP0())
    lookup = {tuple(f): i for i, f in enumerate(np.sort(m.facets.T, axis=1))}

    def facets(tag):
        chosen = np.array([lookup[tuple(f)] for f in np.sort(mesh.tagged_faces[tag], axis=1)])
        return skfem.FacetBasis(m, element, facets=chosen, intorder=FACET_ORDER)

    x1, y1 = facets("x1"), facets("y1")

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

    tets = np.asarray(mesh.tets)
    fixed_nodes = np.array(sorted(fixed))
    temperature = np.full(basis.N, T0)
    load = source.assemble(basis)+ambient.assemble(x1)
    convective = robin.assemble(x1)
    for iteration in range(400):
        k = K0*np.exp(B*(temperature[tets].mean(axis=1)-T0))
        matrix = conduction.assemble(basis, k=cells.interpolate(k))+convective
        residual, jacobian = matrix@temperature-load, matrix.copy()
        if radiation:
            residual = residual+radiated.assemble(y1, T=y1.interpolate(temperature))
            jacobian = jacobian+tangent.assemble(y1, T=y1.interpolate(temperature))
        step = skfem.solve(*skfem.condense(jacobian.tocsr(), -residual, D=fixed_nodes))
        temperature = temperature+step
        if np.max(abs(step)) <= 1e-14*np.max(abs(temperature)):
            break
    return temperature, iteration+1


@pytest.mark.parametrize("radiation", [False, True], ids=["conduction", "with radiation"])
def test_m4_same_discretization(skfem, radiation):
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    fixed = {int(i): T0 for i in np.unique(mesh.tagged_faces["x0"])}
    kw = dict(thermal_conductivity=MODEL, prescribed_temperature=fixed, heat_source_density=Q,
              convection={"x1": (H, T_AMB)})
    if radiation:
        kw["radiation"] = {"y1": (EPS, T_AMB)}
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_steady_heat_3d(mesh, **kw)
    with clock("reference"):
        reference, iterations = _reference(skfem, mesh, fixed, radiation)
    span = float(ours.temperature.max()-ours.temperature.min())
    difference = float(np.max(np.abs(ours.temperature-reference)))/span
    assert difference <= SAME
    h = ours.newton_residuals
    assert len(h)-1 <= 8
    assert all(c <= 1e4*a*a for a, c in zip(h, h[1:]) if a < 1e-3 and c > 1e-14), h
    emit(make_record(
        case="heat-tet-p1-conductivity-model" + ("-radiation" if radiation else ""),
        analytical_acceptance="tests/galerkin/test_thermal3d_nonlinear_conductivity.py "
                              "(docs/packages/galerkin/thermal_nonlinear_conductivity.md)",
        stopwatch=clock,
        physics="steady 3D heat conduction with k(T)" + (", convection and surface radiation" if radiation
                                                          else " and convection"),
        api="galerkin.thermal3d.solve_steady_heat_3d (thermal_conductivity=ThermalConductivityModel)",
        discretization="P1 tetrahedra, k on the tetrahedron-mean temperature, Newton on the exact tangent",
        tool="scikit-fem",
        tool_discretization=f"ElementTetP1, k as a P0 field of the means, FacetBasis intorder {FACET_ORDER}, own loop",
        matched=["same nodes and tetrahedra (box_mesh 1 x 0.5 x 0.5 m, 8 x 4 x 4)",
                 "k = 10 exp(2e-3 (T - 300 K)) W/(m K) on the tetrahedron-mean temperature",
                 "300 K on x0; h = 20 W/(m^2 K) to 280 K on x1; Q = 5e3 W/m^3"]
                + (["radiation eps = 0.7 to 280 K on y1"] if radiation else []),
        not_matched=[f"iteration: galerkin Newton on the exact tangent, the reference a fixed point with k frozen "
                     f"per iterate ({iterations} iterations); the converged roots are the same"],
        observables=[observable("nodal temperature", "K", "max difference over the temperature span",
                                difference, SAME)]))
