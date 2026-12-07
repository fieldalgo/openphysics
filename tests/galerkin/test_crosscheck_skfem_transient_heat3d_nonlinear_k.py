# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 3D heat with k(T), solved with galerkin and scikit-fem on the same discretization.

Gate X5 of tests/galerkin/test_transient_heat3d_nonlinear_conductivity.py (registered 2026-12-07): box_mesh(1, 0.5,
0.5, 8, 4, 4), 300 K on x0, convection h = 20 W/(m^2 K) to 280 K on x1, Q = 5e3 W/m^3,
k = 10 exp(2e-3 (T - 300 K)) W/(m K), c = 1e6 J/(m^3 K), 300 K initially, ten backward-Euler intervals of 100 s;
and the same with an inward heat flux of 1e3 W/m^2 on y1. The reference uses ElementTetP1 with the consistent
mass, k on each tetrahedron's mean nodal temperature as a P0 field, the facet terms with intorder 6, and per
interval its own fixed point (k frozen per iterate): every stored temperature must agree to 1e-9 of the span.
X6 on this case: <= 6 corrections per interval; r_(k+1) <= 1e4 r_k^2 once r_k < 1e-3, until the floor (> 1e-14),
on this coarse mesh only. Measured 7.4e-14 and 2.3e-14; at most 5 corrections; constants at most 4.3e-3.
"""

import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.transient_heat3d import solve_transient_heat_3d

SAME = 1e-9
FACET_ORDER = 6
K0, B, T0, H, T_AMB, Q, C, FLUX = 10.0, 2e-3, 300.0, 20.0, 280.0, 5e3, 1e6, 1e3
TIMES = np.arange(0.0, 1001.0, 100.0)
MODEL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                 derivative=lambda t: K0*B*np.exp(B*(t-T0)))


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _reference(skfem, mesh, fixed, flux):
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
    def inward(v, w):
        return FLUX*v

    tets = np.asarray(mesh.tets)
    fixed_nodes = np.array(sorted(fixed))
    mass = capacity.assemble(basis)
    load = source.assemble(basis)+ambient.assemble(x1)+(inward.assemble(y1) if flux else 0)
    convective = robin.assemble(x1)
    temperature = np.full(basis.N, T0)
    history, most = [temperature.copy()], 0
    for step in np.diff(TIMES):
        previous = temperature.copy()
        for iteration in range(400):
            k = K0*np.exp(B*(temperature[tets].mean(axis=1)-T0))
            matrix = conduction.assemble(basis, k=cells.interpolate(k))+convective+mass/step
            residual = matrix@temperature-load-mass@previous/step
            correction = skfem.solve(*skfem.condense(matrix.tocsr(), -residual, D=fixed_nodes))
            temperature = temperature+correction
            if np.max(abs(correction)) <= 1e-14*np.max(abs(temperature)):
                break
        most = max(most, iteration+1)
        history.append(temperature.copy())
    return np.array(history), most


@pytest.mark.parametrize("flux", [False, True], ids=["convection", "with inward flux"])
def test_x5_same_discretization(skfem, flux):
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    fixed = {int(i): T0 for i in np.unique(mesh.tagged_faces["x0"])}
    kw = dict(thermal_conductivity=MODEL, volumetric_heat_capacity=C, time=TIMES,
              initial_temperature=np.full(mesh.num_nodes, T0), prescribed_temperature=fixed, heat_source_density=Q,
              convection={"x1": (H, T_AMB)})
    if flux:
        kw["inward_heat_flux"] = {"y1": FLUX}
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_transient_heat_3d(mesh, **kw)
    with clock("reference"):
        reference, iterations = _reference(skfem, mesh, fixed, flux)
    span = float(ours.temperature.max()-ours.temperature.min())
    difference = float(np.max(np.abs(ours.temperature-reference)))/span
    assert difference <= SAME
    for h in ours.newton_residuals:                                                       # X6
        assert len(h)-1 <= 6
        assert all(c <= 1e4*a*a for a, c in zip(h, h[1:]) if a < 1e-3 and c > 1e-14), h
    emit(make_record(
        case="transient-heat-tet-p1-conductivity-model" + ("-flux" if flux else ""),
        analytical_acceptance="tests/galerkin/test_transient_heat3d_nonlinear_conductivity.py "
                              "(docs/packages/galerkin/thermal_nonlinear_conductivity.md)",
        stopwatch=clock,
        physics="transient 3D heat conduction with k(T)" + (", convection and an inward flux" if flux
                                                            else " and convection"),
        api="galerkin.transient_heat3d.solve_transient_heat_3d (thermal_conductivity=ThermalConductivityModel)",
        discretization="P1 tetrahedra, consistent capacity, backward Euler, k on the tetrahedron-mean temperature, "
                       "Newton on the exact tangent per interval",
        tool="scikit-fem",
        tool_discretization=f"ElementTetP1, consistent mass, backward Euler, k as a P0 field of the means, "
                            f"FacetBasis intorder {FACET_ORDER}, own loop per interval",
        matched=["same nodes and tetrahedra (box_mesh 1 x 0.5 x 0.5 m, 8 x 4 x 4)",
                 "k = 10 exp(2e-3 (T - 300 K)) W/(m K) on the tetrahedron-mean temperature, c = 1e6 J/(m^3 K)",
                 "300 K on x0; h = 20 W/(m^2 K) to 280 K on x1; Q = 5e3 W/m^3; 300 K initially; ten 100 s intervals"]
                + (["inward heat flux 1e3 W/m^2 on y1"] if flux else []),
        not_matched=[f"iteration: galerkin Newton on the exact tangent, the reference a fixed point with k frozen "
                     f"per iterate (at most {iterations} iterations per interval); the converged intervals are the same"],
        observables=[observable("nodal temperature history", "K", "max difference over the temperature span",
                                difference, SAME)]))
