# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""B6: transient 3D heat with k(T) and surface radiation, galerkin against scikit-fem on the same mesh.

Pre-registered before measuring (docs/packages/galerkin/thermal_radiation.md). The box of
test_crosscheck_skfem_thermal_radiation3d_transient.py (box_mesh 0.1 x 0.05 x 0.05 m, 6 x 3 x 3; x0 fixed
at 400 K, radiation on x1 (0.8, 290 K) and y1 (0.4, 320 K), convection 20 W/(m^2 K) to 300 K on x1,
800 W/m^2 into z0, 5e4 W/m^3) with k(T) = 5 (1 + 1e-3 (T - 300 K)) W/(m K), rho c = 1e6 J/(m^3 K), from
400 K over five equal steps to 500 s: the same mesh, steps and time grid on both sides.

scikit-fem assembles its own P1 forms. k is evaluated on each tetrahedron's mean nodal temperature, as
galerkin does, and the Newton tangent adds dk/dT/4 (grad T . grad v) times the element mean of the
trial function (exact: grad T . grad v is constant on a tetrahedron). Radiation uses facet quadrature of
order 6 (exact for the degree-5 face integrands). Both sides iterate Newton to the rounding floor:
galerkin by its own rule, scikit-fem until max |d| <= 1e-13 max |T|. Gate 1e-9 relative on the
temperature and radiative-rate histories.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.transient_heat3d import solve_transient_heat_3d

SAME = 1e-9
FACET_ORDER = 6
K0, BETA = 5.0, 1e-3
CASE = dict(rc=1e6, Q=5e4, T0=400.0, eps_x1=0.8, T_rad=290.0, h=20.0, T_conv=300.0, eps_y1=0.4,
            T_rad_y1=320.0, q_in=800.0)
TIMES = np.linspace(0.0, 500.0, 6)


def k_of(T):
    return K0 * (1.0 + BETA * (np.asarray(T) - 300.0))


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _ours(mesh):
    c = CASE
    model = ThermalConductivityModel(k_of, (100.0, 2000.0), derivative=lambda t: K0 * BETA + 0.0 * np.asarray(t))
    return solve_transient_heat_3d(
        mesh, thermal_conductivity=model, volumetric_heat_capacity=c["rc"], time=TIMES,
        initial_temperature=np.full(mesh.num_nodes, c["T0"]), heat_source_density=c["Q"],
        prescribed_temperature={int(i): c["T0"] for i in np.unique(mesh.tagged_faces["x0"])},
        inward_heat_flux={"z0": c["q_in"]}, convection={"x1": (c["h"], c["T_conv"])},
        radiation={"x1": (c["eps_x1"], c["T_rad"]), "y1": (c["eps_y1"], c["T_rad_y1"])})


def _skfem_history(skfem, mesh):
    from skfem.helpers import dot, grad
    c = CASE
    m = skfem.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
    element = skfem.ElementTetP1()
    basis = skfem.Basis(m, element)
    lookup = {tuple(f): i for i, f in enumerate(np.sort(m.facets.T, axis=1))}

    def facet_basis(tag):
        facets = np.array([lookup[tuple(f)] for f in np.sort(mesh.tagged_faces[tag], axis=1)])
        return skfem.FacetBasis(m, element, facets=facets, intorder=FACET_ORDER)

    x1, y1, z0 = facet_basis("x1"), facet_basis("y1"), facet_basis("z0")
    points = basis.X.shape[1]

    def per_element(values):
        return np.repeat(np.asarray(values)[:, None], points, axis=1)

    @skfem.BilinearForm
    def capacity(u, v, w):
        return c["rc"] * u * v

    @skfem.BilinearForm
    def conduction(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @skfem.BilinearForm
    def conduction_slope(u, v, w):
        # d/dT_b of k(mean T) grad T . grad v: dk/dT / 4 for each node b of the element
        return w["dk"] / 4.0 * dot(w["T"].grad, grad(v)) * u

    @skfem.LinearForm
    def volume(v, w):
        return c["Q"] * v

    @skfem.BilinearForm
    def robin(u, v, w):
        return c["h"] * u * v

    @skfem.LinearForm
    def ambient(v, w):
        return c["h"] * c["T_conv"] * v

    @skfem.LinearForm
    def flux(v, w):
        return c["q_in"] * v

    def radiated(eps, t_rad):
        @skfem.LinearForm
        def form(v, w):
            return eps * SIGMA * (w["T"] ** 4 - t_rad ** 4) * v
        return form

    def tangent(eps):
        @skfem.BilinearForm
        def form(u, v, w):
            return 4 * eps * SIGMA * w["T"] ** 3 * u * v
        return form

    radiating = [(x1, c["eps_x1"], c["T_rad"]), (y1, c["eps_y1"], c["T_rad_y1"])]
    M = capacity.assemble(basis).tocsr()
    H = robin.assemble(x1).tocsr()
    b = volume.assemble(basis) + ambient.assemble(x1) + flux.assemble(z0)
    fixed = np.unique(mesh.tagged_faces["x0"])
    T = np.full(basis.N, c["T0"])
    temperatures, rates = [T.copy()], []
    for dt in np.diff(TIMES):
        previous = T.copy()
        for _ in range(50):
            mean = T[m.t].mean(axis=0)
            K = conduction.assemble(basis, k=per_element(k_of(mean))).tocsr()
            R = M @ (T - previous) / dt + K @ T + H @ T - b
            J = M / dt + K + H + conduction_slope.assemble(basis, dk=per_element(np.full(len(mean), K0 * BETA)),
                                                           T=basis.interpolate(T))
            for fb, eps, t_rad in radiating:
                R = R + radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T))
                J = J + tangent(eps).assemble(fb, T=fb.interpolate(T))
            d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
            T = T + d
            if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
                break
        temperatures.append(T.copy())
        rates.append(sum(radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T)) for fb, eps, t_rad in radiating))
    return np.array(temperatures), np.array(rates)


def test_b6_transient_radiation_with_a_conductivity_model_same_mesh(skfem):
    mesh = box_mesh(0.1, 0.05, 0.05, 6, 3, 3)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = _ours(mesh)
    with clock("reference"):
        temperature, radiative = _skfem_history(skfem, mesh)
    observables = [
        observable("nodal temperature at every stored time", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward radiative heat rate at every interval", "W", "max relative difference",
                   relative_difference(ours.outward_radiative_heat_rate, radiative), SAME)]
    for o in observables:
        print(f"B6 {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case="transient-heat-tet-p1-surface-radiation-conductivity-model-box",
        analytical_acceptance="tests/galerkin/test_thermal_radiation3d_transient_conductivity_model.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        stopwatch=clock,
        physics="3D transient heat conduction with k(T), surface radiation, convection and a flux face",
        api="galerkin.transient_heat3d.solve_transient_heat_3d (ThermalConductivityModel, radiation=)",
        discretization="P1 tetrahedra, k on each tetrahedron's mean nodal temperature, consistent mass, backward "
                       "Euler, seven-point degree-5 triangle rule, Newton on the exact tangent at every step",
        tool="scikit-fem", tool_discretization=f"ElementTetP1 forms with k per element from the mean nodal "
                                               f"temperature, FacetBasis intorder {FACET_ORDER}, backward Euler "
                                               "with its own Newton loop",
        matched=["same nodes and tetrahedra (box_mesh 0.1 m x 0.05 m x 0.05 m, 6 x 3 x 3)",
                 "same faces selected by node triples for every tag",
                 "k(T) = 5 (1 + 1e-3 (T - 300 K)) W/(m K) on the tetrahedron's mean nodal temperature, "
                 "rho c = 1e6 J/(m^3 K), Q = 5e4 W/m^3; 400 K initially and on x0",
                 "x1: radiation eps 0.8, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; "
                 "y1: radiation eps 0.4, ambient 320 K; z0: inward flux 800 W/m^2",
                 "five backward-Euler steps over 500 s; Newton to the rounding floor on both sides"],
        not_matched=["unknowns: galerkin solves for the increment from one reference temperature, "
                     "the reference for the absolute temperature"],
        observables=observables))
    for o in observables:
        assert o["passed"], o
