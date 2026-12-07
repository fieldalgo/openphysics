# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient heat with a time-dependent radiation ambient, galerkin against scikit-fem (2D and 3D).

The same meshes, coefficients and edges/faces in both tools; the radiating ambient temperature
follows a sine in time and is sampled at the end of each of five backward-Euler steps with the
consistent mass. The reference assembles mass, conduction, convection and flux with its own P1
forms and solves every step by its own Newton loop on the radiation forms (edge/facet
quadrature exact for the polynomial integrands of a linear boundary temperature). Gate 1e-9 on the
temperature and radiated-rate histories. Code-to-code evidence only; the analytical gates are in
test_thermal_radiation_ambient_time.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.transient_heat import solve_transient_heat
from galerkin.transient_heat3d import solve_transient_heat_3d

SAME = 1e-9
TIMES = np.linspace(0.0, 500.0, 6)
C = dict(k=3.0, rc=1e6, Q=5e4, T0=700.0, eps_a=0.8, T_rad=290.0, h=20.0, T_conv=300.0, eps_b=0.4, q_in=800.0)


def ambient(t):
    return 320.0 + 150.0 * np.sin(2 * np.pi * t / 400.0)


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _reference(skfem, m, element, boundary, fixed):
    """Backward-Euler history with Newton per step; boundary = {name: facet basis}."""
    from skfem.helpers import dot, grad
    basis = skfem.Basis(m, element)

    @skfem.BilinearForm
    def capacity(u, v, w):
        return C["rc"] * u * v

    @skfem.BilinearForm
    def conduction(u, v, w):
        return C["k"] * dot(grad(u), grad(v))

    @skfem.LinearForm
    def volume(v, w):
        return C["Q"] * v

    @skfem.BilinearForm
    def robin(u, v, w):
        return C["h"] * u * v

    @skfem.LinearForm
    def ambient_load(v, w):
        return C["h"] * C["T_conv"] * v

    @skfem.LinearForm
    def flux(v, w):
        return C["q_in"] * v

    @skfem.LinearForm
    def radiated(v, w):
        return w["eps"] * SIGMA * (w["T"] ** 4 - w["Ta"] ** 4) * v

    @skfem.BilinearForm
    def tangent(u, v, w):
        return 4 * w["eps"] * SIGMA * w["T"] ** 3 * u * v

    M = capacity.assemble(basis).tocsr()
    A = (conduction.assemble(basis) + robin.assemble(boundary["a"])).tocsr()
    b = volume.assemble(basis) + ambient_load.assemble(boundary["a"]) + flux.assemble(boundary["flux"])
    T = np.full(basis.N, C["T0"])
    temperatures, rates = [T.copy()], []
    for now, dt in zip(TIMES[1:], np.diff(TIMES)):
        radiating = [(boundary["a"], C["eps_a"], C["T_rad"]), (boundary["b"], C["eps_b"], ambient(now))]
        previous = T.copy()

        def terms(T):
            R = M @ (T - previous) / dt + A @ T - b
            J = M / dt + A
            for fb, eps, t_rad in radiating:
                R = R + radiated.assemble(fb, T=fb.interpolate(T), eps=eps, Ta=t_rad)
                J = J + tangent.assemble(fb, T=fb.interpolate(T), eps=eps)
            return R, J
        for _ in range(50):
            R, J = terms(T)
            d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
            T = T + d
            if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
                break
        temperatures.append(T.copy())
        rates.append(sum(radiated.assemble(fb, T=fb.interpolate(T), eps=eps, Ta=t_rad) for fb, eps, t_rad in radiating))
    return np.array(temperatures), np.array(rates)


def _facets(m, cells_faces):
    lookup = {tuple(f): i for i, f in enumerate(np.sort(m.facets.T, axis=1))}
    return np.array([lookup[tuple(f)] for f in np.sort(cells_faces, axis=1)])


def _emit(case, clock, ours_t, ref_t, ours_r, ref_r, physics, api, tool_discretization, matched):
    emit(make_record(
        case=case, stopwatch=clock, physics=physics, api=api,
        analytical_acceptance="tests/galerkin/test_thermal_radiation_ambient_time.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        discretization="P1, consistent mass, backward Euler, Newton on the exact tangent at every step, "
                       "ambient sampled at the end of each step",
        tool="scikit-fem", tool_discretization=tool_discretization, matched=matched,
        not_matched=["unknowns: galerkin solves for the increment from a reference temperature, the reference "
                     "for the absolute temperature"],
        observables=[observable("nodal temperature at every stored time", "K", "max relative difference",
                                relative_difference(ours_t, ref_t), SAME),
                     observable("outward radiative heat rate R at every step", "W or W/m", "max relative difference",
                                relative_difference(ours_r, ref_r), SAME)]))


def test_planar_time_dependent_ambient_same_mesh(skfem):
    mesh = rectangle_mesh(0.1, 0.05, 10, 5)
    fixed = np.unique(mesh.boundary["left"])
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_transient_heat(
            mesh, thermal_conductivity=C["k"], volumetric_heat_capacity=C["rc"], time=TIMES,
            initial_temperature=np.full(mesh.num_nodes, C["T0"]), heat_source_density=C["Q"],
            prescribed_temperature={int(i): C["T0"] for i in fixed}, inward_heat_flux={"bottom": C["q_in"]},
            convection={"right": (C["h"], C["T_conv"])},
            radiation={"right": (C["eps_a"], C["T_rad"]), "top": (C["eps_b"], ambient)})
    with clock("reference"):
        m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        element = skfem.ElementTriP1()

        def fb(tag):
            return skfem.FacetBasis(m, element, facets=_facets(m, mesh.boundary_edges[tag]), intorder=7)
        temperature, radiative = _reference(skfem, m, element, {"a": fb("right"), "b": fb("top"), "flux": fb("bottom")},
                                            fixed)
    _emit("transient-heat-p1-radiation-ambient-time-rectangle", clock, ours.temperature, temperature,
          ours.outward_radiative_heat_rate_per_depth, radiative,
          "2D transient heat with surface radiation to a time-dependent ambient, convection and flux edges",
          "galerkin.transient_heat.solve_transient_heat (radiation= with callback(time) ambient)",
          "ElementTriP1 mass and stiffness, FacetBasis intorder 7, backward Euler with its own Newton loop",
          ["same nodes and triangles (rectangle_mesh 0.1 m x 0.05 m, 10 x 5); same edges by node pairs",
           "k = 3 W/(m K), rho c = 1e6 J/(m^3 K), Q = 5e4 W/m^3; 700 K initially and on the left edge",
           "right: radiation eps 0.8, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; top: radiation "
           "eps 0.4, ambient 320 + 150 sin(2 pi t / 400 s) K at the end of each step; bottom: inward flux 800 W/m^2",
           "five backward-Euler steps over 500 s"])


def test_box_time_dependent_ambient_same_mesh(skfem):
    mesh = box_mesh(0.1, 0.05, 0.05, 6, 3, 3)
    fixed = np.unique(mesh.tagged_faces["x0"])
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_transient_heat_3d(
            mesh, thermal_conductivity=C["k"], volumetric_heat_capacity=C["rc"], time=TIMES,
            initial_temperature=np.full(mesh.num_nodes, C["T0"]), heat_source_density=C["Q"],
            prescribed_temperature={int(i): C["T0"] for i in fixed}, inward_heat_flux={"z0": C["q_in"]},
            convection={"x1": (C["h"], C["T_conv"])},
            radiation={"x1": (C["eps_a"], C["T_rad"]), "y1": (C["eps_b"], ambient)})
    with clock("reference"):
        m = skfem.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
        element = skfem.ElementTetP1()

        def fb(tag):
            return skfem.FacetBasis(m, element, facets=_facets(m, mesh.tagged_faces[tag]), intorder=6)
        temperature, radiative = _reference(skfem, m, element, {"a": fb("x1"), "b": fb("y1"), "flux": fb("z0")}, fixed)
    _emit("transient-heat-tet-p1-radiation-ambient-time-box", clock, ours.temperature, temperature,
          ours.outward_radiative_heat_rate, radiative,
          "3D transient heat with surface radiation to a time-dependent ambient, convection and flux faces",
          "galerkin.transient_heat3d.solve_transient_heat_3d (radiation= with callback(time) ambient)",
          "ElementTetP1 mass and stiffness, FacetBasis intorder 6, backward Euler with its own Newton loop",
          ["same nodes and tetrahedra (box_mesh 0.1 m x 0.05 m x 0.05 m, 6 x 3 x 3); same faces by node triples",
           "k = 3 W/(m K), rho c = 1e6 J/(m^3 K), Q = 5e4 W/m^3; 700 K initially and on x0",
           "x1: radiation eps 0.8, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; y1: radiation "
           "eps 0.4, ambient 320 + 150 sin(2 pi t / 400 s) K at the end of each step; z0: inward flux 800 W/m^2",
           "five backward-Euler steps over 500 s"])
