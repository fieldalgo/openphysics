# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 2D heat with natural convection h(T) = h0 |T - T_amb|^(1/4), galerkin against scikit-fem.

A 0.1 m square with a fixed temperature on the left edge, natural convection and convection on the
right, natural convection alone on the top, an inward flux on the bottom and a constant source. The
reference assembles conduction, convection and flux with its own P1 forms and solves the natural
convection by its own Newton loop (residual h0 |T - T_amb|^(1/4) (T - T_amb) v and tangent
(5/4) h0 |T - T_amb|^(1/4) u v on the interpolated temperature, facet intorder 7: the same
four-point Gauss rule as galerkin's edges). Registered gate (before the results, HQ
work/openphysics-galerkin-thermal2d-convection-nonlinear.md): 1e-9 relative on the temperature and
the outward natural convective rate. Code-to-code evidence only; the analytical gates are in
test_thermal_natural_convection.py.
"""

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

SAME = 1e-9
FACET_ORDER = 7
N = 0.25
CASE = dict(L=0.1, k=3.0, Q=5e4, T_fixed=500.0, h0_right=5.0, T_right=290.0, h=20.0, T_conv=300.0,
            h0_top=3.0, T_top=320.0, q_in=800.0)


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _facets(reference_mesh, edges):
    lookup = {tuple(f): i for i, f in enumerate(reference_mesh.facets.T)}
    return np.array([lookup[tuple(sorted(map(int, e)))] for e in edges])


def _ours(mesh):
    c = CASE
    return solve_steady_heat(
        mesh, thermal_conductivity=c["k"], heat_source_density=c["Q"],
        prescribed_temperature={int(i): c["T_fixed"] for i in np.unique(mesh.boundary_edges["left"])},
        inward_heat_flux={"bottom": c["q_in"]}, convection={"right": (c["h"], c["T_conv"])},
        natural_convection={"right": (c["h0_right"], c["T_right"]), "top": (c["h0_top"], c["T_top"])})


def _skfem_solve(skfem, mesh):
    from skfem.helpers import dot, grad
    c = CASE
    m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
    element = skfem.ElementTriP1()
    basis = skfem.Basis(m, element)

    def facet_basis(tag):
        return skfem.FacetBasis(m, element, facets=_facets(m, mesh.boundary_edges[tag]), intorder=FACET_ORDER)

    right, top, bottom = facet_basis("right"), facet_basis("top"), facet_basis("bottom")

    @skfem.BilinearForm
    def conduction(u, v, w):
        return c["k"] * dot(grad(u), grad(v))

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

    def natural(h0, t_amb):
        @skfem.LinearForm
        def form(v, w):
            d = w["T"] - t_amb
            return h0 * abs(d) ** N * d * v
        return form

    def tangent(h0, t_amb):
        @skfem.BilinearForm
        def form(u, v, w):
            return (1 + N) * h0 * abs(w["T"] - t_amb) ** N * u * v
        return form

    natural_edges = [(right, c["h0_right"], c["T_right"]), (top, c["h0_top"], c["T_top"])]
    A = (conduction.assemble(basis) + robin.assemble(right)).tocsr()
    b = volume.assemble(basis) + ambient.assemble(right) + flux.assemble(bottom)
    fixed = np.unique(mesh.boundary_edges["left"])
    T = np.full(basis.N, c["T_fixed"])
    for _ in range(50):
        R = A @ T - b
        J = A.copy()
        for fb, h0, t_amb in natural_edges:
            R = R + natural(h0, t_amb).assemble(fb, T=fb.interpolate(T))
            J = J + tangent(h0, t_amb).assemble(fb, T=fb.interpolate(T))
        d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
        T = T + d
        if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
            break
    rate = sum(natural(h0, t_amb).assemble(fb, T=fb.interpolate(T)) for fb, h0, t_amb in natural_edges)
    return T, rate


def test_natural_convection_square_same_mesh(skfem):
    mesh = rectangle_mesh(CASE["L"], CASE["L"], 16, 16)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = _ours(mesh)
    with clock("reference"):
        temperature, rate = _skfem_solve(skfem, mesh)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward natural convective heat rate", "W/m", "max relative difference",
                   relative_difference(ours.outward_natural_convective_heat_rate_per_depth, rate), SAME)]
    for item in observables:
        print(item)
    emit(make_record(
        case="heat-p1-natural-convection-square",
        analytical_acceptance="tests/galerkin/test_thermal_natural_convection.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        stopwatch=clock,
        physics="2D steady heat conduction with natural convection h0 |T - T_amb|^(1/4), convection and flux edges",
        api="galerkin.thermal.solve_steady_heat (natural_convection=)",
        discretization="P1 triangles, four-point Gauss edge rule, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTriP1, FacetBasis intorder {FACET_ORDER}, own Newton loop",
        matched=["same nodes and triangles (rectangle_mesh 0.1 m x 0.1 m, 16 x 16)",
                 "same edges selected by node pairs for every tag", "the same four-point Gauss edge rule",
                 "k = 3 W/(m K), Q = 5e4 W/m^3; 500 K on the left edge",
                 "right: natural convection h0 5, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; "
                 "top: natural convection h0 3, ambient 320 K; bottom: inward flux 800 W/m^2"],
        not_matched=["Newton start: galerkin from the constant-h solve, the reference from a uniform 500 K field"],
        observables=observables))
