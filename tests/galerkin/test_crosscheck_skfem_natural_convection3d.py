# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat with natural convection h(T) = h0 |T - T_amb|^(1/4), galerkin against scikit-fem.

A box with a fixed temperature on x0, natural convection and convection on x1, natural convection
alone on y1, an inward flux on z0 and a constant source. The reference assembles conduction,
convection and flux with its own P1 tetrahedral forms and solves the natural convection by its own
Newton loop (residual h0 |T - T_amb|^(1/4) (T - T_amb) v and tangent (5/4) h0 |T - T_amb|^(1/4) u v
on the interpolated temperature, facet quadrature of order 6). Registered gate (before the results,
HQ work/openphysics-galerkin-thermal3d-convection-nonlinear.md): 1e-9 relative on the temperature
and the outward natural convective rate. Unlike radiation's, the integrand is not a polynomial, so
galerkin's seven-point rule and the reference's rule need not agree to rounding; a difference
above 1e-9 is reported as a failure and the gate is not moved. Code-to-code evidence only; the
analytical gates are in test_thermal_natural_convection3d.py.
"""

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

SAME = 1e-9
FACET_ORDER = 6
CASE = dict(k=3.0, Q=5e4, T_fixed=500.0, h0_x1=5.0, T_nat=290.0, h=20.0, T_conv=300.0, h0_y1=3.0,
            T_nat_y1=320.0, q_in=800.0)
N = 0.25


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _mesh():
    return box_mesh(0.1, 0.05, 0.05, 6, 3, 3)


def _ours(mesh):
    c = CASE
    return solve_steady_heat_3d(
        mesh, thermal_conductivity=c["k"], heat_source_density=c["Q"],
        prescribed_temperature={int(i): c["T_fixed"] for i in np.unique(mesh.tagged_faces["x0"])},
        inward_heat_flux={"z0": c["q_in"]}, convection={"x1": (c["h"], c["T_conv"])},
        natural_convection={"x1": (c["h0_x1"], c["T_nat"]), "y1": (c["h0_y1"], c["T_nat_y1"])})


def _skfem_solve(skfem, mesh):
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

    def radiated(h0, t_amb):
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

    radiating = [(x1, c["h0_x1"], c["T_nat"]), (y1, c["h0_y1"], c["T_nat_y1"])]
    A = (conduction.assemble(basis) + robin.assemble(x1)).tocsr()
    b = volume.assemble(basis) + ambient.assemble(x1) + flux.assemble(z0)
    fixed = np.unique(mesh.tagged_faces["x0"])
    T = np.full(basis.N, c["T_fixed"])
    for _ in range(50):
        R = A @ T - b
        J = A.copy()
        for fb, eps, t_rad in radiating:
            R = R + radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T))
            J = J + tangent(eps, t_rad).assemble(fb, T=fb.interpolate(T))
        d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
        T = T + d
        if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
            break
    radiative = sum(radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T)) for fb, eps, t_rad in radiating)
    return T, radiative


def test_natural_convection_box_same_mesh(skfem):
    mesh = _mesh()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = _ours(mesh)
    with clock("reference"):
        temperature, radiative = _skfem_solve(skfem, mesh)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward natural convective heat rate", "W", "max relative difference",
                   relative_difference(ours.outward_natural_convective_heat_rate, radiative), SAME)]
    emit(make_record(
        case="heat-tet-p1-natural-convection-box",
        analytical_acceptance="tests/galerkin/test_thermal_natural_convection3d.py "
                              "(docs/packages/galerkin/thermal_radiation.md)",
        stopwatch=clock,
        physics="3D steady heat conduction with natural convection h0 |T - T_amb|^(1/4), convection and flux faces",
        api="galerkin.thermal3d.solve_steady_heat_3d (natural_convection=)",
        discretization="P1 tetrahedra, seven-point degree-5 triangle rule, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTetP1, FacetBasis intorder {FACET_ORDER}, own Newton loop",
        matched=["same nodes and tetrahedra (box_mesh 0.1 m x 0.05 m x 0.05 m, 6 x 3 x 3)",
                 "same faces selected by node triples for every tag",
                 "k = 3 W/(m K), Q = 5e4 W/m^3; 500 K on x0",
                 "x1: natural convection h0 5, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; "
                 "y1: natural convection h0 3, ambient 320 K; z0: inward flux 800 W/m^2"],
        not_matched=["face rule: galerkin's seven-point degree-5 rule, the reference's order-6 rule; the "
                     "integrand |T - T_amb|^(1/4) (T - T_amb) is not a polynomial",
                     "Newton start: galerkin from the constant-h solve, the reference from a uniform 500 K field"],
        observables=observables))
    for item in observables:
        print(item)
