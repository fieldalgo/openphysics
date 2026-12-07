# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat with surface radiation, solved with galerkin and scikit-fem on the same mesh.

A box with a fixed temperature on x0, radiation and convection on x1, radiation alone on y1, an
inward flux on z0 and a constant source. The reference assembles conduction, convection and flux
with its own P1 tetrahedral forms and solves the radiation by its own Newton loop (residual
eps sigma (T^4 - T_amb^4) v and tangent 4 eps sigma T^3 u v on the interpolated temperature,
facet quadrature of order 6). The integrands are polynomials of degree <= 5 on each triangle,
which galerkin's seven-point rule and the reference's rule both integrate exactly, so the
discrete systems are the same: gate 1e-9 relative. Code-to-code evidence only; the analytical
gates are in test_thermal_radiation3d.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

SAME = 1e-9
FACET_ORDER = 6
CASE = dict(k=3.0, Q=5e4, T_fixed=500.0, eps_x1=0.8, T_rad=290.0, h=20.0, T_conv=300.0, eps_y1=0.4,
            T_rad_y1=320.0, q_in=800.0)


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
        radiation={"x1": (c["eps_x1"], c["T_rad"]), "y1": (c["eps_y1"], c["T_rad_y1"])})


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
    A = (conduction.assemble(basis) + robin.assemble(x1)).tocsr()
    b = volume.assemble(basis) + ambient.assemble(x1) + flux.assemble(z0)
    fixed = np.unique(mesh.tagged_faces["x0"])
    T = np.full(basis.N, c["T_fixed"])
    for _ in range(50):
        R = A @ T - b
        J = A.copy()
        for fb, eps, t_rad in radiating:
            R = R + radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T))
            J = J + tangent(eps).assemble(fb, T=fb.interpolate(T))
        d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
        T = T + d
        if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
            break
    radiative = sum(radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T)) for fb, eps, t_rad in radiating)
    return T, radiative


def test_radiation_box_same_mesh(skfem):
    mesh = _mesh()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = _ours(mesh)
    with clock("reference"):
        temperature, radiative = _skfem_solve(skfem, mesh)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward radiative heat rate R", "W", "max relative difference",
                   relative_difference(ours.outward_radiative_heat_rate, radiative), SAME)]
    emit(make_record(
        case="heat-tet-p1-surface-radiation-box",
        analytical_acceptance="tests/galerkin/test_thermal_radiation3d.py (docs/packages/galerkin/thermal_radiation.md)",
        stopwatch=clock,
        physics="3D steady heat conduction with surface radiation to the surroundings, convection and flux faces",
        api="galerkin.thermal3d.solve_steady_heat_3d (radiation=)",
        discretization="P1 tetrahedra, seven-point degree-5 triangle rule, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTetP1, FacetBasis intorder {FACET_ORDER}, own Newton loop",
        matched=["same nodes and tetrahedra (box_mesh 0.1 m x 0.05 m x 0.05 m, 6 x 3 x 3)",
                 "same faces selected by node triples for every tag",
                 "k = 3 W/(m K), Q = 5e4 W/m^3; 500 K on x0",
                 "x1: radiation eps 0.8, ambient 290 K, and convection h 20 W/(m^2 K), ambient 300 K; "
                 "y1: radiation eps 0.4, ambient 320 K; z0: inward flux 800 W/m^2",
                 "face integrands of degree <= 5: both rules exact"],
        not_matched=["Newton start: galerkin from the solution linearized at the ambient temperature, the "
                     "reference from a uniform 500 K field (the converged roots are the same)"],
        observables=observables))
