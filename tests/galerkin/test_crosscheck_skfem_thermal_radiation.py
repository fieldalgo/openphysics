# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady heat with surface radiation, solved with galerkin and scikit-fem on the same mesh.

The manufactured 2D case of tests/galerkin/test_thermal_radiation.py: a fixed temperature on
the left edge, radiation, convection and a correcting inward flux on the right edge, radiation
and a correcting flux on the top edge. The reference assembles the conduction, convection and
flux terms with its own P1 forms and solves the radiation by its own Newton loop (the residual
eps sigma (T^4 - T_amb^4) v and the tangent 4 eps sigma T^3 u v as scikit-fem forms on the
interpolated temperature). Both tools integrate the edges with four-point Gauss rules (the
reference's facet intorder 7), so the discrete systems are the same and the temperatures must
agree to 1e-9 relative (the registered gate was 1e-8). Code-to-code evidence only: the
analytical gates are in test_thermal_radiation.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh import rectangle_mesh
from test_thermal_radiation import MMS, _mms_solve, _mms_temperature, _nodes, mms_problem

SAME = 1e-9
FACET_ORDER = 7  # four-point Gauss on each facet: galerkin's edge rule


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _facets(reference_mesh, edges):
    lookup = {tuple(f): i for i, f in enumerate(reference_mesh.facets.T)}
    return np.array([lookup[tuple(sorted(map(int, e)))] for e in edges])


def _skfem_radiation(skfem, mesh):
    from skfem.helpers import dot, grad
    m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
    element = skfem.ElementTriP1()
    basis = skfem.Basis(m, element)
    source, inward = mms_problem()
    k, h, t_conv, eps, t_rad = MMS["k"], MMS["h"], MMS["T_conv"], MMS["eps"], MMS["T_rad"]

    def facet_basis(tag):
        return skfem.FacetBasis(m, element, facets=_facets(m, mesh.boundary_edges[tag]), intorder=FACET_ORDER)

    right, top = facet_basis("right"), facet_basis("top")

    @skfem.BilinearForm
    def conduction(u, v, w):
        return k*dot(grad(u), grad(v))

    @skfem.LinearForm
    def volume(v, w):
        return source*v

    @skfem.BilinearForm
    def robin(u, v, w):
        return h*u*v

    @skfem.LinearForm
    def ambient(v, w):
        return h*t_conv*v

    def flux_form(tag):
        callback = inward[tag]

        @skfem.LinearForm
        def flux(v, w):
            points = np.stack([w.x[0].ravel(), w.x[1].ravel()], axis=1)
            normals = np.stack([w.n[0].ravel(), w.n[1].ravel()], axis=1)
            return callback(points, normals).reshape(w.x[0].shape)*v
        return flux

    @skfem.LinearForm
    def radiated(v, w):
        return eps*SIGMA*(w["T"]**4-t_rad**4)*v

    @skfem.BilinearForm
    def tangent(u, v, w):
        return 4*eps*SIGMA*w["T"]**3*u*v

    A = (conduction.assemble(basis)+robin.assemble(right)).tocsr()
    b = volume.assemble(basis)+ambient.assemble(right)+flux_form("right").assemble(right)+flux_form("top").assemble(top)
    fixed = np.asarray(_nodes(mesh, "left"))
    T = np.full(basis.N, float(MMS["base"]))
    T[fixed] = _mms_temperature(*mesh.nodes[fixed].T)
    for _ in range(50):
        R = A@T-b
        J = A.copy()
        for fb in (right, top):
            R = R+radiated.assemble(fb, T=fb.interpolate(T))
            J = J+tangent.assemble(fb, T=fb.interpolate(T))
        d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
        T = T+d
        if np.max(abs(d)) <= 1e-13*np.max(abs(T)):
            break
    radiative = sum(radiated.assemble(fb, T=fb.interpolate(T)) for fb in (right, top))
    return T, radiative


def test_radiation_mms_same_mesh(skfem):
    mesh = rectangle_mesh(MMS["L"], MMS["L"], 16, 16)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = _mms_solve(mesh)
    with clock("reference"):
        temperature, radiative = _skfem_radiation(skfem, mesh)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward radiative heat rate R", "W/m", "max relative difference",
                   relative_difference(ours.outward_radiative_heat_rate_per_depth, radiative), SAME)]
    emit(make_record(
        case="heat-p1-surface-radiation-mms",
        analytical_acceptance="tests/galerkin/test_thermal_radiation.py (docs/packages/galerkin/thermal_radiation.md)",
        stopwatch=clock,
        physics="2D steady heat conduction with surface radiation to the surroundings, convection and flux edges",
        api="galerkin.thermal.solve_steady_heat (radiation=)",
        discretization="P1 Lagrange triangles, four-point Gauss edge rule, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTriP1, FacetBasis intorder {FACET_ORDER}, own Newton loop",
        matched=["same nodes and triangles (rectangle_mesh 0.1 m x 0.1 m, 16 x 16)",
                 "same edges selected by node pairs for every tag",
                 "k = 5 W/(m K), constant Q; Dirichlet left edge from the manufactured field",
                 "radiation eps = 0.6, ambient 280 K on the right and top edges; convection h = 15 W/(m^2 K), "
                 "ambient 300 K on the right edge; manufactured inward flux callbacks on both",
                 "four-point Gauss on every edge in both tools"],
        not_matched=["Newton start: galerkin from the solution linearized at the ambient temperature, the "
                     "reference from a uniform 400 K field (the converged roots are the same)"],
        observables=observables))
