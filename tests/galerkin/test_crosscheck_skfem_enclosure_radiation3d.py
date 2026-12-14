# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Two concentric spherical shells coupled by radiation across their gap, solved with galerkin and scikit-fem.

The W11 case of tests/galerkin/test_enclosure_radiation3d.py at its first mesh (icosphere level 1, 2
prism layers in each shell). scikit-fem assembles the conduction and the face integrals (P1 tetrahedra,
facet intorder 5); the radiosity system and the Newton iteration (on the sparse emission tangent, a
quasi-Newton step) are written here. The view factor matrix is a shared input: the one
galerkin.thermal3d.enclosure_view_factors_3d returns for the two radiating surfaces (its own gates are the
analytical ones of test_enclosure_radiation3d.py). The discrete problems are then the same, so the
temperatures and the exchanged rates must agree to 1e-9 relative (the registered gate). Code-to-code
evidence for the conduction, the radiosity exchange and its Newton solve only.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from enclosure3d_cases import two_shells
from galerkin.thermal3d import enclosure_view_factors_3d, solve_steady_heat_3d

SAME = 1e-9
FACET_ORDER = 5
RADII = (0.25, 0.5, 1.0, 1.3)
HOT, COLD = 1100.0, 320.0
E_INNER, E_OUTER = 0.7, 0.45
K = 3.0
LEVEL = 1


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _reference(skfem, mesh, factors):
    from skfem.helpers import dot, grad
    m = skfem.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
    element = skfem.ElementTetP1()
    basis = skfem.Basis(m, element)
    lookup = {tuple(f): i for i, f in enumerate(m.facets.T)}
    faces = factors.faces
    facets = np.array([lookup[tuple(sorted(map(int, f)))] for f in faces])
    fb = skfem.FacetBasis(m, element, facets=facets, intorder=FACET_ORDER)
    eps = np.array([E_INNER if s == "inner_out" else E_OUTER for s in factors.surfaces])
    area = factors.area
    af = area[:, None]*factors.view_factor
    F = 0.5*(af+af.T)/area[:, None]
    f_open = 1.0-F.sum(axis=1)
    ambient = SIGMA*COLD**4
    R = np.eye(len(faces))-(1.0-eps)[:, None]*F

    @skfem.BilinearForm
    def conduction(u, v, w):
        return K*dot(grad(u), grad(v))

    @skfem.LinearForm
    def emitted(v, w):
        return w["eps"]*SIGMA*w["T"]**4*v

    @skfem.LinearForm
    def absorbed(v, w):
        return w["eps"]*w["G"]*v

    @skfem.BilinearForm
    def tangent(u, v, w):
        return 4*w["eps"]*SIGMA*w["T"]**3*u*v

    def per_facet(values):
        return np.repeat(np.asarray(values)[:, None], fb.dx.shape[1], axis=1)

    def irradiation(T):
        T_q = fb.interpolate(T).value
        E = SIGMA*np.sum(T_q**4*fb.dx, axis=1)/np.sum(fb.dx, axis=1)
        J = np.linalg.solve(R, eps*E+(1.0-eps)*f_open*ambient)
        return F@J+f_open*ambient

    def rate(T):
        G = irradiation(T)
        Tf = fb.interpolate(T)
        return emitted.assemble(fb, eps=per_facet(eps), T=Tf)-absorbed.assemble(fb, eps=per_facet(eps),
                                                                                  G=per_facet(G))

    A = conduction.assemble(basis).tocsr()
    hot = np.unique(mesh.tagged_faces["inner_in"])
    cold = np.unique(mesh.tagged_faces["outer_out"])
    fixed = np.concatenate([hot, cold])
    r = np.linalg.norm(mesh.nodes, axis=1)
    T = np.where(r < 0.5*(RADII[1]+RADII[2]), HOT, COLD).astype(float)
    T[hot], T[cold] = HOT, COLD
    for _ in range(200):
        residual = A@T+rate(T)
        J = (A+tangent.assemble(fb, eps=per_facet(eps), T=fb.interpolate(T))).tocsr()
        d = skfem.solve(*skfem.condense(J, -residual, D=fixed))
        T = T+d
        if np.max(abs(d)) <= 1e-14*np.max(abs(T)):
            break
    else:
        raise AssertionError("the reference iteration did not converge")
    return T, rate(T)


def test_spherical_shells_same_mesh(skfem):
    clock = Stopwatch()
    mesh = two_shells(LEVEL, RADII)
    fixed = {int(i): HOT for i in np.unique(mesh.tagged_faces["inner_in"])}
    fixed.update({int(i): COLD for i in np.unique(mesh.tagged_faces["outer_out"])})
    with clock("openphysics"):
        ours = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed,
                                    enclosure_radiation={"inner_out": (E_INNER, COLD), "outer_in": (E_OUTER, COLD)})
    factors = enclosure_view_factors_3d(mesh, boundary_tags=["inner_out", "outer_in"])
    with clock("reference"):
        temperature, exchanged = _reference(skfem, mesh, factors)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward enclosure radiative heat rate", "W", "max relative difference",
                   relative_difference(ours.outward_enclosure_radiative_heat_rate, exchanged), SAME)]
    emit(make_record(
        case="heat-tet-p1-enclosure-radiation-spherical-shells",
        analytical_acceptance="tests/galerkin/test_enclosure_radiation3d.py "
                              "(docs/packages/galerkin/enclosure_radiation_3d.md)",
        stopwatch=clock,
        physics="3D steady heat conduction in two concentric spherical shells coupled by grey diffuse radiation "
                "across their gap",
        api="galerkin.thermal3d.solve_steady_heat_3d (enclosure_radiation=)",
        discretization="P1 Lagrange tetrahedra, face-constant radiosity, view factors by exact point-to-polygon "
                       "factors, adaptive outer quadrature and ray occlusion, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTetP1, FacetBasis intorder {FACET_ORDER}; quasi-Newton "
                                                "on the emission tangent",
        matched=["same nodes and tetrahedra (shells 0.25-0.5 m and 1.0-1.3 m, icosphere level 1, 2 layers each)",
                 "k = 3 W/(m K); 1100 K at r = 0.25 m, 320 K at r = 1.3 m",
                 "emissivity 0.7 (inner shell) and 0.45 (outer shell), ambient 320 K",
                 "the view factor matrix (galerkin's enclosure_view_factors_3d, a shared input), symmetrized "
                 "in both"],
        not_matched=["face rules: Radon's seven-point rule in galerkin, scikit-fem's degree-5 facet rule (both "
                     "exact for these integrands)",
                     "iteration: galerkin's Newton from the linearized solution, the reference's quasi-Newton "
                     "from a two-temperature field (the converged roots are the same)"],
        observables=observables))
