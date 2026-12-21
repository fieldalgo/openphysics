# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Two concentric rings coupled by radiation across their gap, solved with galerkin and scikit-fem.

The V6 case of tests/galerkin/test_enclosure_radiation.py at its second mesh (64 edges around, 4
across each ring). The reference shares nothing with galerkin's enclosure code: scikit-fem
assembles the conduction and the edge integrals (P1, facet intorder 7, the same four-point Gauss
rule), and the view factors come from this file. Pairs that nothing hides take Hottel's crossed
strings after clipping each edge to the front of the other; pairs of wall edges hidden by the inner
ring take the taut strings around its (convex) polygon, summed over the two sides of the obstacle
(no quadrature). The radiosity system and the Newton iteration are written here too, with the exact
Jacobian: the emission tangent plus the dense derivative of the absorbed term through E(T) -> J -> G. The discrete problems are the same, so the temperatures
and the exchanged rates must agree to 1e-9 relative (the registered gate). Code-to-code evidence
only: the analytical gates are in test_enclosure_radiation.py.
"""

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.spatial import ConvexHull

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from test_enclosure_radiation import E1, E2, K, R0, R3, TA, TB, _coupled

SAME = 1e-9
FACET_ORDER = 7
AMBIENT = 300.0


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _cross(a, b):
    return a[0]*b[1]-a[1]*b[0]


def _outward_segments(nodes, triangles, edges):
    """(E,2,2) edge end points ordered so that the outward side (away from the owning triangle) is on
    the left of the direction of travel."""
    out = []
    for a, b in edges:
        owner = next(t for t in triangles if a in t and b in t)
        third = nodes[[v for v in owner if v not in (a, b)][0]]
        pa, pb = nodes[a], nodes[b]
        if _cross(pb-pa, third-pa) > 0:          # the triangle is on the left: reverse
            pa, pb = pb, pa
        out.append((pa, pb))
    return np.array(out)


def _front(seg, other):
    """The part of ``seg`` in front of the line of ``other`` (the left side), or None."""
    a, b = seg
    o, d = other[0], other[1]-other[0]
    sa, sb = _cross(d, a-o), _cross(d, b-o)
    scale = np.hypot(*d)*1e-12
    if max(sa, sb) <= scale:
        return None
    if sa < 0:
        a = a+(b-a)*sa/(sa-sb)
    elif sb < 0:
        b = a+(b-a)*sa/(sa-sb)
    return a, b


def _strings(p0, p1, q0, q1):
    d = np.hypot
    return 0.5*(d(*(q0-p0))+d(*(q1-p1))-d(*(q0-p1))-d(*(q1-p0)))


def _hull_path(x, y, polygon, counterclockwise):
    points = np.vstack([x, y, polygon])
    order = list(ConvexHull(points).vertices)
    if not counterclockwise:
        order = order[::-1]
    k = order.index(0)
    path = order[k:]+order[:k]
    total = 0.0
    for s, t in zip(path, path[1:]):
        total += float(np.hypot(*(points[t]-points[s])))
        if t == 1:
            return total
    raise AssertionError("not reached")


def _separated(quad, polygon):
    """True when the convex quadrilateral and the convex polygon do not overlap (separating axis)."""
    for shape in (quad, polygon):
        for k in range(len(shape)):
            edge = shape[(k+1) % len(shape)]-shape[k]
            axis = np.array([-edge[1], edge[0]])
            a, b = quad@axis, polygon@axis
            if a.max() <= b.min()+1e-12 or b.max() <= a.min()+1e-12:
                return True
    return False


def _view_factor_lengths(segments, obstacle):
    """L_i F_ij among the outward segments, the convex ``obstacle`` polygon possibly between them."""
    n = len(segments)
    lf = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            source = _front(segments[i], segments[j])
            target = _front(segments[j], segments[i])
            if source is None or target is None:
                continue
            (p0, p1), (q0, q1) = source, target
            if _separated(np.array([p0, p1, q0, q1]), obstacle):
                lf[i, j] = _strings(p0, p1, q0, q1)
            else:
                total = 0.0
                for ccw in (True, False):
                    def ell(x, y):
                        return _hull_path(x, y, obstacle, ccw)
                    total += ell(p0, q0)+ell(p1, q1)-ell(p1, q0)-ell(p0, q1)
                lf[i, j] = 0.5*total
    return lf


def _reference(skfem, mesh):
    from skfem.helpers import dot, grad
    m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
    element = skfem.ElementTriP1()
    basis = skfem.Basis(m, element)
    lookup = {tuple(f): i for i, f in enumerate(m.facets.T)}
    inner_edges, outer_edges = mesh.boundary_edges["inner_out"], mesh.boundary_edges["outer_in"]
    edges = np.concatenate([inner_edges, outer_edges])
    facets = np.array([lookup[tuple(sorted(map(int, e)))] for e in edges])
    fb = skfem.FacetBasis(m, element, facets=facets, intorder=FACET_ORDER)
    eps = np.concatenate([np.full(len(inner_edges), E1), np.full(len(outer_edges), E2)])
    segments = _outward_segments(mesh.nodes, mesh.triangles.tolist(), edges)
    length = np.hypot(*(segments[:, 1]-segments[:, 0]).T)
    obstacle = mesh.nodes[np.unique(inner_edges)]
    obstacle = obstacle[ConvexHull(obstacle).vertices]
    lf = _view_factor_lengths(segments, obstacle)
    F = 0.5*(lf+lf.T)/length[:, None]
    f_open = 1.0-F.sum(axis=1)
    ambient = SIGMA*AMBIENT**4
    R = np.eye(len(edges))-(1.0-eps)[:, None]*F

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
        return emitted.assemble(fb, eps=per_facet(eps), T=Tf)-absorbed.assemble(fb, eps=per_facet(eps), G=per_facet(G))

    # facet-by-facet integrals of the basis functions: B[f, i] = int_f phi_i ds, the weights of the absorbed term
    dofs = fb.element_dofs                                          # (local basis functions, facets)
    facet = np.arange(len(edges))

    def facet_integrals(weight):
        out = np.zeros((len(edges), basis.N))
        for local in range(dofs.shape[0]):
            np.add.at(out, (facet, dofs[local]), np.sum(fb.basis[local][0].value*weight*fb.dx, axis=1))
        return out
    B = facet_integrals(1.0)
    reflect = F@np.linalg.solve(R, np.diag(eps))                   # dG/dE: G = F J + ..., R J = eps E + ...

    def absorbed_tangent(T):
        """d(absorbed)/dT through E(T) -> J -> G: B^T diag(eps) F R^-1 diag(eps) dE/dT (dense, small)."""
        dE = facet_integrals(4*SIGMA*fb.interpolate(T).value**3)/np.sum(fb.dx, axis=1)[:, None]
        return B.T@(eps[:, None]*(reflect@dE))

    A = conduction.assemble(basis).tocsr()
    r = np.hypot(*mesh.nodes.T)
    fixed = np.flatnonzero(np.isclose(r, R0) | np.isclose(r, R3))
    T = np.where(r < 0.5*(R0+R3), TA, TB).astype(float)
    T[np.isclose(r, R0)], T[np.isclose(r, R3)] = TA, TB
    for _ in range(200):
        residual = A@T+rate(T)
        # the exact Jacobian: conduction, the emitted term and the absorbed term through the irradiation
        J = sp.csr_matrix((A+tangent.assemble(fb, eps=per_facet(eps), T=fb.interpolate(T))).toarray()
                          - absorbed_tangent(T))
        d = skfem.solve(*skfem.condense(J, -residual, D=fixed))
        T = T+d
        if np.max(abs(d)) <= 1e-14*np.max(abs(T)):
            break
    else:
        raise AssertionError("the reference iteration did not converge")
    return T, rate(T)


def test_rings_same_mesh(skfem):
    clock = Stopwatch()
    with clock("openphysics"):
        mesh, ours = _coupled(1)
    with clock("reference"):
        temperature, exchanged = _reference(skfem, mesh)
    observables = [
        observable("nodal temperature", "K", "max relative difference",
                   relative_difference(ours.temperature, temperature), SAME),
        observable("outward enclosure radiative heat rate", "W/m", "max relative difference",
                   relative_difference(ours.outward_enclosure_radiative_heat_rate_per_depth, exchanged), SAME)]
    emit(make_record(
        case="heat-p1-enclosure-radiation-rings",
        analytical_acceptance="tests/galerkin/test_enclosure_radiation.py (docs/packages/galerkin/enclosure_radiation.md)",
        stopwatch=clock,
        physics="2D steady heat conduction in two concentric rings coupled by grey diffuse radiation across "
                "their gap",
        api="galerkin.thermal.solve_steady_heat (enclosure_radiation=)",
        discretization="P1 Lagrange triangles, patch-constant radiosity, view factors by crossed strings and "
                       "piecewise Gauss, Newton on the exact tangent",
        tool="scikit-fem", tool_discretization=f"ElementTriP1, FacetBasis intorder {FACET_ORDER}; view factors "
                                                "by clipped crossed strings and taut strings around the inner "
                                                "polygon; quasi-Newton on the emission tangent",
        matched=["same nodes and triangles (rings 0.25-0.5 m and 1.0-1.3 m, 64 edges around, 4 across)",
                 "k = 3 W/(m K); 1100 K at r = 0.25 m, 320 K at r = 1.3 m",
                 "emissivity 0.7 (inner ring) and 0.45 (outer ring), ambient 300 K",
                 "four-point Gauss on every edge in both tools; symmetrized view factors"],
        not_matched=["view factors: galerkin's crossed strings and piecewise Gauss against the reference's "
                     "taut strings (both exact up to rounding for this geometry)",
                     "iteration: galerkin's Newton from the linearized solution, the reference's quasi-Newton "
                     "from a two-temperature field (the converged roots are the same)"],
        observables=observables))
