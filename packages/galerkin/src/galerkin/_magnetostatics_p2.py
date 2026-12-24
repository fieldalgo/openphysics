# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) element integrals of galerkin.magnetostatics.

Internal module, consistent units: not part of galerkin's public API.

The space, its dof numbering (nodes, then one dof per edge) and the isoparametric curved edges are
those of galerkin._electrostatics_p2. The axisymmetric operator adds to ``int 2 pi r grad.grad`` the
terms ``2 pi int (dphi_i/dr phi_j + phi_i dphi_j/dr)`` (degree 3, exact by the 6x6 product rule) and
``2 pi int phi_i phi_j / r``, integrated

- exactly on a triangle with an edge on the axis: every free basis function there carries the factor
  lambda_k = r/r_k of the off-axis vertex k, so ``phi_i phi_j / r = (phi_i/lambda_k)(phi_j/lambda_k) r/r_k^2``
  is a polynomial;
- exactly on a triangle with one vertex on the axis: a Duffy map from that vertex (r = s rho(t)) cancels
  1/r against the Jacobian, the s-integral is a polynomial (3-point Gauss) and ``int q(t)/rho(t) dt`` with q
  of degree 4 is a combination of ``int t^k/(a + b t)`` (series or stable recurrence);
- on the other triangles exactly along the rays from the smallest-radius vertex (``int s^k/(r0 + s beta)``)
  and by 24-point Gauss across them, as the P1 operator does.

Curved (isoparametric) axisymmetric triangles are integrated by a 12 x 12 Gauss Duffy product rule; a
curved triangle with a vertex on the axis is refused.
"""
import numpy as np

from . import _electrostatics_p2 as p2

_GAUSS_T = np.polynomial.legendre.leggauss(24)
_GAUSS_S = np.polynomial.legendre.leggauss(3)
_POWERS = np.arange(5)
_FIT = np.cos(np.pi*(np.arange(5) + 0.5)/5)*0.5 + 0.5          # Chebyshev nodes on [0, 1] for degree-4 fits


def _ray_integrals(a, b, kmax):
    """``int_0^1 s^k/(a + b s) ds``, k = 0..kmax, for a > 0 and a + b > 0 (arrays): a series in x = b/a for
    |x| <= 1/2, otherwise log1p and the recurrence I_{k+1} = (1/(k+1) - a I_k)/b (amplification < 2^k)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    out = np.empty(a.shape + (kmax + 1,))
    x = np.divide(b, a, out=np.zeros_like(b), where=a > 0)
    small = np.abs(x) <= 0.5
    if np.any(small):
        xs, as_ = x[small], a[small]
        sums = np.zeros((len(xs), kmax + 1))
        power = np.ones_like(xs)
        for n in range(56):
            sums += power[:, None]/(n + 1.0 + np.arange(kmax + 1))[None, :]
            power = power*(-xs)
        out[small] = sums/as_[:, None]
    large = ~small
    if np.any(large):
        al, bl = a[large], b[large]
        value = np.log1p(x[large])/bl
        out[large, 0] = value
        for k in range(kmax):
            value = (1.0/(k + 1) - al*value)/bl
            out[large, k + 1] = value
    return out


def _duffy_bary(vertex, s, t):
    """Barycentrics (..., 3) of the Duffy point (s, t) from local vertex ``vertex`` (arrays broadcasting
    together): lambda_vertex = 1 - s, the next vertex s (1 - t), the last s t."""
    vertex, s, t = np.broadcast_arrays(vertex, s, t)
    k = np.arange(3)
    nxt, last = (vertex + 1) % 3, (vertex + 2) % 3
    return np.where(k == vertex[..., None], (1 - s)[..., None],
                    np.where(k == nxt[..., None], (s*(1 - t))[..., None], (s*t)[..., None]))


def _basis_at(lam):
    """(..., 6) P2 basis at barycentrics (..., 3)."""
    vertex = lam*(2*lam - 1)
    edge = np.stack([4*lam[..., i]*lam[..., j] for i, j in p2.LOCAL_EDGES], axis=-1)
    return np.concatenate([vertex, edge], axis=-1)


def _coefficients(values):
    """Monomial coefficients (..., 5) of degree-4 polynomials given at the 5 fit nodes (..., 5)."""
    V = _FIT[:, None]**_POWERS[None, :]
    return np.linalg.solve(V, np.moveaxis(values, -1, 0).reshape(5, -1)).reshape((5,) + values.shape[:-1]).transpose(
        tuple(range(1, values.ndim)) + (0,))


def axis_dofs(nodes, space):
    """Boolean (size,) mask of the dofs on the axis r = 0: nodes there and edges with both ends there."""
    on = nodes[:, 0] == 0
    return np.concatenate([on, on[space.edges[:, 0]] & on[space.edges[:, 1]]])


def inverse_radius_mass(nodes, triangles):
    """(T, 6, 6) ``int phi_i phi_j / r dr dz`` of straight P2 triangles in r >= 0; entries of dofs on the axis
    are 0 (those unknowns are held at 0)."""
    p = nodes[triangles]
    r = p[:, :, 0]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5*np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])
    on = r == 0
    count = on.sum(axis=1)
    out = np.zeros((len(triangles), 6, 6))
    dof_on_axis = np.concatenate([on, np.stack([on[:, i] & on[:, j] for i, j in p2.LOCAL_EDGES], axis=1)], axis=1)

    # an edge on the axis: phi_i = lambda_k g_i with lambda_k = r/r_k, a polynomial integrand
    two = np.flatnonzero(count == 2)
    if len(two):
        bary, weights = p2.triangle_product_rule()
        k = np.argmax(~on[two], axis=1)
        lam = bary[None, :, :].repeat(len(two), axis=0)                          # (E, Q, 3)
        lamk = np.take_along_axis(lam, k[:, None, None].repeat(bary.shape[0], axis=1), axis=2)[..., 0]
        phi = _basis_at(lam)                                                     # (E, Q, 6)
        g = np.where(lamk[..., None] > 0, phi/np.where(lamk > 0, lamk, 1.0)[..., None], 0.0)
        rq = np.einsum("qa,ea->eq", bary, r[two])
        rk = np.take_along_axis(r[two], k[:, None], axis=1)[:, 0]
        w = weights[None, :]*area[two, None]*rq/rk[:, None]**2
        out[two] = np.einsum("eq,eqi,eqj->eij", w, g, g)

    # one vertex on the axis: Duffy from it, r = s rho(t), rho = (1-t) r_next + t r_last
    one = np.flatnonzero(count == 1)
    if len(one):
        v = np.argmax(on[one], axis=1)
        r_next = np.take_along_axis(r[one], ((v + 1) % 3)[:, None], axis=1)[:, 0]
        r_last = np.take_along_axis(r[one], ((v + 2) % 3)[:, None], axis=1)[:, 0]
        xs, ws = _GAUSS_S
        xs, ws = (xs + 1)/2, ws/2
        q = np.zeros((len(one), 6, 6, 5))
        for j, tj in enumerate(_FIT):                                            # q_ij(t) = int_0^1 phi_i phi_j ds
            for sk, wk in zip(xs, ws):
                lam = _duffy_bary(v[:, None], np.full((len(one), 1), sk), np.full((len(one), 1), tj))[:, 0]
                phi = _basis_at(lam)
                q[..., j] += wk*np.einsum("ei,ej->eij", phi, phi)
        c = _coefficients(q)                                                     # (E, 6, 6, 5)
        K = _ray_integrals(r_next, r_last - r_next, 4)                           # int t^k / rho
        out[one] = 2*area[one, None, None]*np.einsum("eijk,ek->eij", c, K)

    # no vertex on the axis: Duffy from the smallest-radius vertex, exact along the rays
    rest = np.flatnonzero(count == 0)
    if len(rest):
        v = np.argmin(r[rest], axis=1)
        r0 = np.take_along_axis(r[rest], v[:, None], axis=1)[:, 0]
        r_next = np.take_along_axis(r[rest], ((v + 1) % 3)[:, None], axis=1)[:, 0]
        r_last = np.take_along_axis(r[rest], ((v + 2) % 3)[:, None], axis=1)[:, 0]
        xt, wt = _GAUSS_T
        xt, wt = (xt + 1)/2, wt/2
        acc = np.zeros((len(rest), 6, 6))
        for tq, wq in zip(xt, wt):
            values = np.zeros((len(rest), 6, 6, 5))
            for j, sj in enumerate(_FIT):                                        # phi_i phi_j as a polynomial in s
                lam = _duffy_bary(v[:, None], np.full((len(rest), 1), sj), np.full((len(rest), 1), tq))[:, 0]
                phi = _basis_at(lam)
                values[..., j] = np.einsum("ei,ej->eij", phi, phi)
            c = _coefficients(values)
            beta = (1 - tq)*r_next + tq*r_last - r0
            K = _ray_integrals(r0, beta, 5)[:, 1:]                               # int s^(m+1)/(r0 + s beta)
            acc += wq*np.einsum("eijm,em->eij", c, K)
        out[rest] = 2*area[rest, None, None]*acc

    mask = dof_on_axis[:, :, None] | dof_on_axis[:, None, :]
    out[mask] = 0.0
    return out


def _radial_cross(mesh):
    """(T, 6, 6) ``int (dphi_i/dr phi_j + phi_i dphi_j/dr) dr dz`` of straight triangles (degree 3, exact)."""
    grad, area, bary, weights, _ = p2.affine_geometry(mesh)
    g = p2.basis_gradients(grad, bary)[..., 0]                                  # (T, Q, 6) d/dr
    phi = p2.basis(bary)                                                        # (Q, 6)
    w = weights[None, :]*area[:, None]
    half = np.einsum("tq,tqi,qj->tij", w, g, phi)
    return half + np.transpose(half, (0, 2, 1))


def _fine_rule(n=12):
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1)/2, w/2
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a)*(1 - b), a, (1 - a)*b], axis=-1).reshape(-1, 3)
    weights = (2*w[:, None]*w[None, :]*(1 - a)).ravel()
    return bary, weights


def element_matrices(mesh, space, nu, axisymmetric):
    """(T, 6, 6) element matrices of the P2 weak form with nu (T,) per element."""
    nu = np.asarray(nu, dtype=float)[:, None, None]
    if not axisymmetric:
        return nu*p2.stiffness_of(mesh, space, False)
    if space.geometry is None:
        nodes, triangles = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
        return nu*(p2.unit_stiffness(mesh, True)
                   + 2*np.pi*(_radial_cross(mesh) + inverse_radius_mass(nodes, triangles)))
    # curved (isoparametric) triangles: one fine Gauss rule for all three terms, away from the axis
    if np.any(np.asarray(mesh.nodes)[np.asarray(mesh.triangles), 0].min(axis=1) == 0):
        X = space.geometry
        curved = np.zeros(len(X), dtype=bool)
        for dof in space.moved:
            curved |= np.any(space.cells == dof, axis=1)
        if np.any(curved & (np.asarray(mesh.nodes)[np.asarray(mesh.triangles), 0].min(axis=1) == 0)):
            raise ValueError("a curved (isoparametric) axisymmetric triangle may not touch the axis r = 0")
    bary, weights = _fine_rule()
    points, grad, det = p2.iso_geometry(space.geometry, bary)
    phi = p2.basis(bary)
    rq = points[..., 0]
    w = weights[None, :]*det/2
    straight = np.asarray(mesh.nodes)[np.asarray(mesh.triangles), 0].min(axis=1) == 0
    stiff = np.einsum("tq,tqid,tqjd->tij", w*rq, grad, grad)
    half = np.einsum("tq,tqi,qj->tij", w, grad[..., 0], phi)
    with np.errstate(divide="ignore", invalid="ignore"):
        mass = np.einsum("tq,qi,qj->tij", np.where(rq > 0, w/rq, 0.0), phi, phi)
    matrices = 2*np.pi*(stiff + half + np.transpose(half, (0, 2, 1)) + mass)
    if np.any(straight):                                         # straight triangles at the axis: the exact forms
        exact = (p2.unit_stiffness(mesh, True) + 2*np.pi*(_radial_cross(mesh) + inverse_radius_mass(
            np.asarray(mesh.nodes), np.asarray(mesh.triangles))))
        matrices[straight] = exact[straight]
    return nu*matrices


def element_load(mesh, space, density, axisymmetric, callback=None):
    """(T, 6) ``int J phi_i`` (times 2 pi r axisymmetric): exact for J constant per element; a callback is
    sampled at the 36 points of the 6x6 product rule (the 144 of the 12x12 rule on curved triangles)."""
    if callback is None:
        return np.asarray(density)[:, None]*p2.load_of(mesh, space, axisymmetric)
    if space.geometry is None:
        _, area, bary, weights, points = p2.affine_geometry(mesh)
        w = weights[None, :]*area[:, None]
    else:
        bary, weights = _fine_rule()
        points, _, det = p2.iso_geometry(space.geometry, bary)
        w = weights[None, :]*det/2
    from .core.checks import real_array
    J = real_array(callback(points[..., 0], points[..., 1]), "current_density callback")
    J = np.broadcast_to(J, points.shape[:-1])
    if axisymmetric:
        w = w*2*np.pi*points[..., 0]
    return np.einsum("tq,tq,qi->ti", w, J, p2.basis(bary)) + np.asarray(density)[:, None]*p2.load_of(
        mesh, space, axisymmetric)


def centroid_fields(mesh, space, local, axisymmetric):
    """(T, 2) B at the element centroids of the P2 field with the element values ``local`` (T, 6); in a plane they
    may leave out a constant per element."""
    g = np.einsum("tid,ti->td", p2.centroid_basis_gradients(mesh, space), local)  # (T, 2) dA/dx, dA/dy
    if not axisymmetric:
        return np.stack([g[:, 1], -g[:, 0]], axis=1)
    centre = np.full((1, 3), 1/3)
    phi = p2.basis(centre)[0]
    value = local@phi
    if space.geometry is None:
        rc = np.asarray(mesh.nodes)[np.asarray(mesh.triangles), 0].mean(axis=1)
    else:
        rc = np.einsum("k,tk->t", phi, space.geometry[..., 0])
    return np.stack([-g[:, 1], g[:, 0] + value/rc], axis=1)
