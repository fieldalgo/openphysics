# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Permanent-magnet loads and the shell (virtual-work) force of galerkin.magnetostatics.

Internal module, consistent units: not part of galerkin's public API.

A magnet region has B = mu0 mu_rec H + B_r with a constant remanent flux density B_r. The weak form
gains the load ``int nu B_r . curl v dV``: planar curl v = (dv/dy, -dv/dx); axisymmetric
curl(v e_phi) = (-dv/dz, dv/dr + v/r) with dV = 2 pi r dr dz. The integrands are polynomials of
degree <= 2 on a straight P1 or P2 triangle, integrated exactly.

The force on a body is the shell form of the Maxwell stress (Coulomb's virtual work): with g = 1 on
the body's nodes and ``max(0, 1 - d/thickness)`` at a distance d from it, it is
``F = -int T . grad g dV`` with ``T = nu0 (B (x) B - |B|^2 I / 2)``, over the shell (the elements where
g is not constant), which must be current-free vacuum (mu_r = 1, no magnet, linear). The z moment
about x0 is ``-int T : grad(I_h u) dA`` with u_n = g_n z x (x_n - x0) at the nodes, linear on each
element: the virtual work of the rotation the mesh itself makes, so it equals the derivative of the
discrete energy (the continuous ``-int ((x - x0) x T grad g)_z`` differs from it by O(h)). On P1 elements T and grad g are constant; P2
elements use the 6x6 product rule, exact for the degree-3 integrands.
"""
import numpy as np
from scipy.constants import mu_0

from . import _electrostatics_p2 as p2


def magnet_load(system, remanence, nu):
    """(size,) ``int nu B_r . curl phi_i dV`` of every dof; ``remanence`` (M, 2), zero outside magnets."""
    t = system.triangles
    active = np.flatnonzero(np.any(remanence != 0, axis=1))
    out = np.zeros(system.size)
    if not len(active):
        return out
    br = remanence[active]
    if system.space is None:
        p = system.nodes[t[active]]
        d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
        g1 = np.stack([d2[:, 1], -d2[:, 0]], 1)/det[:, None]
        g2 = np.stack([-d1[:, 1], d1[:, 0]], 1)/det[:, None]
        grad = np.stack([-g1 - g2, g1, g2], axis=1)                               # (E, 3, 2)
        area = 0.5*np.abs(det)
        if not system.axisymmetric:
            local = (nu[active]*area)[:, None]*(br[:, None, 0]*grad[:, :, 1] - br[:, None, 1]*grad[:, :, 0])
        else:
            rbar = p[:, :, 0].mean(axis=1)
            # 2 pi nu int [B_rr (-d_z phi) r + B_rz (d_r phi r + phi)] dA
            local = 2*np.pi*nu[active, None]*(
                area[:, None]*rbar[:, None]*(-br[:, None, 0]*grad[:, :, 1] + br[:, None, 1]*grad[:, :, 0])
                + br[:, None, 1]*area[:, None]/3.0)
        np.add.at(out, t[active], local)
        return out
    mesh = system.mesh
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    g = p2.basis_gradients(grad, bary)[active]                                   # (E, Q, 6, 2)
    phi = p2.basis(bary)                                                         # (Q, 6)
    w = weights[None, :]*area[active, None]
    if not system.axisymmetric:
        integrand = br[:, None, None, 0]*g[..., 1] - br[:, None, None, 1]*g[..., 0]
        local = nu[active, None]*np.einsum("eq,eqi->ei", w, integrand)
    else:
        r = points[active, :, 0]
        integrand = (-br[:, None, None, 0]*g[..., 1]*r[..., None] + br[:, None, None, 1]*(g[..., 0]*r[..., None]
                                                                                       + phi[None]))
        local = 2*np.pi*nu[active, None]*np.einsum("eq,eqi->ei", w, integrand)
    np.add.at(out, system.cells[active], local)
    return out


def remanence_energy(system, remanence, nu):
    """``int nu |B_r|^2 / 2 dV`` (the constant of the energy functional)."""
    area = system.element_area if system.space is None else np.abs(_areas(system))
    density = 0.5*nu*np.einsum("td,td->t", remanence, remanence)
    if system.axisymmetric:
        return float(np.sum(density*area*2*np.pi*system.nodes[system.triangles, 0].mean(axis=1)))
    return float(np.sum(density*area))


def _areas(system):
    p = system.nodes[system.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return 0.5*(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])


def shell_weight(nodes, triangles, inside, thickness):
    """(N,) g = max(0, 1 - d/thickness): d the distance of each node to the body (the elements ``inside``),
    0 on its nodes; the exact distance to the nearest of the body's boundary edges (candidates from a
    k-d tree of their midpoints, then exact point-to-segment distances)."""
    from scipy.spatial import cKDTree
    body_tri = triangles[inside]
    edges = np.sort(np.concatenate([body_tri[:, [0, 1]], body_tri[:, [1, 2]], body_tri[:, [2, 0]]]), axis=1)
    edges, counts = np.unique(edges, axis=0, return_counts=True)
    edges = edges[counts == 1]                                                    # the body's boundary
    a, b = nodes[edges[:, 0]], nodes[edges[:, 1]]
    reach = thickness + np.max(np.hypot(*(b - a).T))
    lo, hi = np.min(nodes[np.unique(body_tri)], axis=0) - reach, np.max(nodes[np.unique(body_tri)], axis=0) + reach
    near = np.flatnonzero(np.all((nodes >= lo) & (nodes <= hi), axis=1))
    tree = cKDTree(0.5*(a + b))
    k = min(16, len(edges))
    _, idx = tree.query(nodes[near], k=k)
    idx = np.asarray(idx).reshape(len(near), k)
    pa, pb = a[idx], b[idx]                                                       # (n, k, 2)
    q = nodes[near][:, None, :]
    seg = pb - pa
    t = np.clip(np.einsum("nkd,nkd->nk", q - pa, seg)/np.maximum(np.einsum("nkd,nkd->nk", seg, seg), 1e-300), 0, 1)
    distance = np.min(np.linalg.norm(q - (pa + t[..., None]*seg), axis=-1), axis=1)
    g = np.zeros(len(nodes))
    g[near] = np.clip(1.0 - distance/thickness, 0.0, 1.0)
    g[g < 1e-9] = 0.0        # a node at the distance `thickness` itself: rounding must not add its elements to the shell
    g[np.unique(body_tri)] = 1.0
    return g


def shell_force(system, parts, g, origin):
    """(force (2,), z moment, shell elements): the force ``-int T . grad g dV``; the moment
    ``-int T : grad(I_h u) dA`` with the nodal rotation ``u_n = g_n z x (x_n - x0)`` (the discrete virtual
    work, not the continuous ``-int ((x - x0) x T grad g)_z dA``, which differs by O(h))."""
    t = system.triangles
    gv = g[t]
    shell = np.flatnonzero(np.ptp(gv, axis=1) > 0)
    nu0 = 1.0/mu_0
    p = system.nodes[t[shell]]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    g1 = np.stack([d2[:, 1], -d2[:, 0]], 1)/det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], 1)/det[:, None]
    lam_grad = np.stack([-g1 - g2, g1, g2], axis=1)
    grad_g = np.einsum("ei,eid->ed", gv[shell], lam_grad)                          # (E, 2)
    area = 0.5*np.abs(det)
    if system.space is None:
        bary, weights = np.full((1, 3), 1/3), np.array([1.0])
        B = _p1_flux_density(system, system.local_values(parts, shell), shell, lam_grad, bary)             # (E, 1, 2)
    else:
        bary, weights = p2.triangle_product_rule()
        B = _p2_flux_density(system, system.local_values(parts, shell), shell, bary)                        # (E, Q, 2)
    x = np.einsum("qa,ead->eqd", bary, p)                                       # (E, Q, 2)
    TB = np.einsum("eqa,eqb,eb->eqa", B, B, grad_g) - 0.5*np.einsum("eqd,eqd->eq", B, B)[..., None]*grad_g[:, None, :]
    TB *= nu0
    w = weights[None, :]*area[:, None]
    if system.axisymmetric:
        w = w*2*np.pi*x[..., 0]
    force = -np.einsum("eq,eqd->d", w, TB)
    # moment: the virtual work of the nodal rotation u_n = g_n z x (x_n - x0), interpolated linearly on
    # each element (the motion the mesh itself makes), -int T : grad(I_h u); T symmetric
    arm = system.nodes[t[shell]] - np.asarray(origin, dtype=float)               # (E, 3, 2)
    U = gv[shell][..., None]*np.stack([-arm[..., 1], arm[..., 0]], axis=-1)       # (E, 3, 2)
    grad_u = np.einsum("eni,enj->eij", lam_grad, U)                               # d_i u_j
    B2 = np.einsum("eqd,eqd->eq", B, B)
    T = nu0*(np.einsum("eqi,eqj->eqij", B, B) - 0.5*B2[..., None, None]*np.eye(2))
    moment = -float(np.einsum("eq,eqij,eij->", w, T, grad_u))
    return force, moment, shell


def _p1_flux_density(system, local, elements, lam_grad, bary):
    grad = np.einsum("ei,eid->ed", local, lam_grad)
    if not system.axisymmetric:
        B = np.stack([grad[:, 1], -grad[:, 0]], axis=1)
    else:
        rc = system.nodes[system.triangles[elements], 0].mean(axis=1)
        B = np.stack([-grad[:, 1], grad[:, 0] + local.mean(axis=1)/rc], axis=1)
    return B[:, None, :]


def _p2_flux_density(system, local, elements, bary):
    grad, _, _, _, points = p2.affine_geometry(system.mesh)
    G = p2.basis_gradients(grad[elements], bary)                                # (E, Q, 6, 2)
    g = np.einsum("ei,eqid->eqd", local, G)
    if not system.axisymmetric:
        return np.stack([g[..., 1], -g[..., 0]], axis=-1)
    value = np.einsum("ei,qi->eq", local, p2.basis(bary))
    r = points[elements, :, 0]
    return np.stack([-g[..., 1], g[..., 0] + value/r], axis=-1)
