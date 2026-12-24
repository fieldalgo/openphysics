# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Plane-strain compressible Neo-Hookean bulk of P1 triangles, total Lagrangian (package-private).

The strain energy per unit reference volume is the law of ``galerkin.hyperelasticity3d``,

    W(F) = mu/2 (tr C - 3) - mu ln J + lambda/2 (ln J)^2,    C = F^T F,  J = det F,

restricted to plane strain: F is the 2 x 2 in-plane block and F33 = 1, so tr C - 3 = tr(F^T F) - 2 with the
in-plane F. Then

    P = mu F + (lambda ln J - mu) F^-T,
    dP_iJ/dF_kL = mu d_ik d_JL + lambda F^-1_Ji F^-1_Lk + (mu - lambda ln J) F^-1_Li F^-1_Jk,

the out-of-plane stress is P33 = lambda ln J, and the Cauchy stress is sigma = P F^T / J (sigma33 = lambda ln J / J).
mu and lambda are the plane-strain Lame constants of E and nu, so a small deformation is the material of
ElasticBody2D. One integration point per triangle (F is constant on a P1 triangle). Written for 2D; it is not a
call into hyperelasticity3d.
"""
import numpy as np
import scipy.sparse as sp

_EYE = np.eye(2)


def lame_constants(e, nu):
    """Plane-strain Lame constants (lambda, mu) in Pa of Young's modulus e and Poisson ratio nu."""
    e, nu = np.asarray(e, float), np.asarray(nu, float)
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


def _inverse(f):
    """F^-1 and J of (..., 2, 2)."""
    j = f[..., 0, 0] * f[..., 1, 1] - f[..., 0, 1] * f[..., 1, 0]
    inv = np.empty_like(f)
    inv[..., 0, 0] = f[..., 1, 1]
    inv[..., 1, 1] = f[..., 0, 0]
    inv[..., 0, 1] = -f[..., 0, 1]
    inv[..., 1, 0] = -f[..., 1, 0]
    return inv / j[..., None, None], j


def neo_hookean_plane_strain(f, mu, lam, *, tangent=False, displacement_gradient=None):
    """Energy density W (Pa), in-plane first Piola-Kirchhoff stress P (..., 2, 2) and optionally
    A[..., i, J, k, L] = dP_iJ/dF_kL (Pa) of the plane-strain law; f (..., 2, 2) with det F > 0.

    With displacement_gradient H = F - I the stress is formed without cancellation at small strain:
    J - 1 = tr H + det H, ln J = log1p(J - 1), F^-T - I = (cof H - (J - 1) I) / J with cof H = [[H_11, -H_10],
    [-H_01, H_00]], and P = mu (H - (F^-T - I)) + lambda ln J F^-T."""
    f = np.asarray(f, float)
    mu, lam = np.asarray(mu, float), np.asarray(lam, float)
    inv, j = _inverse(f)
    if not np.all(j > 0):
        raise ValueError("the deformation gradient must have a positive determinant")
    inv_t = np.swapaxes(inv, -1, -2)
    if displacement_gradient is None:
        log_j = np.log(j)
        energy = mu / 2 * (np.einsum("...ij,...ij->...", f, f) - 2) - mu * log_j + lam / 2 * log_j ** 2
        p = mu[..., None, None] * f + (lam * log_j - mu)[..., None, None] * inv_t
    else:
        h = np.asarray(displacement_gradient, float)
        jm1 = h[..., 0, 0] + h[..., 1, 1] + h[..., 0, 0] * h[..., 1, 1] - h[..., 0, 1] * h[..., 1, 0]
        log_j = np.log1p(jm1)
        cof = np.empty_like(h)
        cof[..., 0, 0], cof[..., 1, 1] = h[..., 1, 1] - jm1, h[..., 0, 0] - jm1
        cof[..., 0, 1], cof[..., 1, 0] = -h[..., 1, 0], -h[..., 0, 1]
        inv_t_minus_i = cof / (1 + jm1)[..., None, None]
        energy = (mu / 2 * (2 * (h[..., 0, 0] + h[..., 1, 1]) + np.einsum("...ij,...ij->...", h, h))
                  - mu * log_j + lam / 2 * log_j ** 2)
        p = mu[..., None, None] * (h - inv_t_minus_i) + (lam * log_j)[..., None, None] * inv_t
    if not tangent:
        return energy, p
    a = (mu[..., None, None, None, None] * np.einsum("ik,JL->iJkL", _EYE, _EYE)
         + lam[..., None, None, None, None] * np.einsum("...Ji,...Lk->...iJkL", inv, inv)
         + (mu - lam * log_j)[..., None, None, None, None] * np.einsum("...Li,...Jk->...iJkL", inv, inv))
    return energy, p, a


class Bulk2D:
    """Reference geometry and material of one P1 body: internal force, tangent and the stress fields."""

    def __init__(self, p, t, area, e, nu):
        self.p, self.t = np.asarray(p, float), np.asarray(t, int)
        self.area = np.asarray(area, float)
        q = self.p[self.t]
        inv = np.linalg.inv(q[:, 1:] - q[:, :1])                       # rows: d xi_a / d X
        self.grad = np.stack([-inv.sum(axis=2), inv[:, :, 0], inv[:, :, 1]], axis=1)   # (T, 3 nodes, 2)
        lam, mu = lame_constants(e, nu)
        self.lam = np.broadcast_to(lam, (len(self.t),)).astype(float)
        self.mu = np.broadcast_to(mu, (len(self.t),)).astype(float)
        self.dofs = (2 * self.t[:, :, None] + np.arange(2)).reshape(-1, 6)
        self.size = 2 * len(self.p)
        self.rows = np.repeat(self.dofs, 6, axis=1).ravel()
        self.cols = np.tile(self.dofs, (1, 6)).ravel()

    def displacement_gradient(self, u):
        """(T, 2, 2) displacement gradients H = F - I; the displacements relative to each triangle's first node
        first, so a common translation does not round them."""
        local = np.asarray(u, float).reshape(-1, 2)[self.t]
        return np.einsum("tai,taJ->tiJ", local - local[:, :1], self.grad)

    def gradient(self, u):
        """(T, 2, 2) deformation gradients."""
        return _EYE + self.displacement_gradient(u)

    def jacobian(self, u):
        f = self.gradient(u)
        return f[:, 0, 0] * f[:, 1, 1] - f[:, 0, 1] * f[:, 1, 0]

    def internal(self, u, *, tangent=False):
        """Internal force (2N,), energy (J per m of depth), and with tangent the sparse tangent (2N, 2N) and the
        absolute force sum_e A |P| |grad N| (2N,) (the rounding scale of the force)."""
        h = self.displacement_gradient(u)
        out = neo_hookean_plane_strain(_EYE + h, self.mu, self.lam, tangent=tangent, displacement_gradient=h)
        local = np.einsum("t,tiJ,taJ->tai", self.area, out[1], self.grad).reshape(-1, 6)
        force = np.zeros(self.size)
        np.add.at(force, self.dofs, local)
        energy = float(self.area @ out[0])
        if not tangent:
            return force, energy
        k = np.einsum("t,taJ,tiJkL,tbL->taibk", self.area, self.grad, out[2], self.grad, optimize=True)
        matrix = sp.csr_array((k.reshape(-1), (self.rows, self.cols)), shape=(self.size, self.size))
        absolute = np.zeros(self.size)
        np.add.at(absolute, self.dofs,
                  np.einsum("t,tiJ,taJ->tai", self.area, np.abs(out[1]), np.abs(self.grad)).reshape(-1, 6))
        return force, energy, matrix, absolute

    def fields(self, u):
        """Per element: F (T,2,2), J (T,), in-plane P (T,2,2), Cauchy stress (T,3,3) with sigma_zz, Green-Lagrange
        strain (T,3) as (E_xx, E_yy, 2 E_xy) and the Cauchy stress (T,3) as (sigma_xx, sigma_yy, sigma_xy)."""
        h = self.displacement_gradient(u)
        f = _EYE + h
        _, p = neo_hookean_plane_strain(f, self.mu, self.lam, displacement_gradient=h)
        _, j = _inverse(f)
        sig2 = p @ np.swapaxes(f, -1, -2) / j[:, None, None]
        sigma = np.zeros((len(f), 3, 3))
        sigma[:, :2, :2] = sig2
        sigma[:, 2, 2] = self.lam * np.log(j) / j
        c = np.swapaxes(f, -1, -2) @ f
        strain = np.column_stack([(c[:, 0, 0] - 1) / 2, (c[:, 1, 1] - 1) / 2, c[:, 0, 1]])
        stress = np.column_stack([sig2[:, 0, 0], sig2[:, 1, 1], sig2[:, 0, 1]])
        return dict(f=f, j=j, p=p, sigma=sigma, strain=strain, stress=stress)
