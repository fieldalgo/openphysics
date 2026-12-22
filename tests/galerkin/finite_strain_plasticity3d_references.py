# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent references for galerkin.finite_strain_plasticity3d, written without the engine.

R1 integrates a material point on the plastic deformation gradient Fp (polar decomposition by SVD,
the matrix exponential and a scalar root search); R2 is uniaxial stress in closed form in the
logarithmic strain; R3 solves the thick sphere as a one-dimensional total-Lagrangian problem in
the reference radius. The model is the engine's: Hencky elasticity, von Mises yield with linear
isotropic hardening, zero plastic spin, the backward exponential map.
"""
import numpy as np
from scipy import sparse
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve

E, NU, SY, H = 200e9, 0.3, 250e6, 10e9


def lame(young=E, poisson=NU):
    return young * poisson / ((1 + poisson) * (1 - 2 * poisson)), young / (2 * (1 + poisson))


def _dev(a):
    return a - np.trace(a) / 3 * np.eye(3)


# ------------------------------------------------------------------------------------------------ R1
def _mandel(fe, lam, mu):
    """Rotation Re and the Mandel stress lam tr(eps) I + 2 mu eps, eps = ln Ue, of Fe = Re Ue (SVD)."""
    w, s, vt = np.linalg.svd(fe)
    eps = vt.T @ np.diag(np.log(s)) @ vt
    return w @ vt, lam * np.trace(eps) * np.eye(3) + 2 * mu * eps


def point_step(f, fp, ep, *, young=E, poisson=NU, yield_stress=SY, hardening=H):
    """One backward exponential-map step on Fp: (Fp, ep, Kirchhoff stress tau)."""
    lam, mu = lame(young, poisson)
    rot, m = _mandel(f @ np.linalg.inv(fp), lam, mu)
    yield_value = np.linalg.norm(_dev(m)) - np.sqrt(2 / 3) * (yield_stress + hardening * ep)
    if yield_value <= 64 * np.finfo(float).eps * np.linalg.norm(_dev(m)):
        return fp, ep, rot @ m @ rot.T
    direction = _dev(m) / np.linalg.norm(_dev(m))

    def g(dgamma):
        _, m1 = _mandel(f @ np.linalg.inv(fp) @ expm(-dgamma * direction), lam, mu)
        return np.linalg.norm(_dev(m1)) - np.sqrt(2 / 3) * (yield_stress + hardening * (ep + np.sqrt(2 / 3) * dgamma))

    dgamma = brentq(g, 0.0, yield_value / (2 * mu) * (1 + 1e-9), xtol=1e-18, rtol=1e-15)
    fp1 = expm(dgamma * direction) @ fp
    rot1, m1 = _mandel(f @ np.linalg.inv(fp1), lam, mu)
    # backward Euler: the flow direction is that of the end-of-step stress
    assert np.abs(_dev(m1) / np.linalg.norm(_dev(m1)) - direction).max() < 1e-9
    return fp1, ep + np.sqrt(2 / 3) * dgamma, rot1 @ m1 @ rot1.T


def point_path(gradients, **material):
    """[(tau, ep, Cp^-1)] after each deformation gradient of the path, from the stress-free state."""
    fp, ep, out = np.eye(3), 0.0, []
    for f in gradients:
        fp, ep, tau = point_step(np.asarray(f, dtype=float), fp, ep, **material)
        fp_inv = np.linalg.inv(fp)
        out.append((tau, ep, fp_inv @ fp_inv.T))
    return out


def shear(gamma):
    f = np.eye(3)
    f[0, 1] = gamma
    return f


# ------------------------------------------------------------------------------------------------ R2
def uniaxial(stretches, *, young=E, poisson=NU, yield_stress=SY, hardening=H):
    """Uniaxial stress along x for axial stretches: [(lateral stretch, tau_xx, ep, Cp^-1 diagonal, J)]."""
    eps_p, acc, out = 0.0, 0.0, []
    for stretch in stretches:
        e = np.log(stretch)
        trial = young * (e - eps_p)
        f = abs(trial) - (yield_stress + hardening * acc)
        if f > 0:
            delta = f / (young + hardening)
            eps_p += np.sign(trial) * delta
            acc += delta
            trial -= young * np.sign(trial) * delta
        lateral = -poisson * trial / young - eps_p / 2
        jacobian = np.exp(e + 2 * lateral)
        out.append((np.exp(lateral), trial, acc, np.exp([-2 * eps_p, eps_p, eps_p]), jacobian))
    return out


# ------------------------------------------------------------------------------------------------ R3
_GAUSS3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9)


def _principal_return(e_trial, ep, lam, mu, yield_stress, hardening):
    """Closed-form return of principal trial log strains (Q, 3): tau, d tau/d e, elastic strains, ep."""
    bulk = lam + 2 * mu / 3
    trace = e_trial.sum(1)
    s = 2 * mu * (e_trial - trace[:, None] / 3)
    norm = np.linalg.norm(s, axis=1)
    f = norm - np.sqrt(2 / 3) * (yield_stress + hardening * ep)
    ident, ones = np.eye(3), np.ones((3, 3))
    modulus = np.broadcast_to(lam * ones + 2 * mu * ident, (len(e_trial), 3, 3)).copy()
    elastic, ep_new = e_trial.copy(), ep.copy()
    active = f > 0
    if active.any():
        dgamma = f[active] / (2 * mu + 2 * hardening / 3)
        n = s[active] / norm[active, None]
        ep_new[active] = ep[active] + np.sqrt(2 / 3) * dgamma
        elastic[active] = e_trial[active] - dgamma[:, None] * n
        theta = 1 - 2 * mu * dgamma / norm[active]
        thetabar = 1 / (1 + hardening / (3 * mu)) - (1 - theta)
        modulus[active] = (bulk * ones + 2 * mu * theta[:, None, None] * (ident - ones / 3)
                           - 2 * mu * thetabar[:, None, None] * np.einsum("qi,qj->qij", n, n))
    tau = lam * elastic.sum(1)[:, None] + 2 * mu * elastic
    return tau, modulus, elastic, ep_new


class Sphere1D:
    """Thick sphere a < R < b, inner radial displacement prescribed, outer face free; P2 elements in R."""

    def __init__(self, a, b, elements, *, young=E, poisson=NU, yield_stress=SY, hardening=0.0):
        self.a, self.b, self.ne = a, b, elements
        self.lam, self.mu = lame(young, poisson)
        self.yield_stress, self.hardening = yield_stress, hardening
        self.x = np.linspace(a, b, 2 * elements + 1)
        self.conn = np.array([[2 * e, 2 * e + 1, 2 * e + 2] for e in range(elements)])
        xi, w = _GAUSS3
        self.shape = np.stack([xi * (xi - 1) / 2, 1 - xi ** 2, xi * (xi + 1) / 2], 1)
        self.dshape = np.stack([xi - 0.5, -2 * xi, xi + 0.5], 1)
        xe = self.x[self.conn]
        self.radius = xe @ self.shape.T
        self.jac = xe @ self.dshape.T
        self.weight = w[None, :] * self.jac * self.radius ** 2
        self.ep = np.zeros(3 * elements)
        self.eps_p = np.zeros((3 * elements, 3))

    def _state(self, u):
        ue = u[self.conn]
        radial = 1 + (ue @ self.dshape.T) / self.jac
        hoop = 1 + (ue @ self.shape.T) / self.radius
        stretch = np.stack([radial.ravel(), hoop.ravel(), hoop.ravel()], 1)
        tau, modulus, elastic, ep = _principal_return(np.log(stretch) - self.eps_p, self.ep, self.lam, self.mu,
                                                      self.yield_stress, self.hardening)
        return stretch, tau, modulus, elastic, ep

    def residual(self, u):
        stretch, tau, modulus, _, _ = self._state(u)
        ne = self.ne
        nominal = tau / stretch
        pr = nominal[:, 0].reshape(ne, 3)
        pt = (nominal[:, 1] + nominal[:, 2]).reshape(ne, 3)
        local = (np.einsum("eq,eq,qa->ea", self.weight, pr / self.jac, self.dshape)
                 + np.einsum("eq,eq,qa->ea", self.weight, pt / self.radius, self.shape))
        r = np.zeros(len(self.x))
        np.add.at(r, self.conn, local)
        dp = (modulus / stretch[:, None, :] / stretch[:, :, None]
              - np.einsum("qi,ij->qij", tau / stretch ** 2, np.eye(3))).reshape(ne, 3, 3, 3)
        gr = self.dshape[None] / self.jac[:, :, None]
        gt = self.shape[None] / self.radius[:, :, None]
        grads = (gr, gt, gt)
        ke = np.zeros((ne, 3, 3))
        for i in range(3):
            for j in range(3):
                ke += np.einsum("eq,eq,eqa,eqb->eab", self.weight, dp[:, :, i, j], grads[i], grads[j])
        rows = np.repeat(self.conn, 3, axis=1).ravel()
        cols = np.tile(self.conn, (1, 3)).ravel()
        n = len(self.x)
        return r, sparse.csc_matrix((ke.ravel(), (rows, cols)), shape=(n, n))

    def solve_path(self, targets):
        """Inner radial displacements in order: (nominal inner pressure (Pa), u(b) (m)) after each."""
        u = np.zeros(len(self.x))
        out = []
        for target in targets:
            u = u + (target - u[0]) * (self.a / self.x) ** 2
            for _ in range(50):
                r, k = self.residual(u)
                du = spsolve(k[1:, 1:], -r[1:])
                u[1:] += du
                if np.abs(du).max() <= 1e-15 * np.abs(u).max():
                    break
            r, _ = self.residual(u)
            _, _, _, elastic, ep = self._state(u)
            stretch = self._state(u)[0]
            self.eps_p, self.ep = np.log(stretch) - elastic, ep
            # the internal force at R = a per unit solid angle is -a^2 P_r(a) = a^2 p
            out.append((r[0] / self.a ** 2, u[-1]))
        return np.array(out)
