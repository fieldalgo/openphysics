# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed form of a conducting cylinder in a uniform axial AC field (test support for em.induction_heating3d).

Written from Bessel functions and quadrature with SciPy only; nothing here calls galerkin or the galerkin test
helpers. A cylinder r < a of conductivity sigma (mu_r = 1) inside an infinitely long winding of n I ampere-turns per
metre sees H0 = n I at r = a. In exp(+j omega t), k^2 = -j omega mu0 sigma (k = (1 - j)/delta):

    H_z(r) = H0 J0(kr) / J0(ka),   J_phi(r) = -dH_z/dr = H0 k J1(kr) / J0(ka),   p(r) = |J_phi|^2 / (2 sigma).

The loss inside radius s is Q(s) = int_0^s p 2 pi t dt = pi H0^2 |k|^2 L(s) / (sigma |J0(ka)|^2) with the Lommel
integral L(s) = int_0^s t |J1(kt)|^2 dt = s (k* J1(ks) J1'(k* s) - k J1'(ks) J1(k* s)) / (k^2 - k*^2), which the
quadrature checks. Steady heat with k_in for r < a and k_out beyond, T(R) = T_wall and no axial flow:

    T(r) = T_wall + int_r^R Q(min(s, a)) / (2 pi s k(s)) ds.
"""
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import jv, jvp

MU0 = 4e-7 * math.pi


class Cylinder:
    def __init__(self, *, a, sigma, frequency, h0, k_in, k_out, outer, wall):
        self.a, self.sigma, self.h0 = a, sigma, h0
        self.k_in, self.k_out, self.outer, self.wall = k_in, k_out, outer, wall
        omega = 2 * math.pi * frequency
        self.delta = math.sqrt(2 / (omega * MU0 * sigma))
        self.k = (1 - 1j) / self.delta
        self.j0a = jv(0, self.k * a)

    def loss_density(self, r):
        """W/m^3 at radius r (r <= a), array-safe."""
        r = np.asarray(r, dtype=float)
        j = self.h0 * self.k * jv(1, self.k * r) / self.j0a
        return np.abs(j) ** 2 / (2 * self.sigma)

    def lommel(self, s):
        k, c = self.k, np.conj(self.k)
        return (s * (c * jv(1, k * s) * jvp(1, c * s) - k * jvp(1, k * s) * jv(1, c * s)) / (k * k - c * c)).real

    def loss_inside(self, s):
        """W/m: Q(s), the loss per length inside radius s (s <= a), by the Lommel integral."""
        return math.pi * self.h0 ** 2 * abs(self.k) ** 2 * self.lommel(s) / (self.sigma * abs(self.j0a) ** 2)

    def loss_inside_by_quadrature(self, s):
        return quad(lambda t: float(self.loss_density(t)) * 2 * math.pi * t, 0.0, s, epsabs=0.0, epsrel=1e-13,
                    limit=500)[0]

    @property
    def loss_per_length(self):
        return self.loss_inside(self.a)

    def temperature(self, r):
        """K at radius r (0 <= r <= outer)."""
        a, total = self.a, self.loss_inside(self.a)
        if r >= a:
            return self.wall + total / (2 * math.pi * self.k_out) * math.log(self.outer / r)
        outside = total / (2 * math.pi * self.k_out) * math.log(self.outer / a)
        inside = quad(lambda s: self.loss_inside(s) / (2 * math.pi * s * self.k_in), r, a, epsabs=0.0,
                      epsrel=1e-12, limit=200)[0] if r > 0 else quad(
            lambda s: self.loss_inside(s) / (2 * math.pi * s * self.k_in) if s > 0 else 0.0, 0.0, a, epsabs=0.0,
            epsrel=1e-12, limit=200)[0]
        return self.wall + outside + inside

    def temperatures(self, radii):
        """K at many radii: exact outside a; inside, the inner integral by a dense Gauss rule on [r, a]."""
        radii = np.asarray(radii, dtype=float)
        out = np.empty_like(radii)
        x, w = np.polynomial.legendre.leggauss(64)
        a, total = self.a, self.loss_inside(self.a)
        outside = total / (2 * math.pi * self.k_out) * math.log(self.outer / a)
        for i, r in enumerate(radii):
            if r >= a:
                out[i] = self.wall + total / (2 * math.pi * self.k_out) * math.log(self.outer / max(r, 1e-300))
                continue
            s = (a - r) / 2 * x + (a + r) / 2
            vals = np.array([self.loss_inside(t) / (2 * math.pi * t * self.k_in) for t in s])
            out[i] = self.wall + outside + float(np.sum(w * vals) * (a - r) / 2)
        return out
