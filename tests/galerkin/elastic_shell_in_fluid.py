# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms of an elastic spherical shell or solid sphere in an unbounded fluid, by harmonics (no engine code).

Navier's equation of 3D elasticity, not a thin-shell theory: per degree n, u = grad(phi) + curl curl(r psi) with
phi = z_n(k_L r) P_n and psi = z_n(k_T r) P_n, z_n = j_n and y_n, against p = c h_n(k r) P_n outside, exp(-i omega t). For
the potentials: J. J. Faran, J. Acoust. Soc. Am. 23 (1951) 405; A. C. Eringen and E. S. Suhubi, Elastodynamics II, ch. 8.
"""
import numpy as np
from scipy.special import eval_legendre, spherical_jn, spherical_yn


def hankel(n, x, derivative=False):
    return spherical_jn(n, x, derivative) + 1j * spherical_yn(n, x, derivative)


class ElasticShell:
    """Radii inner < r < outer (inner = 0: solid sphere), fluid outside, vacuum inside; omega in rad/s."""

    def __init__(self, outer, inner, youngs, poisson, density, fluid_density, sound_speed, omega):
        self.a, self.b, self.rho, self.fluid, self.omega = outer, inner, density, fluid_density, omega
        self.k = omega / sound_speed
        self.lame = youngs * poisson / ((1 + poisson) * (1 - 2 * poisson))
        self.shear = youngs / (2 * (1 + poisson))
        self.k_long = omega * np.sqrt(density / (self.lame + 2 * self.shear))
        self.k_shear = omega * np.sqrt(density / self.shear)

    def _column(self, n, r, z, kind):
        """(u_r, u_theta, sigma_rr, sigma_r_theta) at r, the theta ones per dP_n/dtheta."""
        order = n * (n + 1)
        q = self.k_long if kind == "long" else self.k_shear
        x = q * r
        f, g = z(n, x), z(n, x, True)
        second = -2 / x * g - (1 - order / x ** 2) * f
        if kind == "long":
            ur, ut = q * g, f / r
            return (ur, ut, -self.lame * q * q * f + 2 * self.shear * q * q * second,
                    self.shear * (ur / r + q * g / r - f / r ** 2 - ut / r))
        ur, ut = order * f / r, f / r + q * g
        return (ur, ut, 2 * self.shear * order * (q * g / r - f / r ** 2),
                self.shear * (ur / r + q * g / r - f / r ** 2 + q * q * second - ut / r))

    def degree(self, n, pressure=0.0, slope=0.0, traction=0.0, inner_traction=0.0):
        """(u_r at r = outer, p there, coefficient of h_n) for an incident p and dp/dr of degree n on the outer surface
        and radial tractions sigma_rr on the outer and the inner surface."""
        kinds = [("long", spherical_jn)] + ([("long", spherical_yn)] if self.b else [])
        if n:
            kinds += [("shear", spherical_jn)] + ([("shear", spherical_yn)] if self.b else [])
        out = [self._column(n, self.a, z, kind) for kind, z in kinds]
        x = self.k * self.a
        rows = [[c[2] for c in out] + [hankel(n, x)],
                [-self.fluid * self.omega ** 2 * c[0] for c in out] + [self.k * hankel(n, x, True)]]
        right = [traction - pressure, -slope]
        if n:
            rows.append([c[3] for c in out] + [0.0])
            right.append(0.0)
        if self.b:
            inside = [self._column(n, self.b, z, kind) for kind, z in kinds]
            rows.append([c[2] for c in inside] + [0.0])
            right.append(inner_traction)
            if n:
                rows.append([c[3] for c in inside] + [0.0])
                right.append(0.0)
        matrix = np.array(rows, dtype=complex)
        columns = np.abs(matrix).max(axis=0)
        matrix = matrix / columns
        lines = np.abs(matrix).max(axis=1)
        solution = np.linalg.solve(matrix / lines[:, None], np.array(right, dtype=complex) / lines) / columns
        ur = sum(v * c[0] for v, c in zip(solution, out))
        return ur, pressure + solution[-1] * hankel(n, x), solution[-1]

    def plane_wave(self, cosine):
        """(p, u_r) on the outer surface in the wave exp(i k z)."""
        x = self.k * self.a
        p = ur = 0.0
        for n in range(int(np.ceil(x)) + 18):
            scale = (2 * n + 1) * 1j ** n
            u, q, _ = self.degree(n, scale * spherical_jn(n, x), scale * self.k * spherical_jn(n, x, True))
            p, ur = p + q * eval_legendre(n, cosine), ur + u * eval_legendre(n, cosine)
        return p, ur

    def body_force(self, density, cosine):
        """(p, u_r) on the outer surface for the uniform body force ``density`` (N/m^3) along z: the stress-free
        translation -density/(rho omega^2) plus the n = 1 field that it drives in the fluid."""
        shift = -density / (self.rho * self.omega ** 2)
        # the translation moves the fluid: dp/dr = rho_f omega^2 shift, entered as an opposite incident slope
        u, p, _ = self.degree(1, 0.0, -self.fluid * self.omega ** 2 * shift)
        return p * cosine, (u + shift) * cosine

    def pole(self, n, start):
        """The complex ka near ``start`` where degree n resonates (radial outer traction), its imaginary part the
        radiation damping."""
        c = self.omega / self.k

        def inverse(ka):
            other = ElasticShell.__new__(ElasticShell)
            other.__dict__.update(self.__dict__)
            other.omega = ka * c / self.a
            other.k = ka / self.a
            other.k_long, other.k_shear = (v * other.omega / self.omega for v in (self.k_long, self.k_shear))
            return 1.0 / other.degree(n, traction=1.0)[0]
        ka = complex(start)
        for _ in range(60):
            step = 1e-6 * abs(ka)
            f = inverse(ka)
            change = f / ((inverse(ka + step) - inverse(ka - step)) / (2 * step))
            ka -= change
            if abs(change) < 1e-13 * abs(ka):
                break
        return ka
