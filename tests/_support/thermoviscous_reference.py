"""Closed forms for the thermoviscous acoustics tests, derived apart from the solver (exp(-i omega t)).

A field of the linearised equations is a sum of an acoustic, a thermal and a vortical part. The first two come from a
potential, u = grad phi, lap phi = -q^2 phi, with two roots q^2 of the dispersion relation; the third is divergence
free with lap u = -q_v^2 u, q_v^2 = i omega rho / eta. The wall conditions u = 0 and T = 0 couple them.
"""
from dataclasses import dataclass, replace

import mpmath as mp
import numpy as np
from scipy.special import jv, spherical_jn, spherical_yn

SHAPES = ("slit", "circle")


@dataclass(frozen=True)
class Air:
    rho: float = 1.2043
    c: float = 343.2
    eta: float = 1.814e-5
    kappa: float = 0.02587
    cp: float = 1006.0
    t0: float = 293.15
    eta_b: float = 0.0
    frequency: float = 1000.0

    def at(self, **changes):
        return replace(self, **changes)

    @property
    def omega(self):
        return 2 * np.pi * self.frequency

    @property
    def gamma(self):
        return 1 + self.c ** 2 / (self.cp * self.t0)

    @property
    def delta_v(self):
        return np.sqrt(2 * self.eta / (self.rho * self.omega))

    @property
    def delta_t(self):
        return np.sqrt(2 * self.kappa / (self.rho * self.cp * self.omega))

    def arguments(self, layer=False):
        out = dict(frequency=self.frequency, mass_density=self.rho, speed_of_sound=self.c, dynamic_viscosity=self.eta,
                   thermal_conductivity=self.kappa, specific_heat_capacity=self.cp, ambient_temperature=self.t0)
        return out if layer else dict(out, bulk_viscosity=self.eta_b)

    def parts(self):
        """(q_a^2, q_t^2, q_v^2) and the factors T/phi, p/phi of the two potential parts."""
        w, a0 = mp.mpf(self.omega), 1 / mp.mpf(self.t0)
        rho, cp, k = mp.mpf(self.rho), mp.mpf(self.cp), mp.mpf(self.kappa)
        mu = 4 * mp.mpf(self.eta) / 3 + self.eta_b
        k_t = (1 + mp.mpf(self.c) ** 2 / (cp * self.t0)) / (rho * mp.mpf(self.c) ** 2)
        i = mp.mpc(0, 1)
        a, d, m = i * w * rho, -i * w * rho * cp, i * w * a0 ** 2 * self.t0
        roots = mp.polyroots([-k + i * w * mu * k_t * k, -d - i * w * (a * k_t * k - mu * (k_t * d + m)),
                              -i * w * a * (k_t * d + m)], maxsteps=200, extraprec=100)
        q = sorted(roots, key=abs)
        return q + [i * w * rho / self.eta], [-i * w * (a - mu * x) / (d + k * x) for x in q], [a - mu * x for x in q]


def errors_of(got, reference):
    """(|dK| / |K|, |d Im K| / Im K)."""
    return abs(got / reference - 1), abs(got.imag / reference.imag - 1)


def low_reduced_frequency(shape, a, air):
    """(K, Zc) of Zwikker and Kosten for a tube of radius or a slit of half-gap ``a``."""
    b = np.sqrt(1j * air.omega * air.rho / air.eta) * a
    f = (lambda z: np.tan(z) / z) if shape == "slit" else (lambda z: 2 * jv(1, z) / (z * jv(0, z)))
    slow, warm = 1 - f(b), 1 + (air.gamma - 1) * f(b * np.sqrt(air.eta * air.cp / air.kappa))
    return air.omega / air.c * np.sqrt(warm / slow), air.rho * air.c / np.sqrt(warm * slow)


def adiabatic_wavenumber(a, air):
    """K = k / sqrt(1 - f_v) of a slit of half-gap ``a`` with no-slip walls that pass no heat."""
    b = np.sqrt(1j * air.omega * air.rho / air.eta) * a
    return air.omega / air.c / np.sqrt(1 - np.tan(b) / b)


def layer_condition_wavenumber(shape, a, air):
    """K of the two-dimensional solution of the boundary-layer wall condition in a duct."""
    k = air.omega / air.c

    def residual(wave):
        q = mp.sqrt(k ** 2 - wave ** 2)
        slope = -q * (mp.tan(q * a) if shape == "slit" else mp.besselj(1, q * a) / mp.besselj(0, q * a))
        return slope - mp.mpc(1, 1) / 2 * (air.delta_v * wave ** 2 + (air.gamma - 1) * air.delta_t * k ** 2)

    return complex(mp.findroot(residual, mp.mpc(low_reduced_frequency(shape, a, air)[0]), tol=1e-24, verify=False))


class DuctMode:
    """The exact plane-like mode exp(i K y) of a slit (cross coordinate x) or tube (x = r)."""

    def __init__(self, shape, a, air):
        with mp.workdps(40):
            q, warm, press = air.parts()
            i = mp.mpc(0, 1)

            def matrix(wave):
                s = [mp.sqrt(v - wave * wave) for v in q]
                if shape == "slit":
                    slope = [-x * mp.tan(x * a) for x in s]
                    side = -i * wave * mp.tan(s[2] * a) / s[2]
                else:
                    slope = [-x * mp.besselj(1, x * a) / mp.besselj(0, x * a) for x in s]
                    side = -i * wave * mp.besselj(1, s[2] * a) / (s[2] * mp.besselj(0, s[2] * a))
                return mp.matrix([[i * wave, i * wave, 1], [slope[0], slope[1], side], [warm[0], warm[1], 0]]), s

            start = mp.mpc(low_reduced_frequency(shape, a, air)[0])
            wave = mp.findroot(lambda v: mp.det(matrix(v)[0]), start, tol=1e-50, verify=False, maxsteps=100)
            c1 = -warm[1] / warm[0]                                          # T = 0 on the wall with c2 = 1
            coefficients = [c1, mp.mpf(1), -i * wave * (c1 + 1)]             # u_y = 0 on the wall
            self.s = [complex(v) for v in matrix(wave)[1]]
        self.shape, self.a, self.air, self.K = shape, a, air, complex(wave)
        self.c = [complex(v) for v in coefficients]
        self.warm, self.press = [complex(v) for v in warm], [complex(v) for v in press]

    def profile(self, x):
        """u_x, u_y, T, p and the x derivatives of u_x, u_y, T, and u_x / x (zero for the slit), at y = 0."""
        c, k = self.c, self.K
        if self.shape == "slit":
            f = [np.cos(s * x) / np.cos(s * self.a) for s in self.s]
            g = [-s * np.sin(s * x) / np.cos(s * self.a) for s in self.s]
        else:
            f = [jv(0, s * x) / jv(0, s * self.a) for s in self.s]
            g = [-s * jv(1, s * x) / jv(0, s * self.a) for s in self.s]
        side = 1j * k * g[2] / self.s[2] ** 2                                # from div = 0 of the vortical part
        cross = c[0] * g[0] + c[1] * g[1] + c[2] * side
        over = cross / x if self.shape == "circle" else np.zeros_like(cross)
        along = 1j * k * (c[0] * f[0] + c[1] * f[1]) + c[2] * f[2]
        spread = -sum(ci * si ** 2 * fi for ci, si, fi in zip(c, self.s, f[:2])) - 1j * k * c[2] * f[2] - over
        return dict(cross=cross, along=along, warm=sum(ci * t * fi for ci, t, fi in zip(c, self.warm, f)),
                    p=sum(ci * t * fi for ci, t, fi in zip(c, self.press, f)), cross_x=spread,
                    along_x=1j * k * (c[0] * g[0] + c[1] * g[1]) + c[2] * g[2],
                    warm_x=sum(ci * t * gi for ci, t, gi in zip(c, self.warm, g)), over=over)

    def _rule(self, layers=40):
        """Gauss points over the cross-section, packed at the wall, with the measure (1 or 2 pi r)."""
        g, w = np.polynomial.legendre.leggauss(12)
        ends = self.a * (1 - np.linspace(1, 0, layers + 1) ** 3)
        h = np.diff(ends)
        x = (ends[:-1, None] + h[:, None] * (g + 1) / 2).ravel()
        w = (h[:, None] * w / 2).ravel()
        return x, w * (2 * np.pi * x if self.shape == "circle" else 1.0)

    def mean_pressure(self):
        x, w = self._rule()
        return np.sum(w * self.profile(x)["p"]) / np.sum(w)

    def dissipation(self, forward, backward, length):
        """(viscous, thermal) time-averaged power in 0 < y < length of the waves whose section mean pressures at
        y = 0 are ``forward`` exp(iKy) and ``backward`` exp(-iKy)."""
        x, w = self._rule()
        f, air = self.profile(x), self.air
        g, wy = np.polynomial.legendre.leggauss(24)
        mean, viscous, thermal = self.mean_pressure(), 0.0, 0.0
        for y, weight in zip((g + 1) / 2 * length, wy / 2 * length):
            p = forward / mean * np.exp(1j * self.K * y)
            m = backward / mean * np.exp(-1j * self.K * y)
            even, odd, ik = p + m, p - m, 1j * self.K                       # u_y is odd under y -> -y
            xx, yy, hoop = even * f["cross_x"], ik * even * f["along"], even * f["over"]
            shear = odd * (f["along_x"] + ik * f["cross"])
            div = xx + yy + hoop
            density = (2 * air.eta * (abs(xx) ** 2 + abs(yy) ** 2 + abs(hoop) ** 2) + air.eta * abs(shear) ** 2
                       + (air.eta_b - 2 * air.eta / 3) * abs(div) ** 2)
            viscous += weight * 0.5 * np.sum(w * density)
            heat = abs(even * f["warm_x"]) ** 2 + abs(ik * odd * f["warm"]) ** 2
            thermal += weight * 0.5 * air.kappa / air.t0 * np.sum(w * heat)
        return viscous, thermal


def _hankel(n, z, order=0):
    """h_n or its derivative, outgoing (exp(iz)/z)."""
    if order == 0:
        return spherical_jn(n, z) + 1j * spherical_yn(n, z)
    return spherical_jn(n, z, True) + 1j * spherical_yn(n, z, True)


class SphereField:
    """The outgoing field of a sphere of radius ``a`` that pulsates (order 0) or translates along z (order 1) with
    velocity 1 m/s, no slip and T = 0 on its surface. Points are (r, z)."""

    def __init__(self, order, a, air):
        with mp.workdps(40):
            q, warm, _press = air.parts()
        self.order = order
        q = [np.sqrt(complex(v)) for v in q]
        self.q = [v if v.imag > 0 else -v for v in q]
        self.warm = [complex(v) for v in warm]
        n, qs = order, self.q
        if order == 0:
            m = np.array([[x * _hankel(0, x * a, 1) for x in qs[:2]],
                          [t * _hankel(0, x * a) for t, x in zip(self.warm, qs)]])
            rhs = np.array([1, 0], dtype=complex)
        else:
            v = qs[2]
            m = np.array([[x * _hankel(1, x * a, 1) for x in qs[:2]] + [2 * _hankel(1, v * a) / a],
                          [_hankel(1, x * a) / a for x in qs[:2]]
                          + [_hankel(1, v * a) / a + v * _hankel(1, v * a, 1)],
                          [t * _hankel(1, x * a) for t, x in zip(self.warm, qs)] + [0]])
            rhs = np.array([1, 1, 0], dtype=complex)
        size = np.max(np.abs(m), axis=0)
        self.c = np.linalg.solve(m / size, rhs) / size
        self.n = n

    def velocity(self, r, z):
        big = np.hypot(r, z)
        cos, sin = z / big, r / big
        radial = sum(c * q * _hankel(self.n, q * big, 1) for c, q in zip(self.c, self.q[:2]))
        if self.n == 0:
            return np.stack([radial * sin, radial * cos], axis=-1)
        v = self.q[2]
        radial = (radial + self.c[2] * 2 * _hankel(1, v * big) / big) * cos
        polar = -sin * (sum(c * _hankel(1, q * big) / big for c, q in zip(self.c, self.q[:2]))
                        + self.c[2] * (_hankel(1, v * big) / big + v * _hankel(1, v * big, 1)))
        return np.stack([radial * sin + polar * cos, radial * cos - polar * sin], axis=-1)

    def temperature_change(self, r, z):
        big = np.hypot(r, z)
        out = sum(c * t * _hankel(self.n, q * big) for c, t, q in zip(self.c, self.warm, self.q))
        return out * (z / big if self.n else 1.0)
