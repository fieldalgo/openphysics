# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A spinning, geometrically exact beam (Reissner, Simo): the reference for spinning solids that bend.

Independent of galerkin: it uses NumPy and SciPy only and starts from the energies. The beam is straight along x at
rest, with position r(s) and section rotation R(s). Its strains Gamma = R^T r' - e1 and kappa = axial(R^T R') are exact
for any rotation, with the energy

    V = 1/2 int Gamma . diag(EA, kGA, kGA) Gamma + kappa . diag(GJ, EI2, EI3) kappa ds,

and in the frame that turns with the angular velocity W its kinetic energy is

    T = 1/2 int rho A |r_t + W x (r - x0)|^2 + w . rho diag(I2 + I3, I2, I3) w ds,   w = axial(R^T R_t) + R^T W.

About a state, R -> R exp(theta) and exp is expanded to second order, which is exact for the first two derivatives of
T - V at theta = 0. The derivatives come from a small second-order automatic differentiation. Static states are found by
Newton steps with exact rotation updates at the Gauss points, vibrations from the Lagrangian's second derivatives.
"""
import numpy as np
from numpy.polynomial import legendre
from scipy import linalg


class Jet:
    """Value, gradient and Hessian in 18 local variables, at many points: arrays (Q,), (Q, 18), (Q, 18, 18)."""

    __array_ufunc__ = None                      # NumPy arrays leave the arithmetic to this class

    def __init__(self, value, gradient, hessian):
        self.v, self.g, self.h = value, gradient, hessian

    def __add__(self, other):
        if isinstance(other, Jet):
            return Jet(self.v + other.v, self.g + other.g, self.h + other.h)
        return Jet(self.v + other, self.g, self.h)

    def __mul__(self, other):
        if isinstance(other, Jet):
            cross = self.g[:, :, None] * other.g[:, None, :]
            return Jet(self.v * other.v, self.v[:, None] * other.g + other.v[:, None] * self.g,
                       self.v[:, None, None] * other.h + other.v[:, None, None] * self.h + cross + cross.swapaxes(1, 2))
        other = np.broadcast_to(other, self.v.shape)
        return Jet(self.v * other, self.g * other[:, None], self.h * other[:, None, None])

    __radd__, __rmul__ = __add__, __mul__

    def __neg__(self):
        return self * -1.0

    def __sub__(self, other):
        return self + (-other)


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def combine(*terms):
    """sum of factor * vector over (factor, vector)."""
    return [sum((factor * vector[i] for factor, vector in terms[1:]), terms[0][0] * terms[0][1][i]) for i in range(3)]


def back(theta, a):
    """exp(-theta^) a to second order."""
    first = cross(theta, a)
    return combine((1.0, a), (-1.0, first), (0.5, cross(theta, first)))


def rate(theta, a):
    """axial(exp(-theta^) d exp(theta^)) for the increment a of theta, to second order in theta."""
    first = cross(theta, a)
    return combine((1.0, a), (-0.5, first), (1 / 6, cross(theta, first)))


def hat(v):
    out = np.zeros(v.shape[:-1] + (3, 3))
    out[..., 0, 1], out[..., 0, 2], out[..., 1, 2] = -v[..., 2], v[..., 1], -v[..., 0]
    return out - out.swapaxes(-1, -2)


def rotation(v):
    """(exp(v^), its right Jacobian), exact."""
    angle = np.linalg.norm(v, axis=-1)[..., None, None]
    small = angle < 1e-4
    a = np.where(small, 1.0, angle)
    s = np.where(small, 1 - angle ** 2 / 6, np.sin(a) / a)
    c = np.where(small, 0.5 - angle ** 2 / 24, (1 - np.cos(a)) / a ** 2)
    d = np.where(small, 1 / 6 - angle ** 2 / 120, (a - np.sin(a)) / a ** 3)
    k = hat(v)
    return np.eye(3) + s * k + c * k @ k, np.eye(3) - c * k + d * k @ k


def rectangle_torsion(width, depth):
    long, short = max(width, depth), min(width, depth)
    n = np.arange(1, 60, 2)
    series = np.sum(np.tanh(n * np.pi * long / (2 * short)) / n ** 5)
    return long * short ** 3 / 3 * (1 - 192 / np.pi ** 5 * short / long * series)


class ExactBeam:
    """``elements`` elements of ``degree`` along x from 0 to ``length``; section ``width`` (y) by ``depth`` (z)."""

    def __init__(self, *, length, width, depth, young, poisson, density, elements=6, degree=5, stiff=1.0):
        area, shear = width * depth, young / (2 * (1 + poisson))
        i2, i3 = width * depth ** 3 / 12, depth * width ** 3 / 12              # bending in z and in y
        k = 10 * (1 + poisson) / (12 + 11 * poisson)
        self.cn = stiff * np.array([young * area, k * shear * area, k * shear * area])
        self.cm = np.array([shear * rectangle_torsion(width, depth), young * i2, young * i3])
        self.line, self.spin = density * area, density * np.array([i2 + i3, i2, i3])
        # Lagrange functions on Gauss-Lobatto nodes, Gauss points of degree + 1
        inner = legendre.Legendre.basis(degree).deriv().roots().real
        x, (g, w) = np.r_[-1, np.sort(inner), 1], legendre.leggauss(degree + 1)
        coefficients = np.linalg.inv(legendre.legvander(x, degree))
        value = legendre.legvander(g, degree) @ coefficients
        slope = np.column_stack([legendre.legval(g, legendre.legder(c)) for c in coefficients.T])
        h = length / elements
        count = elements * degree + 1
        self.n = np.zeros((elements * len(g), count))
        self.d = np.zeros_like(self.n)
        self.s = np.empty(count)
        for e in range(elements):
            rows, cols = slice(e * len(g), (e + 1) * len(g)), slice(e * degree, e * degree + degree + 1)
            self.n[rows, cols], self.d[rows, cols] = value, slope * 2 / h
            self.s[cols] = h * (e + (x + 1) / 2)
        self.w, self.local = np.tile(w * h / 2, elements), (len(g), degree + 1)          # points, nodes of an element
        q = len(self.w)
        self.r = np.column_stack([self.s, np.zeros((count, 2))])
        self.big, self.kappa = np.tile(np.eye(3), (q, 1, 1)), np.zeros((q, 3))

    def density(self, spin, point):
        """T - V per length as a jet in (dr, dr', theta, theta', r_t, theta_t)."""
        q = len(self.w)
        variables = [Jet(np.zeros(q), np.tile(np.eye(18)[i], (q, 1)), np.zeros((q, 18, 18))) for i in range(18)]
        dr, dd, theta, dtheta, vr, vtheta = (variables[3 * i:3 * i + 3] for i in range(6))
        r, d = self.n @ self.r, self.d @ self.r
        body = lambda vector: [sum((self.big[:, j, i] * vector[j] for j in range(1, 3)), self.big[:, 0, i] * vector[0])
                               for i in range(3)]
        gamma = back(theta, body([dd[i] + d[:, i] for i in range(3)]))
        gamma[0] = gamma[0] - 1.0
        kappa = [a + b for a, b in zip(rate(theta, dtheta), back(theta, list(self.kappa.T)))]
        arm = [dr[i] + (r[:, i] - point[i]) for i in range(3)]
        velocity = [a + b for a, b in zip(vr, cross(list(spin), arm))]
        fixed = (self.big.swapaxes(1, 2) @ spin).T
        turning = [a + b for a, b in zip(rate(theta, vtheta), back(theta, list(fixed)))]
        square = lambda factors, vector: sum((f * (a * a) for f, a in zip(factors[1:], vector[1:])),
                                             factors[0] * (vector[0] * vector[0]))
        return (square([0.5 * self.line] * 3, velocity) + square(0.5 * self.spin, turning)
                - square(0.5 * self.cn, gamma) - square(0.5 * self.cm, kappa))

    def assemble(self, spin, point):
        """(force, K, C, M) of (r, theta) per node: M x_tt + C x_t + K x = 0 about the present state."""
        jet, count = self.density(np.asarray(spin, float), np.asarray(point, float)), len(self.s)
        # one element: its local variables (Q, 12) and velocities (Q, 6) from its nodal (r, theta)
        points, nodes = self.local
        n, d = self.n[:points, :nodes], self.d[:points, :nodes]
        shape, speed = np.zeros((points, 12, 6 * nodes)), np.zeros((points, 6, 6 * nodes))
        for i in range(3):
            shape[:, i, i::6], shape[:, 3 + i, i::6], shape[:, 6 + i, 3 + i::6], shape[:, 9 + i, 3 + i::6] = n, d, n, d
            speed[:, i, i::6], speed[:, 3 + i, 3 + i::6] = n, n
        force, k, mixed, m = np.zeros(6 * count), *np.zeros((3, 6 * count, 6 * count))
        for e in range(len(self.w) // points):
            q, x = slice(e * points, (e + 1) * points), slice(6 * e * (nodes - 1), 6 * (e * (nodes - 1) + nodes))
            w, h = self.w[q], jet.h[q]
            integrate = lambda a, h, b: np.einsum("qia,qib->ab", a, np.einsum("q,qij,qjb->qib", w, h, b))
            force[x] += np.einsum("q,qia,qi->a", w, shape, jet.g[q, :12])
            k[x, x] -= integrate(shape, h[:, :12, :12], shape)
            mixed[x, x] += integrate(speed, h[:, 12:, :12], shape)
            m[x, x] += integrate(speed, h[:, 12:, 12:], speed)
        return force, k, mixed - mixed.T, m

    def settle(self, held, *, spin=(0, 0, 0), point=(0, 0, 0), tip_force=(0, 0, 0), steps=5):
        """Newton to static equilibrium with the nodal components ``held`` fixed, in ``steps`` load steps."""
        count = 6 * len(self.s)
        free = np.setdiff1d(np.arange(count), held)
        spin, tip_force = np.asarray(spin, float), np.asarray(tip_force, float)
        for step in range(1, steps + 1):
            part = step / steps
            for _ in range(40):
                force, k, _, _ = self.assemble(np.sqrt(part) * spin, point)
                force[-6:-3] += part * tip_force
                move = np.zeros(count)
                move[free] = np.linalg.solve(k[np.ix_(free, free)], force[free])
                dr, theta = move.reshape(-1, 6)[:, :3], move.reshape(-1, 6)[:, 3:]
                turn, jacobian = rotation(self.n @ theta)
                self.kappa = (np.einsum("qij,qj->qi", jacobian, self.d @ theta)
                              + np.einsum("qji,qj->qi", turn, self.kappa))
                self.r, self.big = self.r + dr, self.big @ turn
                if max(np.max(np.abs(dr)) / self.s[-1], np.max(np.abs(theta))) < 1e-11:
                    break
            else:
                raise ValueError("the static beam did not converge")
        return self.r[-1] - [self.s[-1], 0, 0]

    def omega(self, held, count, *, spin=(0, 0, 0), point=(0, 0, 0)):
        """The ``count`` lowest omega (rad/s, rotating frame, Re >= 0) about the present state."""
        _, k, c, m = self.assemble(spin, point)
        free = np.setdiff1d(np.arange(6 * len(self.s)), held)
        k, c, m = (a[np.ix_(free, free)] for a in (k, c, m))
        scale = 1 / np.sqrt(np.diag(k))
        k, c, m = (scale[:, None] * a * scale for a in (k, c, m))
        unit = 1 / np.sqrt(np.max(np.abs(linalg.eigvals(np.linalg.solve(k, m)))))      # k may be indefinite
        inverse = linalg.eigvals(np.block([[-np.linalg.solve(k, c) * unit, -np.linalg.solve(k, m) * unit ** 2],
                                           [np.eye(len(free)), np.zeros_like(k)]]))
        rates = unit / inverse[np.abs(inverse) > 1e-9]
        rates = rates[(rates.imag <= 0) & (rates.real >= -1e-6 * np.abs(rates))]
        return 1j * rates[np.argsort(np.abs(rates))][:count]

    def critical_speeds(self, held, axis, count, *, highest, point=(0, 0, 0), samples=40):
        """The ``count`` lowest speeds (rad/s) below ``highest`` at which a rotating-frame frequency is zero.

        There K about the static shape loses one positive eigenvalue; the speeds are bracketed by that count on
        ``samples`` speeds and bisected. For a straight beam, whose static shape stays straight.
        """
        axis = np.asarray(axis, float) / np.linalg.norm(axis)
        free, start = np.setdiff1d(np.arange(6 * len(self.s)), held), (self.r, self.big, self.kappa)

        def negative(speed):
            self.r, self.big, self.kappa = start
            self.settle(held, spin=speed * axis, point=point, steps=1)
            k = self.assemble(speed * axis, point)[1][np.ix_(free, free)]
            return int(np.sum(linalg.eigvalsh((k + k.T) / 2) < 0))

        speeds = np.linspace(0, highest, samples + 1)
        counts, found = [negative(speed) for speed in speeds], []
        for low, high, below, above in zip(speeds, speeds[1:], counts, counts[1:]):
            for target in range(below + 1, above + 1):
                a, b = low, high
                while b - a > 1e-10 * highest:
                    middle = (a + b) / 2
                    a, b = (a, middle) if negative(middle) >= target else (middle, b)
                found.append((a + b) / 2)
        self.r, self.big, self.kappa = start
        if len(found) < count:
            raise ValueError(f"only {len(found)} critical speeds below {highest}")
        return np.array(found[:count])


#: nodal components (r, theta) held at a clamped first node
CLAMP = np.arange(6)
