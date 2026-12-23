# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form plane elasticity fields for the adaptive elasticity tests. NumPy only; imports no product code.

Every homogeneous field without body force comes from two complex potentials (Kolosov-Muskhelishvili):
    2 mu (u + i v) = kappa phi - z conj(phi') - conj(psi)
    sxx + syy = 4 Re phi',   syy - sxx + 2 i sxy = 2 (conj(z) phi'' + psi')
with kappa = 3 - 4 nu (plane strain) or (3 - nu)/(1 + nu) (plane stress).
``self_check`` checks each field by itself: strain from central differences of u against Hooke's law of the
stress, equilibrium with the body force, and the boundary tractions the problem states.
"""
import numpy as np


def kappa(nu, plane):
    return 3 - 4*nu if plane == "strain" else (3 - nu)/(1 + nu)


def lame(E, nu, plane):
    """(lambda, mu) of the plane law sigma = lambda tr(eps) I + 2 mu eps."""
    mu = E/(2*(1 + nu))
    return (E*nu/((1 + nu)*(1 - 2*nu)) if plane == "strain" else E*nu/(1 - nu**2)), mu


class Potential:
    def __init__(self, E, nu, plane):
        self.E, self.nu, self.plane = E, nu, plane
        self.mu, self.k = E/(2*(1 + nu)), kappa(nu, plane)

    def potentials(self, z):
        """phi, phi', phi'', psi, psi'."""
        raise NotImplementedError

    def u(self, p):
        z = p[:, 0] + 1j*p[:, 1]
        f, f1, _, g, _ = self.potentials(z)
        w = (self.k*f - z*np.conj(f1) - np.conj(g))/(2*self.mu)
        return np.column_stack([w.real, w.imag])

    def stress(self, p):
        """(xx, yy, xy) in Pa."""
        z = p[:, 0] + 1j*p[:, 1]
        _, f1, f2, _, g1 = self.potentials(z)
        s, d = 4*f1.real, 2*(np.conj(z)*f2 + g1)
        return np.column_stack([(s - d.real)/2, (s + d.real)/2, d.imag/2])

    def body(self, p):
        return np.zeros((len(p), 2))


def corner_exponent():
    """The mode-I exponent of a traction-free 3 pi/2 corner: the root of sin(3 pi x/2) = x in (0.5, 0.6)."""
    lo, hi = 0.5, 0.6
    for _ in range(200):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if np.sin(1.5*np.pi*mid) > mid else (lo, mid)
    return (lo + hi)/2


class CornerModeI(Potential):
    """(-1,1)^2 minus [0,1]x[-1,0]: symmetric about the bisector 3 pi/4; edges theta = 0 and 3 pi/2 traction free."""
    axis = np.exp(0.75j*np.pi)

    def __init__(self, E, nu, plane):
        super().__init__(E, nu, plane)
        self.x = corner_exponent()
        self.b = -(np.cos(1.5*np.pi*self.x) + self.x*np.cos(1.5*np.pi))

    def potentials(self, z):
        # In the frame turned by `axis`: phi = t^x, psi = b t^x. Turned back: phi(z) = axis f(t), psi = conj(axis) g(t).
        t, x, a = z/self.axis, self.x, self.axis
        r, th = np.abs(t), np.angle(t)
        power = lambda q: r**q*np.exp(1j*q*th)                          # noqa: E731
        return (a*power(x), x*power(x - 1), x*(x - 1)*power(x - 2)/a,
                np.conj(a)*self.b*power(x), np.conj(a)/a*self.b*x*power(x - 1))


class Kirsch(Potential):
    """Remote uniaxial tension S along x, traction-free hole of radius a at the origin."""
    def __init__(self, E, nu, plane, S=1.0, a=1.0):
        super().__init__(E, nu, plane)
        self.S, self.a = S, a

    def potentials(self, z):
        S, a = self.S, self.a
        return (S/4*(z + 2*a**2/z), S/4*(1 - 2*a**2/z**2), S*a**2/z**3,
                -S/2*(z + a**2/z - a**4/z**3), -S/2*(1 - a**2/z**2 + 3*a**4/z**4))


class PressurizedRing(Potential):
    """Pressure p on r = a, free r = b."""
    def __init__(self, E, nu, plane, p=1.0, a=1.0, b=2.0):
        super().__init__(E, nu, plane)
        self.p, self.a, self.b = p, a, b
        self.A = p*a**2/(2*(b**2 - a**2))
        self.C = -2*self.A*b**2

    def potentials(self, z):
        A, C = self.A, self.C
        return A*z, A + 0*z, 0*z, C/z, -C/z**2


class StiffnessJump:
    """Unit square, E = E1 for x < 1/2 and E1*contrast beyond, one nu. u = w/E with a smooth w that vanishes on
    x = 1/2, so u and the stress C(E=1) eps(w) are continuous there and the body force is the same on both sides."""
    def __init__(self, contrast, nu, plane, E1=1.0):
        self.c, self.nu, self.plane, self.E1 = contrast, nu, plane, E1
        self.lam, self.mu1 = lame(1.0, nu, plane)

    def modulus(self, p):
        return np.where(p[:, 0] > 0.5, self.E1*self.c, self.E1)

    @staticmethod
    def _w(p):
        """w and its first and second derivatives: w1 = q sin(pi x) sin(pi y), w2 = q x cos(pi y), q = x - 1/2."""
        P, x, y = np.pi, p[:, 0], p[:, 1]
        q, sx, cx, sy, cy = x - 0.5, np.sin(np.pi*x), np.cos(np.pi*x), np.sin(np.pi*y), np.cos(np.pi*y)
        w = (q*sx*sy, q*x*cy)
        d = (((sx + q*P*cx)*sy, q*sx*P*cy), ((2*x - 0.5)*cy, -q*x*P*sy))
        dd = (((2*P*cx - q*P**2*sx)*sy, (sx + q*P*cx)*P*cy, -q*sx*P**2*sy),      # xx, xy, yy of w1
              (2*cy, -(2*x - 0.5)*P*sy, -q*x*P**2*cy))                           # xx, xy, yy of w2
        return w, d, dd

    def u(self, p):
        return np.column_stack(self._w(p)[0])/self.modulus(p)[:, None]

    def stress(self, p):
        _, ((ax, ay), (bx, by)), _ = self._w(p)
        tr = ax + by
        return np.column_stack([self.lam*tr + 2*self.mu1*ax, self.lam*tr + 2*self.mu1*by, self.mu1*(ay + bx)])

    def body(self, p):
        _, _, ((axx, axy, ayy), (bxx, bxy, byy)) = self._w(p)
        lm = self.lam + self.mu1
        return -np.column_stack([self.mu1*(axx + ayy) + lm*(axx + bxy), self.mu1*(bxx + byy) + lm*(axy + byy)])


def traction(field, p, n):
    s = field.stress(p)
    return np.column_stack([s[:, 0]*n[:, 0] + s[:, 2]*n[:, 1], s[:, 2]*n[:, 0] + s[:, 1]*n[:, 1]])


def self_check():
    rng, out = np.random.default_rng(1), {}
    h = 1e-5

    def interior(name, field, pts, E):
        scale = np.max(np.abs(field.stress(pts)))
        ex, ey = np.array([[h, 0.0]]), np.array([[0.0, h]])
        dx, dy = ((field.u(pts + e) - field.u(pts - e))/(2*h) for e in (ex, ey))
        lam, mu = lame(E, field.nu, field.plane)
        tr = dx[:, 0] + dy[:, 1]
        hooke = np.column_stack([lam*tr + 2*mu*dx[:, 0], lam*tr + 2*mu*dy[:, 1], mu*(dy[:, 0] + dx[:, 1])])
        sx, sy = ((field.stress(pts + e) - field.stress(pts - e))/(2*h) for e in (ex, ey))
        div = np.column_stack([sx[:, 0] + sy[:, 2], sx[:, 2] + sy[:, 1]]) + field.body(pts)
        out[name] = (float(np.max(np.abs(hooke - field.stress(pts)))/scale), float(np.max(np.abs(div))/scale))

    r, th = rng.uniform(0.2, 1, 400), rng.uniform(0.05, 1.5*np.pi - 0.05, 400)
    polar = np.column_stack([r*np.cos(th), r*np.sin(th)])
    ring = np.column_stack([(1 + r)*np.cos(th), (1 + r)*np.sin(th)])
    square = rng.uniform(0.01, 0.99, (400, 2))
    square = square[np.abs(square[:, 0] - 0.5) > 1e-3]
    for plane in ("strain", "stress"):
        E, nu = 3.0, 0.3
        corner, hole, tube = CornerModeI(E, nu, plane), Kirsch(E, nu, plane), PressurizedRing(E, nu, plane)
        interior(f"corner {plane}", corner, polar, E)
        interior(f"kirsch {plane}", hole, ring, E)
        interior(f"ring {plane}", tube, ring, E)
        for contrast in (1.0, 1e4):
            f = StiffnessJump(contrast, nu, plane)
            for side in (square[square[:, 0] < 0.5], square[square[:, 0] > 0.5]):
                interior(f"jump {contrast:g} {plane} x={side[0, 0]:.2f}", f, side, f.modulus(side)[0])
        s = np.linspace(0.01, 1, 50)
        e0 = np.column_stack([s, 0*s]), np.tile([0.0, -1.0], (50, 1))
        e1 = np.column_stack([-1e-300*s, -s]), np.tile([1.0, 0.0], (50, 1))
        out[f"corner edges {plane}"] = tuple(float(np.max(np.abs(traction(corner, *e)))) for e in (e0, e1))
        c = np.column_stack([np.cos(th), np.sin(th)])
        out[f"hole traction {plane}"] = (float(np.max(np.abs(traction(hole, c, -c)))), )
        out[f"ring traction {plane}"] = (float(np.max(np.abs(traction(tube, c, -c) - c))),
                                         float(np.max(np.abs(traction(tube, 2*c, c)))))
        out[f"hole peak {plane}"] = (float(abs(hole.stress(np.array([[0.0, 1.0]]))[0, 0] - 3)), )
    return out
