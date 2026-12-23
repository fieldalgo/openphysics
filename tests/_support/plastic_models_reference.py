# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""References of the Chaboche and Drucker-Prager tests, written without galerkin.

Backward Euler updates solved by general root finders, closed forms, and a one-dimensional thick sphere
(quadratic radial elements, scalar updates) at the load factors of a 3D run.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq, root

I = np.eye(3)
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def dev(a):
    return a - np.trace(a)/3*I


def von_mises(a):
    return np.sqrt(1.5*np.sum(a*a))


def _pack(a):
    return np.array([a[i] for i in PAIRS])


def _unpack(v):
    a = np.zeros((3, 3))
    for x, (i, j) in zip(v, PAIRS):
        a[i, j] = a[j, i] = x
    return a


class Chaboche:
    """Constants of the registered cases; C, gamma per back stress."""

    def __init__(self, E=200e9, nu=.3, sy=200e6, C=(80e9, 10e9), g=(500., 50.), Q=0., b=0.):
        self.E, self.nu, self.sy, self.C, self.g, self.Q, self.b = E, nu, sy, np.array(C), np.array(g), Q, b
        self.G, self.K = E/2/(1 + nu), E/3/(1 - 2*nu)

    @property
    def inputs(self):
        return dict(youngs_modulus=self.E, poisson_ratio=self.nu, yield_stress=self.sy,
                    back_stress_modulus=list(self.C), back_stress_recovery=list(self.g),
                    isotropic_saturation_stress=self.Q, isotropic_saturation_rate=self.b)

    def radius(self, p):
        return self.sy + self.Q*(1 - np.exp(-self.b*p))

    def uniaxial_start(self):
        return 0., np.zeros(len(self.C)), 0.

    def uniaxial_step(self, state, strain):
        """Stress and state (plastic strain, back stresses, p) of one axial strain step."""
        ep, x, p = state
        trial = self.E*(strain - ep) - x.sum()
        if abs(trial) <= self.radius(p)*(1 + 1e-13):
            return self.E*(strain - ep), state
        d = np.sign(trial)

        def excess(dp):
            moved = (x + self.C*d*dp)/(1 + self.g*dp)
            return d*(self.E*(strain - ep - d*dp) - moved.sum()) - self.radius(p + dp)
        dp = brentq(excess, 0, abs(trial)/self.E, xtol=1e-18, rtol=1e-15)
        return self.E*(strain - ep - d*dp), (ep + d*dp, (x + self.C*d*dp)/(1 + self.g*dp), p + dp)

    def tensor_start(self):
        return np.zeros((3, 3)), np.zeros((len(self.C), 3, 3)), 0.

    def tensor_step(self, state, strain):
        """The full tensor equations with a general root finder, 7 + 6 M unknowns."""
        ep, x, p = state
        count = len(x)
        s0 = 2*self.G*(dev(strain) - ep)
        if von_mises(s0 - x.sum(0)) <= self.radius(p):
            return s0 + self.K*np.trace(strain)*I, state

        def split(z):
            return (_unpack(z[:6])*self.sy,
                    np.array([_unpack(z[6 + 6*k:12 + 6*k]) for k in range(count)]).reshape(count, 3, 3)*self.sy,
                    z[-1]*self.sy/self.G)

        def equations(z):
            s, xn, dp = split(z)
            size = von_mises(s - xn.sum(0))
            n = 1.5*(s - xn.sum(0))/size
            rows = [_pack(s - s0 + 2*self.G*dp*n)/self.sy]
            rows += [_pack(xn[k]*(1 + self.g[k]*dp) - x[k] - 2/3*self.C[k]*dp*n)/self.sy for k in range(count)]
            return np.concatenate(rows + [[(size - self.radius(p + dp))/self.sy]])
        start = np.concatenate([_pack(s0*.9)/self.sy] + [_pack(xk)/self.sy for xk in x] + [[1e-3]])
        for method in ("hybr", "lm"):
            found = root(equations, start, method=method, tol=1e-14)
            if np.max(np.abs(found.fun)) < 1e-11:
                break
        assert np.max(np.abs(found.fun)) < 1e-11, found.message
        s, xn, dp = split(found.x)
        n = 1.5*(s - xn.sum(0))/von_mises(s - xn.sum(0))
        return s + self.K*np.trace(strain)*I, (ep + dp*n, xn, p + dp)

    def monotonic(self, ep):
        return self.radius(ep) + np.sum(self.C/self.g*(1 - np.exp(-self.g*ep)))

    def stabilized_half_range(self, plastic_range):
        return self.sy + np.sum(self.C/self.g*np.tanh(self.g*plastic_range/2))

    def ratchet(self, high, low):
        """Plastic strain gained per stress cycle with one back stress and no isotropic hardening."""
        a = self.C[0]/self.g[0]
        return np.log((a*a - (low + self.sy)**2)/(a*a - (high - self.sy)**2))/self.g[0]


def cone(friction, dilation, kind="compression"):
    """(eta, xi, etabar) of the Mohr-Coulomb match."""
    if kind == "plane_strain":
        t, u = np.tan(friction), np.tan(dilation)
        return 3*t/np.sqrt(9 + 12*t*t), 3/np.sqrt(9 + 12*t*t), 3*u/np.sqrt(9 + 12*u*u)
    s = -1 if kind == "compression" else 1
    f, d = np.sqrt(3)*(3 + s*np.sin(friction)), np.sqrt(3)*(3 + s*np.sin(dilation))
    return 6*np.sin(friction)/f, 6*np.cos(friction)/f, 6*np.sin(dilation)/d


def drucker_prager_step(E, nu, c0, H, constants, state, strain):
    """Stress, state (plastic strain, kappa) and branch: seven tensor unknowns on the cone, else the apex."""
    eta, xi, etabar = constants
    ep, kappa = state
    G, K = E/2/(1 + nu), E/3/(1 - 2*nu)
    pt, st = K*np.trace(strain - ep), 2*G*dev(strain - ep)

    def size(s):
        return np.sqrt(np.sum(s*s)/2)
    if size(st) + eta*pt <= xi*(c0 + H*kappa):
        return st + pt*I, state, "elastic"
    scale = max(c0, size(st), abs(pt))

    def equations(z):
        sig, dl = _unpack(z[:6])*scale, z[6]*scale/G
        s, p = dev(sig), np.trace(sig)/3
        return np.append(_pack(sig - st - pt*I + dl*(G*s/max(size(s), 1e-300) + K*etabar*I)),
                         size(s) + eta*p - xi*(c0 + H*(kappa + xi*dl)))/scale
    found = root(equations, np.append(_pack(.9*st + pt*I)/scale, 0.), tol=1e-14)
    sig, dl = _unpack(found.x[:6])*scale, found.x[6]*scale/G
    if np.max(np.abs(found.fun)) < 1e-11 and np.sum(dev(sig)*st) >= 0 and dl >= 0:
        return sig, (ep + dl*(dev(sig)/(2*size(dev(sig))) + etabar/3*I), kappa + xi*dl), "cone"
    if etabar:
        dv = brentq(lambda v: xi/eta*(c0 + H*(kappa + xi/etabar*v)) - pt + K*v, 0, 10*max(pt, c0)/K,
                    xtol=1e-18, rtol=1e-15)
    else:
        dv = (pt - xi*c0/eta)/K
    return (pt - K*dv)*I, (ep + st/(2*G) + dv/3*I, kappa + (xi/etabar*dv if etabar else 0.)), "apex"


def oedometer(E, nu, c, constants, strain):
    """Axial and lateral stress of uniaxial compressive strain < 0, perfect plasticity, in closed form."""
    G, K = E/2/(1 + nu), E/3/(1 - 2*nu)
    eta, xi, etabar = constants
    slope = 2*G/np.sqrt(3) - eta*K
    dl = max(0., (-slope*strain - xi*c)/(G + K*eta*etabar))
    size, p = 2*G*abs(strain)/np.sqrt(3) - G*dl, K*strain - K*etabar*dl
    return p - 2/np.sqrt(3)*size, p + size/np.sqrt(3)


def drucker_prager_sphere(E, nu, c, constants, a, b, plastic_radius):
    """Pressure, u(a) and u(b) of a thick sphere, perfect plasticity: stress in closed form, u(a) from one ODE."""
    eta, xi, etabar = constants
    w = np.sqrt(3)
    d = 1/w + 2*eta/3
    A, B = (1/w - eta/3)/d, xi*c/d                    # yield: sigma_theta = A sigma_r + B
    r0 = plastic_radius
    M = brentq(lambda M: 2*M/b**3 + M/r0**3 - A*(2*M/b**3 - 2*M/r0**3) - B, 0, 1e3*c*b**3, rtol=1e-15)
    L, S, m = 2*M/b**3, B/(A - 1), 2*(A - 1)

    def radial(r):
        return (L - 2*M/r0**3 + S)*(r/r0)**m - S

    def elastic(r):
        return r*(L*(1 - 2*nu) + M/r**3*(1 + nu))/E
    ratio = (-1/w + etabar/3)/(1/(2*w) + etabar/3)    # plastic strain, radial over hoop: constant

    def rate(r, u):
        s = radial(r)
        t = A*s + B
        return (s - 2*nu*t)/E + ratio*(u/r - (t - nu*(s + t))/E)
    inner = solve_ivp(rate, (r0, a), [elastic(r0)], method="DOP853", rtol=1e-13, atol=1e-20).y[0, -1]
    return -radial(a), inner, elastic(b)


def tension_then_shear(E, nu, sy, tau):
    """J2, perfect plasticity, axial strain sy/E held while the shear stress grows to tau: sigma, gamma, the axial
    plastic strain and p. The stress moves on the yield surface: sigma = sy cos t, tau = sy/sqrt(3) sin t."""
    t = np.arcsin(np.sqrt(3)*tau/sy)
    log = np.log((1 + np.sin(t))/np.cos(t))
    gamma = tau*2*(1 + nu)/E + np.sqrt(3)*sy/E*(log - np.sin(t))
    return sy*np.cos(t), gamma, sy/E*(1 - np.cos(t)), -sy/E*np.log(np.cos(t))


def triaxial(E, nu, c, friction, dilation, confinement, axial):
    """Confining pressure, then the axial strain changed by ``axial`` (compression < 0 < extension) beyond
    yield, matching cone: Mohr-Coulomb strength, lateral strain and axial plastic strain."""
    sign = np.sign(axial)
    etabar = cone(friction, dilation, "compression" if sign < 0 else "tension")[2]
    strength = 2*(c*np.cos(friction) + confinement*np.sin(friction))/(1 + sign*np.sin(friction))
    plastic = axial - sign*strength/E
    ratio = (-sign/(2*np.sqrt(3)) + etabar/3)/(sign/np.sqrt(3) + etabar/3)     # plastic, lateral over axial
    lateral = -confinement*(1 - 2*nu)/E - nu*sign*strength/E + ratio*plastic
    return -confinement + sign*strength, lateral, plastic


def confined_sphere(E, nu, c, constants, a, b, plastic_radius, confinement):
    """Inner pressure, u(a) and u(b): both faces under ``confinement``, then the inner pressure raised. The
    uniform stress only shifts the cohesion."""
    eta, xi, _ = constants
    more, inner, outer = drucker_prager_sphere(E, nu, c + eta*confinement/xi, constants, a, b, plastic_radius)
    uniform = -confinement*(1 - 2*nu)/E
    return confinement + more, inner + uniform*a, outer + uniform*b


def chaboche_sphere(m, a, b, pressures, elements=400, outer=None):
    """u(a) and u(b) after every inner pressure of ``pressures``, with backward Euler steps between them.
    ``outer`` gives the pressure on the outer face at the same steps."""
    points, weights = np.polynomial.legendre.leggauss(3)
    x = np.linspace(a, b, 2*elements + 1)
    conn = np.arange(3) + 2*np.arange(elements)[:, None]
    shape = np.stack([points*(points - 1)/2, 1 - points**2, points*(points + 1)/2], 1)
    slope = np.stack([points - .5, -2*points, points + .5], 1)
    r, jac = x[conn] @ shape.T, x[conn] @ slope.T
    B, T, W = slope[None]/jac[..., None], shape[None]/r[..., None], weights*jac*r*r
    C, g, G = m.C[:, None], m.g[:, None], m.G
    e, X, p = np.zeros(r.size), np.zeros((len(m.C), r.size)), np.zeros(r.size)
    outer = np.zeros(len(pressures)) if outer is None else outer
    u, out, size = np.zeros(x.size), [], max(np.max(np.abs(pressures))*a*a, np.max(np.abs(outer))*b*b)

    def update(ed):
        """t = sigma_theta - sigma_r from ed = eps_theta - eps_r, by bisection."""
        t0 = 2*G*(ed - e)
        d = np.sign(t0 - X.sum(0))
        on = d*(t0 - X.sum(0)) > m.radius(p)*(1 + 1e-13)
        low, high = np.zeros_like(ed), np.abs(t0 - X.sum(0))/(3*G)
        for _ in range(70):
            q = (low + high)/2
            up = d*(t0 - 3*G*d*q - ((X + C*d*q)/(1 + g*q)).sum(0)) > m.radius(p + q)
            low, high = np.where(up, q, low), np.where(up, high, q)
        dp = np.where(on, (low + high)/2, 0.)
        Xn = (X + C*d*dp)/(1 + g*dp)
        h = 3*G + ((C - g*d*Xn)/(1 + g*dp)).sum(0) + m.Q*m.b*np.exp(-m.b*(p + dp))
        return t0 - 3*G*d*dp, np.where(on, 2*G*(1 - 3*G/h), 2*G), (e + 1.5*d*dp, Xn, p + dp)
    D, V = T - B, B + 2*T
    for pressure, back in zip(pressures, outer):
        last = np.inf
        for _ in range(60):
            t, ct, new = update(np.einsum("eqn,en->eq", D, u[conn]).ravel())
            t, ct, mean = t.reshape(r.shape), ct.reshape(r.shape), m.K*np.einsum("eqn,en->eq", V, u[conn])
            force = np.zeros(x.size)
            np.add.at(force, conn, 2/3*np.einsum("eq,eqn->en", W*t, D) + np.einsum("eq,eqn->en", W*mean, V))
            force[0] -= pressure*a*a
            force[-1] += back*b*b
            norm = np.linalg.norm(force)/size
            if norm < 1e-12 or (norm < 1e-10 and norm >= last/2):
                break
            last = norm
            k = 2/3*np.einsum("eq,eqi,eqj->eij", W*ct, D, D) + m.K*np.einsum("eq,eqi,eqj->eij", W, V, V)
            banded = np.zeros((5, x.size))
            for i in range(3):
                for j in range(3):
                    np.add.at(banded, (2 + i - j, conn[:, j]), k[:, i, j])
            u = u - solve_banded((2, 2), banded, force)
        else:
            raise RuntimeError("the radial reference did not converge")
        e, X, p = new
        out.append((u[0], u[-1]))
    return np.array(out)
