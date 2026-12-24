# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A second solver of the lubricated line contact, for the tests of galerkin.elastohydrodynamic only. Imports no galerkin code.

Units of Hertz: X = x/a, P = p/p_h, H = h R/a^2. The Reynolds equation once integrated,

    rho H^3 P'/(lam eta) = rho H - rho_e H_e,    lam = 3 pi^2/(8 M^2),

is a first-order equation on an interval that ends at the unknown outlet X_e. P is a polynomial of degree ``DEGREE`` on each of a set of
panels, continuous, zero at both ends, and satisfies the equation at the Gauss points of every panel; with the load int P dX = pi/2 that
gives P, H_0 and X_e. The panels keep their places relative to the interval and are split where the last Legendre coefficient of P is
large. Once a pressure spike stands out, ``Spike`` takes over: its panels are tied to the place of the spike, one more unknown, where
rho H = rho_e H_e, and either alpha or the height of the spike is prescribed. The logarithmic integral of each Legendre polynomial over a panel is known in closed form (Legendre functions of the second kind).
"""
import math

import numpy as np
from numpy.polynomial import legendre
from scipy.optimize import root

PI, DEGREE = math.pi, 5
_GAUSS, _WEIGHT = legendre.leggauss(DEGREE)
_NODES = -np.cos(PI * np.arange(DEGREE + 1) / DEGREE)                                   # of the values on a panel, ends included
_TO_MODES = np.linalg.inv(legendre.legvander(_NODES, DEGREE))
_VALUE = legendre.legvander(_GAUSS, DEGREE) @ _TO_MODES
_SLOPE = np.column_stack([legendre.legval(_GAUSS, legendre.legder(np.eye(DEGREE + 1)[j])) for j in range(DEGREE + 1)]) @ _TO_MODES
_FAR, _FAR_WEIGHT = legendre.leggauss(32)


def film_moes(value, m):
    """h/R (2U)^(-1/2) of a film in units of Hertz."""
    return 8 * m / PI * value


def log_moments(z):
    """int P_n(t) ln|z - t| dt over (-1, 1), n = 0 to DEGREE, for an array z: (len(z), DEGREE + 1)."""
    z = np.asarray(z, dtype=float)
    out = np.empty((len(z), DEGREE + 1))
    far = np.abs(z) > 2.0
    out[far] = np.log(np.abs(z[far, None] - _FAR)) * _FAR_WEIGHT @ legendre.legvander(_FAR, DEGREE)
    y = z[~far]
    with np.errstate(divide="ignore", invalid="ignore"):
        up, down = np.where(y == -1, 0.0, (1 + y) * np.log(np.abs(1 + y))), np.where(y == 1, 0.0, (1 - y) * np.log(np.abs(1 - y)))
        q = [0.5 * np.log(np.abs((1 + y) / (1 - y)))]
    end = np.abs(np.abs(y) - 1) < 1e-14
    q[0] = np.where(end, 0.0, q[0])                                 # the logarithm cancels in the differences below; its finite part is kept
    q.append(y * q[0] - 1)
    for n in range(1, DEGREE + 1):
        q.append(((2 * n + 1) * y * q[n] - n * q[n - 1]) / (n + 1))
    near = [up + down - 2] + [2 * (q[n + 1] - q[n - 1]) / (2 * n + 1) for n in range(1, DEGREE + 1)]
    out[~far] = np.column_stack(near)
    return out


class Contact:
    """alpha p_h = L sqrt(M/(2 pi)); ``law`` is "barus" or "roelands" (then ``exponent`` z and ``reference`` p0/p_h); ``density`` p_r/p_h or None."""

    def __init__(self, m, l, inlet, law="barus", exponent=None, reference=None, density=None, tolerance=1e-4):
        self.m, self.l, self.inlet, self.tolerance = m, l, inlet, tolerance
        self.lam, self.alpha = 3 * PI**2 / (8 * m**2), l * math.sqrt(m / (2 * PI))     # alpha p_h is that of the wanted M throughout
        self.law, self.z, self.p0, self.pr = law, exponent, reference, density

    def set_speed(self, m):
        """Another M at the same alpha p_h."""
        self.m, self.lam = m, 3 * PI**2 / (8 * m**2)

    def mesh(self, edges):
        """Everything that depends on the panels only; ``edges`` run from 0 to 1 over the interval."""
        self.edges = edges
        half = 0.5 * np.diff(edges)
        middle = 0.5 * (edges[1:] + edges[:-1])
        count = len(half)
        self.n = count * DEGREE - 1                                                                  # interior values
        self.at = (middle[:, None] + half[:, None] * _GAUSS).ravel()
        self.places = np.append((middle[:, None] + half[:, None] * _NODES[:-1]).ravel(), 1.0)
        self.value, self.slope = np.zeros((len(self.at), count * DEGREE + 1)), np.zeros((len(self.at), count * DEGREE + 1))
        for j in range(count):
            rows, cols = slice(j * DEGREE, (j + 1) * DEGREE), slice(j * DEGREE, (j + 1) * DEGREE + 1)
            self.value[rows, cols], self.slope[rows, cols] = _VALUE, _SLOPE / half[j]
        self.log, self.log_e = self.logarithm(self.at), self.logarithm(np.ones(1))[0]
        self.area = np.zeros(count * DEGREE + 1)
        for j in range(count):
            self.area[j * DEGREE:(j + 1) * DEGREE + 1] += half[j] * 2 * _TO_MODES[0]
        inner = slice(1, -1)
        self.value, self.slope, self.area = self.value[:, inner], self.slope[:, inner], self.area[inner]

    def logarithm(self, where):
        """The interior values' share of int P ln|s - s'| ds' at places s of (0, 1)."""
        half, middle = 0.5 * np.diff(self.edges), 0.5 * (self.edges[1:] + self.edges[:-1])
        out = np.zeros((len(where), len(half) * DEGREE + 1))
        for j, (r, c) in enumerate(zip(half, middle)):
            moments = log_moments((where - c) / r)
            moments[:, 0] += 2 * math.log(r)
            out[:, j * DEGREE:(j + 1) * DEGREE + 1] += r * moments @ _TO_MODES
        return out[:, 1:-1]

    def fluidity(self, p, scale):
        """(1/eta, d ln eta/dP) with alpha scaled for the continuation."""
        a = self.alpha * scale
        if self.law == "barus":
            return np.exp(-a * p), np.full_like(p, a)
        base = np.maximum(1 + p / self.p0, 1e-6)
        return np.exp(-a * self.p0 / self.z * (base**self.z - 1)), a * base ** (self.z - 1)

    def rho(self, p):
        if self.pr is None:
            return np.ones_like(p), np.zeros_like(p)
        return (self.pr + 1.34 * p) / (self.pr + p), 0.34 * self.pr / (self.pr + p) ** 2

    def film(self, v, h0, end, where, log):
        size = end - self.inlet
        x = self.inlet + size * where
        return h0 + x**2 / 2 - size / PI * (log @ v + math.log(size) * (self.area @ v))

    def residual(self, y, scale):
        v, h0, end = y[:-2], y[-2], y[-1]
        size = end - self.inlet
        h, he = self.film(v, h0, end, self.at, self.log), self.film(v, h0, end, 1.0, self.log_e)
        p, dp = self.value @ v, self.slope @ v / size
        rho = self.rho(p)[0]
        return np.append(rho * h**3 * dp * self.fluidity(p, scale)[0] / self.lam - (rho * h - he), size * (self.area @ v) - PI / 2)

    def jacobian(self, y, scale):
        v, h0, end = y[:-2], y[-2], y[-1]
        size = end - self.inlet
        h = self.film(v, h0, end, self.at, self.log)
        p, dp = self.value @ v, self.slope @ v / size
        fluid, thick = self.fluidity(p, scale)
        rho, drho = self.rho(p)
        dh = -size / PI * (self.log + math.log(size) * self.area)
        dhe = -size / PI * (self.log_e + math.log(size) * self.area)
        c = rho * h**3 * fluid / self.lam
        by_p, by_h = c * dp * (drho / rho - thick) - drho * h, 3 * c * dp / h - rho
        J = np.zeros((len(y), len(y)))
        J[:-1, :-2] = c[:, None] * self.slope / size + by_p[:, None] * self.value + by_h[:, None] * dh + dhe
        J[:-1, -2] = by_h + 1.0
        J[-1, :-2] = size * self.area
        up, down = y.copy(), y.copy()
        up[-1] += 1e-6
        down[-1] -= 1e-6
        J[:, -1] = (self.residual(up, scale) - self.residual(down, scale)) / 2e-6
        return J

    def solve(self, upto=1.0):
        """The solution at the share ``upto`` of the pressure-viscosity coefficient, reached in steps from an isoviscous oil, on panels split as needed."""
        wanted = self.m
        self.set_speed(max(wanted, 20.0))                                 # a small M is reached from M = 20: its own start finds h < 0
        end = 1.0 + 0.5 / self.m**0.5
        size = end - self.inlet
        self.mesh((np.concatenate([-np.geomspace(-self.inlet, 1.5, 9)[:-1], np.linspace(-1.5, end, 11)]) - self.inlet) / size)
        x = self.inlet + size * self.places[1:-1]
        v = np.sqrt(np.maximum(1 - x**2, 0.0))
        v *= PI / 2 / (size * (self.area @ v))
        y = np.append(v, [2.0 - np.min(self.film(v, 0.0, end, self.at, self.log)), end])       # high: lower starts can reach roots with h < 0
        y = self.newton(y, 0.0)
        if y is None:
            raise RuntimeError("the isoviscous start did not converge")
        while self.m > wanted:
            self.set_speed(max(wanted, 0.8 * self.m))
            y = self.newton(y, 0.0)
            if y is None:
                raise RuntimeError("the continuation in M did not converge")
        y = self.refine(y, 0.0)
        reached, step = (0.0 if self.alpha > 0 else 1.0), 0.25
        while reached < upto:
            target, panels = min(upto, reached + step), self.edges
            trial = self.newton(y, target)
            if trial is not None:
                trial = self.refine(trial, target)
            if trial is None:
                self.mesh(panels)
                step /= 2
                if step < 1e-3:
                    raise RuntimeError(f"stopped at {reached:.3f} of alpha")
                continue
            y, reached, step = trial, target, 1.5 * step
        return y

    def refine(self, y, scale):
        for _ in range(25):
            full = np.concatenate([[0.0], y[:-2], [0.0]])
            modes = np.array([_TO_MODES @ full[j * DEGREE:(j + 1) * DEGREE + 1] for j in range(len(self.edges) - 1)])
            split = np.abs(modes[:, -1]) + np.abs(modes[:, -2]) > self.tolerance
            if not np.any(split):
                return y
            old = self.edges
            new = np.sort(np.concatenate([old, 0.5 * (old[1:] + old[:-1])[split]]))
            self.mesh(new)
            j = np.clip(np.searchsorted(old, self.places[1:-1], side="right") - 1, 0, len(old) - 2)
            t = (self.places[1:-1] - 0.5 * (old[j] + old[j + 1])) / (0.5 * (old[j + 1] - old[j]))
            y = np.append(np.einsum("in,in->i", legendre.legvander(t, DEGREE), modes[j]), y[-2:])
            y = self.newton(y, scale)
            if y is None:
                return None
        return None

    def newton(self, y, scale):
        found = root(self.residual, y, jac=self.jacobian, args=(scale,), method="lm", options={"xtol": 1e-14, "ftol": 1e-14, "maxiter": 60})
        y = found.x
        good = np.max(np.abs(found.fun)) < 1e-8 and np.min(self.film(y[:-2], y[-2], y[-1], self.at, self.log)) > 0
        return y if good else None

    def report(self, y):
        """Moes films (smallest, at X = 0), outlet, largest pressure and the spike (position, height), read from the panels on fine places."""
        v, h0, end = y[:-2], y[-2], y[-1]
        fine = np.linspace(-1, 1, 21)[:-1]
        half, middle = 0.5 * np.diff(self.edges), 0.5 * (self.edges[1:] + self.edges[:-1])
        s = (middle[:, None] + half[:, None] * fine).ravel()
        full = np.concatenate([[0.0], v, [0.0]])
        p = np.concatenate([legendre.legvander(fine, DEGREE) @ (_TO_MODES @ full[j * DEGREE:(j + 1) * DEGREE + 1]) for j in range(len(half))])
        h = self.film(v, h0, end, s, self.logarithm(s))
        x = self.inlet + (end - self.inlet) * s
        inner = np.flatnonzero((p[1:-1] > p[:-2]) & (p[1:-1] >= p[2:]) & (x[1:-1] > 0.3)) + 1
        spike = max(((float(x[i]), float(p[i])) for i in inner), key=lambda q: q[1], default=None)
        return {"smallest": film_moes(h.min(), self.m), "central": film_moes(np.interp(0.0, x, h), self.m), "outlet": end, "largest": float(p.max()),
                "spike": spike, "lowest": float(p.min()), "panels": len(half), "x": x, "p": p, "h": h}


class Spike(Contact):
    """The contact with panels tied to the spike. Unknowns: the values of P, H_0, the spike, the outlet and the share of alpha."""

    def start(self, share):
        """From a ``Contact`` solved at that share, where the pressure has a second maximum."""
        plain = Contact(self.m, self.l, self.inlet, self.law, self.z, self.p0, self.pr, self.tolerance)
        y = plain.solve(share)
        seen = plain.report(y)
        if seen["spike"] is None:
            raise RuntimeError(f"no spike at {share} of alpha")
        spike, self.peak = seen["spike"]
        self.panels(np.unique(np.concatenate([-np.geomspace(1, 0.02, 24), [0.0], np.geomspace(0.02, 1, 14)])))
        v = np.interp(spike + self.place(self.nodes, spike, y[-1])[1:-1], seen["x"], seen["p"])
        return self.settle(np.append(v, [y[-2], spike, y[-1], share]))

    def place(self, t, spike, end):
        """X less that of the spike; t runs from -1 at the inlet over 0 at the spike to 1 at the outlet."""
        return np.where(t < 0, (spike - self.inlet) * t, (end - spike) * t)

    def panels(self, t):
        self.edges = t
        half, middle, count = 0.5 * np.diff(t), 0.5 * (t[1:] + t[:-1]), len(t) - 1
        self.gauss = (middle[:, None] + half[:, None] * _GAUSS).ravel()
        self.nodes = np.append((middle[:, None] + half[:, None] * _NODES[:-1]).ravel(), t[-1])
        self.value = np.zeros((count * DEGREE, count * DEGREE + 1))
        for j in range(count):
            self.value[j * DEGREE:(j + 1) * DEGREE, j * DEGREE:(j + 1) * DEGREE + 1] = _VALUE
        self.value = self.value[:, 1:-1]
        self.top = int(np.flatnonzero(t == 0)[0]) * DEGREE - 1                                         # the spike among the interior values

    def integrals(self, spike, end, places=None):
        """X, the logarithmic integrals (at the Gauss points, or at ``places``, then the spike and the outlet), the slope and the load of
        the interior values."""
        edges = self.place(self.edges, spike, end)
        half, middle = 0.5 * np.diff(edges), 0.5 * (edges[1:] + edges[:-1])
        where = np.append(self.place(self.gauss if places is None else places, spike, end), [0.0, edges[-1]])
        size = len(half) * DEGREE + 1
        log, slope, area = np.zeros((len(where), size)), np.zeros((size - 1, size)), np.zeros(size)
        for j, (r, c) in enumerate(zip(half, middle)):
            cols = slice(j * DEGREE, (j + 1) * DEGREE + 1)
            moments = log_moments((where - c) / r)
            moments[:, 0] += 2 * math.log(r)
            log[:, cols] += r * moments @ _TO_MODES
            slope[j * DEGREE:(j + 1) * DEGREE, cols] = _SLOPE / r
            area[cols] += 2 * r * _TO_MODES[0]
        return spike + where, log[:, 1:-1], slope[:, 1:-1], area[1:-1]

    def equations(self, y, found, jacobian=False):
        """(residual, smallest film) and the Jacobian. The last equation prescribes the height ``peak``, or alpha in full if that is None."""
        v, h0, share = y[:-4], y[-4], y[-1]
        x, log, slope, area = found
        film = h0 + x**2 / 2 - log @ v / PI
        h, hs, he = film[:-2], film[-2], film[-1]
        p, dp = self.value @ v, slope @ v
        (fluid, thick), (rho, drho), (rs, drs) = self.fluidity(p, share), self.rho(p), self.rho(v[self.top])
        c = rho * h**3 * fluid / self.lam
        last = share - 1.0 if self.peak is None else v[self.top] - self.peak
        F = np.concatenate([c * dp - (rho * h - he), [area @ v - PI / 2, rs * hs - he, last]])
        if not jacobian:
            return F, film.min()
        n, g, dh = len(v), len(h), -log / PI
        by_p, by_h = c * dp * (drho / rho - thick) - drho * h, 3 * c * dp / h - rho
        J = np.zeros((len(y), len(y)))
        J[:g, :n] = c[:, None] * slope + by_p[:, None] * self.value + by_h[:, None] * dh[:-2] + dh[-1]
        J[:g, n] = by_h + 1
        J[g, :n] = area
        J[g + 1, :n], J[g + 1, n] = rs * dh[-2] - dh[-1], rs - 1
        J[g + 1, self.top] += drs * hs
        for i in (n + 1, n + 2, n + 3):
            up, down = y.copy(), y.copy()
            up[i] += 1e-6
            down[i] -= 1e-6
            moved = [found, found] if i == n + 3 else [self.integrals(*z[-3:-1]) for z in (up, down)]
            J[:, i] = (self.equations(up, moved[0])[0] - self.equations(down, moved[1])[0]) / 2e-6
        if self.peak is not None:
            J[g + 2, self.top] = 1
        return F, film.min(), J

    def newton(self, y):
        for _ in range(40):
            F, _, J = self.equations(y, self.integrals(*y[-3:-1]), True)
            if not np.all(np.isfinite(J)):
                return None
            if np.max(np.abs(F)) < 1e-10:
                return y
            scale = 1 / np.max(np.abs(J), axis=1)
            step, share = np.linalg.solve(J * scale[:, None], -F * scale), 1.0
            while share > 1e-4:
                z = y + share * step
                if self.inlet < z[-3] < z[-2]:
                    G, film = self.equations(z, self.integrals(*z[-3:-1]))
                    if film > 0 and np.linalg.norm(G * scale) < (1 - 0.1 * share) * np.linalg.norm(F * scale):
                        break
                share /= 2
            else:
                return y if np.max(np.abs(F)) < 1e-8 else None
            y = z
        return None

    def modes(self, y):
        full = np.concatenate([[0.0], y[:-4], [0.0]])
        return np.array([_TO_MODES @ full[j * DEGREE:(j + 1) * DEGREE + 1] for j in range(len(self.edges) - 1)])

    def settle(self, y):
        """Newton's method on panels split until the last two Legendre coefficients are small on every one; None if it stops."""
        for _ in range(30):
            y = self.newton(y)
            if y is None:
                return None
            modes, old = self.modes(y), self.edges
            split = np.abs(modes[:, -1]) + np.abs(modes[:, -2]) > self.tolerance
            if not np.any(split):
                return y
            self.panels(np.sort(np.concatenate([old, 0.5 * (old[1:] + old[:-1])[split]])))
            x = self.nodes[1:-1]
            j = np.clip(np.searchsorted(old, x, side="right") - 1, 0, len(old) - 2)
            t = (x - 0.5 * (old[j] + old[j + 1])) / (0.5 * (old[j + 1] - old[j]))
            y = np.append(np.einsum("in,in->i", legendre.legvander(t, DEGREE), modes[j]), y[-4:])
        return None

    def climb(self, share, highest=3.0, trace=None):
        """Raises the spike from its height at that share of alpha until alpha is reached in full: (solution, True). If the spike passes
        ``highest`` (in p_h) before that: (the last solution, False). ``trace`` receives (height, share of alpha) of every step."""
        y, step = self.start(share), 0.02
        if y is None:
            raise RuntimeError("the start with a spike did not converge")
        while True:
            kept, panels, peak = y, self.edges, self.peak
            if trace is not None:
                trace.append((peak, float(y[-1])))
            if peak > highest:
                return y, False
            if y[-1] > 0.98:
                self.peak = None
                y = self.settle(y)
                if y is not None:
                    return y, True
            else:
                self.peak = peak + step
                y = self.settle(y)
            if y is None:
                self.panels(panels)
                y, self.peak, step = kept, peak, step / 2
                if step < 1e-4:
                    raise RuntimeError(f"stopped at a spike of {peak:.3f} and {kept[-1]:.4f} of alpha")
                y[-1] = min(y[-1], 0.98)
            else:
                step = min(1.5 * step, 0.3)

    def report(self, y):
        fine = np.linspace(-1, 1, 21)[:-1]
        half, middle = 0.5 * np.diff(self.edges), 0.5 * (self.edges[1:] + self.edges[:-1])
        x, log, _, _ = self.integrals(*y[-3:-1], (middle[:, None] + half[:, None] * fine).ravel())
        film = y[-4] + x**2 / 2 - log @ y[:-4] / PI
        order = np.argsort(x)
        p = np.concatenate([(self.modes(y) @ legendre.legvander(fine, DEGREE).T).ravel(), [y[self.top], 0.0]])
        return {"smallest": film_moes(film.min(), self.m), "central": film_moes(np.interp(0.0, x[order], film[order]), self.m),
                "outlet": float(y[-2]), "largest": float(p.max()), "spike": (float(y[-3]), float(y[self.top])), "lowest": float(p.min()),
                "panels": len(self.edges) - 1, "x": x[order], "p": p[order], "h": film[order]}
