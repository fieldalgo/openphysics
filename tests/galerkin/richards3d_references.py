# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent 3D references for a Richards-equation engine (variably saturated flow), written without it.

SI units (m, s); ``z`` points up and gravity acts along ``-z``; ``h`` is the pressure head (m). NumPy only;
nothing here imports an engine. Their own checks (gate REF of the 3D registration) are in
``test_richards3d_references.py``. The mathematics is that of the registration's probes (``tracy3d.py``,
``philip_point_source.py`` of the study ``openphysics-galerkin-richards3d``), derived there and not copied from
the papers, which were not read.

- A Tracy (2006)-type specified-head Gardner box ``[0, a] x [0, b] x [0, L]``: with ``hbar = e^(alpha h) -
  e^(alpha h_r)`` and ``c = alpha (theta_s - theta_r)/Ks`` the equation is ``c hbar_t = lap hbar + alpha hbar_z``;
  ``h = h_r`` at the bottom and initially, no flow on the sides, and on the top ``hbar = h0 f(x, y)`` with
  ``f = (1 - cos X)(1 - cos Y)/4`` (or the x-only ``(1 - cos X)/2``, the 2D suite's case). Each cosine mode
  ``cos(mu x) cos(nu y)`` (``kappa^2 = mu^2 + nu^2``) has the steady part
  ``e^(alpha (L - z)/2) sinh(beta z)/sinh(beta L)``, ``beta = sqrt(alpha^2/4 + kappa^2)``, and the transient series
  ``(2/(L c)) e^(alpha (L - z)/2) sum_k (-1)^k l_k sin(l_k z) e^(-g_k t)/g_k``,
  ``g_k = (l_k^2 + alpha^2/4 + kappa^2)/c``: every mode's decay rate holds the full transverse ``kappa^2``.
- Philip's (1968) steady point source in a Gardner soil, written with z up: ``Phi = K/alpha``,
  ``q = -grad Phi - alpha Phi e_z`` and ``Phi = Q/(4 pi r) exp(-(alpha/2)(r + z - z_s))``.
- The trapezoid-weighted nodal RMS of a structured box grid, the 3D Kirchhoff discharge identity of a dam, and the
  steady P1 residual on tetrahedra (an own assembly, for the seepage complementarity).
"""
from dataclasses import dataclass
import math

import numpy as np

#: (weight, cos X, cos Y) of f = (1 - cos X)(1 - cos Y)/4, and of the x-only datum (1 - cos X)/2
MODES_3D = ((0.25, 0, 0), (-0.25, 1, 0), (-0.25, 0, 1), (0.25, 1, 1))
MODES_X = ((0.5, 0, 0), (-0.5, 1, 0))


@dataclass(frozen=True)
class Tracy3D:
    """The registered Tracy-type 3D case (literature.md 1.1 of the study): parameters of the 2D suite."""

    alpha: float = 0.5
    reference_head: float = -2.0
    width: float = 10.0            # a, m (x)
    depth: float = 10.0            # b, m (y)
    height: float = 10.0           # L, m (z)
    saturated_water_content: float = 0.45
    residual_water_content: float = 0.15
    saturated_conductivity: float = 1.0e-5
    modes: tuple = MODES_3D

    @property
    def h0(self):
        return 1.0 - math.exp(self.alpha * self.reference_head)

    @property
    def c(self):
        return self.alpha * (self.saturated_water_content - self.residual_water_content) / self.saturated_conductivity

    @property
    def slowest_decay_time(self):
        """tau = c/((pi/L)^2 + alpha^2/4), s."""
        return self.c / ((math.pi / self.height) ** 2 + self.alpha ** 2 / 4)

    def kappa2(self, px, py):
        return px * (2 * math.pi / self.width) ** 2 + py * (2 * math.pi / self.depth) ** 2

    def datum(self, x, y):
        """f(x, y) of the top."""
        out = 0.0
        for w, px, py in self.modes:
            out = out + w * self._transverse(x, y, px, py)
        return out

    def _transverse(self, x, y, px, py):
        x, y = np.asarray(x, float), np.asarray(y, float)
        return ((np.cos(2 * math.pi * x / self.width) if px else 1.0)
                * (np.cos(2 * math.pi * y / self.depth) if py else 1.0))

    def top_head(self, x, y):
        return np.log(math.exp(self.alpha * self.reference_head) + self.h0 * self.datum(x, y)) / self.alpha

    def hbar(self, x, y, z, t=None, terms=400):
        al, L, c = self.alpha, self.height, self.c
        x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
        out = np.zeros(x.shape)
        k = np.arange(1, terms + 1)
        lam = k * math.pi / L
        sines = None if t is None else np.sin(np.multiply.outer(z, lam))
        for w, px, py in self.modes:
            kap = self.kappa2(px, py)
            beta = math.sqrt(al ** 2 / 4 + kap)
            g = np.exp(al * (L - z) / 2) * np.sinh(beta * z) / math.sinh(beta * L)
            if t is not None:
                gam = (lam ** 2 + al ** 2 / 4 + kap) / c
                g = g + (2 / (L * c)) * np.exp(al * (L - z) / 2) * (sines @ ((-1.0) ** k * lam * np.exp(-gam * t) / gam))
            out += w * self.h0 * self._transverse(x, y, px, py) * g
        return out

    def pressure_head(self, x, y, z, t=None, terms=400):
        return np.log(math.exp(self.alpha * self.reference_head) + self.hbar(x, y, z, t, terms)) / self.alpha

    def steady_top_inflow(self):
        """The steady inflow through the top (m^3/s; per metre of y for the x-only datum): only the constant mode
        carries net flow, a b Ks [w h0 (coth(alpha L/2) - 1)/2 + w h0 + e^(alpha h_r)]."""
        w = self.modes[0][0]
        area = self.width * (self.depth if self.modes == MODES_3D else 1.0)
        al, L = self.alpha, self.height
        return area * self.saturated_conductivity * (w * self.h0 * (1 / math.tanh(al * L / 2) - 1) / 2 + w * self.h0
                                                     + math.exp(al * self.reference_head))

    def residual(self, x, y, z, t=None, d=1e-2):
        """Relative residual of c hbar_t - lap hbar - alpha hbar_z by central differences (steps d and d/2 m, time
        step 1e-2 d t), Richardson-extrapolated, over the largest sum of the three terms' magnitudes."""
        def parts(d):
            def u(dx=0.0, dy=0.0, dz=0.0, dt=0.0):
                return self.hbar(x + dx, y + dy, z + dz, None if t is None else t + dt)
            u0 = u()
            lap = ((u(dx=d) - 2 * u0 + u(dx=-d)) + (u(dy=d) - 2 * u0 + u(dy=-d)) + (u(dz=d) - 2 * u0 + u(dz=-d))) / d ** 2
            uz = (u(dz=d) - u(dz=-d)) / (2 * d)
            ut = 0.0 if t is None else (u(dt=1e-2 * d * t) - u(dt=-1e-2 * d * t)) / (2e-2 * d * t)
            return self.c * ut - lap - self.alpha * uz, np.abs(self.c * ut) + np.abs(lap) + np.abs(self.alpha * uz)
        r1, _ = parts(d)
        r2, s2 = parts(d / 2)
        return float(np.max(np.abs((4 * r2 - r1) / 3)) / np.max(s2))


def tracy_case(modes=MODES_3D):
    """The registered case: a = b = L = 10 m, alpha 0.5 1/m, h_r = -2 m, theta 0.15-0.45, Ks 1e-5 m/s."""
    return Tracy3D(modes=modes)


@dataclass(frozen=True)
class PhilipPointSource:
    """Philip's (1968) steady point source in a Gardner soil, z up (the registration's PH case by default)."""

    alpha: float = 2.0
    saturated_conductivity: float = 1.0e-5
    source: tuple = (0.5, 0.5, 1.5)
    strength: float = 0.5 * 1.0e-5 * 4 * math.pi * 0.5 / 2.0        # Q (m^3/s): K/Ks = 0.5 at the top centre

    def potential(self, x, y, z):
        """Phi = Q/(4 pi r) exp(-(alpha/2)(r + z - z_s)) (m^2/s)."""
        dx, dy, dz = (np.asarray(x, float) - self.source[0], np.asarray(y, float) - self.source[1],
                      np.asarray(z, float) - self.source[2])
        r = np.sqrt(dx * dx + dy * dy + dz * dz)
        return self.strength / (4 * math.pi * r) * np.exp(-0.5 * self.alpha * (r + dz))

    def pressure_head(self, x, y, z):
        return np.log(self.alpha * self.potential(x, y, z) / self.saturated_conductivity) / self.alpha

    def flux(self, x, y, z):
        """q = -grad Phi - alpha Phi e_z, exact: grad Phi = Phi (-d/r^2 - (alpha/2)(d/r + e_z)), d = x - x_s."""
        p = self.potential(x, y, z)
        d = [np.asarray(v, float) - s for v, s in zip((x, y, z), self.source)]
        r = np.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
        g = [p * (-di / r ** 2 - 0.5 * self.alpha * di / r) for di in d]
        g[2] = g[2] - 0.5 * self.alpha * p
        return -g[0], -g[1], -g[2] - self.alpha * p

    def inward_flux(self, points, outward_normals):
        """-q . n at boundary points (Q, 3) with outward unit normals (Q, 3): the inward volumetric flux (m/s)."""
        q = self.flux(points[:, 0], points[:, 1], points[:, 2])
        return -(q[0] * outward_normals[:, 0] + q[1] * outward_normals[:, 1] + q[2] * outward_normals[:, 2])

    def residual(self, x, y, z, d=1e-3):
        """Relative residual of -lap Phi - alpha Phi_z (Richardson central differences, steps 2d and d)."""
        def parts(d):
            u = self.potential
            u0 = u(x, y, z)
            lap = ((u(x + d, y, z) - 2 * u0 + u(x - d, y, z)) + (u(x, y + d, z) - 2 * u0 + u(x, y - d, z))
                   + (u(x, y, z + d) - 2 * u0 + u(x, y, z - d))) / d ** 2
            uz = (u(x, y, z + d) - u(x, y, z - d)) / (2 * d)
            return lap + self.alpha * uz, np.abs(lap) + np.abs(self.alpha * uz)
        r1, _ = parts(2 * d)
        r2, s2 = parts(d)
        return float(np.max(np.abs((4 * r2 - r1) / 3)) / np.max(s2))

    def top_inflow(self, n=64):
        """The inflow through the top z = 1 of the unit cube by n x n Gauss-Legendre (m^3/s)."""
        p, w = np.polynomial.legendre.leggauss(n)
        p, w = 0.5 * (p + 1), 0.5 * w
        S, T = np.meshgrid(p, p, indexing="ij")
        return float(np.sum(np.outer(w, w) * -self.flux(S, T, np.ones_like(S))[2]))


# ------------------------------------------------------------------------------------------------ grid measures
def grid_index(nodes, shape, lengths, origin=(0.0, 0.0, 0.0)):
    """(N, 3) integer grid indices of nodes on a structured box grid of ``shape`` = (nx, ny, nz) cells."""
    h = np.asarray(lengths, float) / np.asarray(shape, float)
    return np.rint((np.asarray(nodes, float) - np.asarray(origin, float)) / h).astype(int)


def grid_l2(nodes, error, shape, lengths):
    """Trapezoid-weighted nodal RMS on a structured box grid: the product of 1D trapezoid weights (the 2D suite's
    grid_l2 in one more direction)."""
    idx = grid_index(nodes, shape, lengths)
    w = np.ones(len(idx))
    for axis, n in enumerate(shape):
        w = w * np.where((idx[:, axis] == 0) | (idx[:, axis] == n), 0.5, 1.0)
    return float(math.sqrt(np.sum(w / w.sum() * np.asarray(error, float) ** 2)))


def gardner_kirchhoff(h, alpha, ks):
    """Phi(h) = (Ks/alpha) e^(alpha h) for h < 0, Ks/alpha + Ks h for h >= 0 (m^2/s)."""
    h = np.asarray(h, float)
    return np.where(h < 0, ks / alpha * np.exp(alpha * np.minimum(h, 0.0)), ks / alpha + ks * h)


def kirchhoff_discharge_3d(nodes, h, shape, lengths, alpha, ks):
    """(1/L)[int int Phi(h(0, y, z)) dy dz - int int Phi(h(L, y, z)) dy dz] (m^3/s), the 2D trapezoid rule over
    the face nodes of a structured box grid (literature.md 1.5 of the study)."""
    idx = grid_index(nodes, shape, lengths)
    nx, ny, nz = shape
    hy, hz = lengths[1] / ny, lengths[2] / nz
    out = []
    for i in (0, nx):
        face = idx[:, 0] == i
        w = np.where((idx[face, 1] == 0) | (idx[face, 1] == ny), 0.5, 1.0) * \
            np.where((idx[face, 2] == 0) | (idx[face, 2] == nz), 0.5, 1.0) * hy * hz
        out.append(float(np.sum(w * gardner_kirchhoff(np.asarray(h)[face], alpha, ks))))
    return (out[0] - out[1]) / lengths[0]


def steady_residual(nodes, tets, h, conductivity, gravity=(0.0, 0.0, -1.0)):
    """sum_T K_T vol_T grad w_i . (grad h - g_hat) on P1 tetrahedra, K_T the mean of the four nodal K given by
    ``conductivity(h)`` (an assembly written here, by cofactors, not the engine's)."""
    nodes, tets, h = np.asarray(nodes, float), np.asarray(tets, int), np.asarray(h, float)
    out = np.zeros(len(nodes))
    k = np.asarray(conductivity(h), float)
    g = np.asarray(gravity, float)
    for tet in tets:
        p = nodes[tet]
        A = np.column_stack([np.ones(4), p])                    # rows (1, x, y, z): lambda_i = (A^-T)[i] . (1, x)
        coeff = np.linalg.inv(A)                                # column i: the coefficients of lambda_i
        grads = coeff[1:, :].T                                  # (4, 3)
        vol = abs(np.linalg.det(A)) / 6.0
        flux = grads.T @ h[tet] - g
        out[tet] += vol * k[tet].mean() * (grads @ flux)
    return out
