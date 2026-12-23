# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent look at a solved point contact (gate P13): the film from the pressure and the flow through control volumes, computed from the
returned arrays only. Written apart from galerkin.elastohydrodynamic and importing nothing from it; the oil laws are written out again."""
import math

import numpy as np


def oil(law, mu0, alpha):
    """(viscosity in Pa s, density over that at p = 0) of a pressure in Pa, with Dowson and Higginson's density."""
    def viscosity(p):
        if law == "barus":
            return mu0 * np.exp(alpha * p)
        reference, floor = 1.9608e8, 6.31e-5                                                         # ln(mu0) + 9.67 = ln(mu0/6.31e-5)
        z = alpha * reference / (math.log(mu0) + 9.67)
        assert abs(math.log(floor) + 9.67) < 0.01
        return mu0 * np.exp((math.log(mu0) + 9.67) * ((1 + p / reference) ** z - 1))
    return viscosity, lambda p: 1 + 0.6e-9 * p / (1 + 1.7e-9 * p)


def _summed(weights, p, wanted):
    """sum over nodes of weights[offset] p, at the wanted nodes, one by one."""
    nx, ny = p.shape
    out = np.full(p.shape, np.nan)
    for i, j in np.argwhere(wanted):
        out[i, j] = np.sum(weights[nx - 1 - i:2 * nx - 1 - i, ny - 1 - j:2 * ny - 1 - j] * p)
    return out


def uniform_cells(nx, ny, dx, dy):
    """int dA/r over a cell about the node at every offset, by logarithms (a pressure uniform in the cell)."""
    x, y = np.arange(1 - nx, nx)[:, None] * dx, np.arange(1 - ny, ny)[None, :] * dy
    total = np.zeros((2 * nx - 1, 2 * ny - 1))
    for s in (0.5, -0.5):
        for t in (0.5, -0.5):
            u, v = x + s * dx, y + t * dy
            r = np.hypot(u, v)
            total += 4 * s * t * (u * np.log(v + r) + v * np.log(u + r))
    return total


def bilinear_cells(nx, ny, dx, dy):
    """int (bilinear hat of the node at every offset)/r dA: 4 x 4 Gauss points in each of its four cells, polar coordinates where a cell touches the
    point."""
    g, w = np.polynomial.legendre.leggauss(4)
    g, w = 0.5 * (1 + g), 0.5 * w
    i, j = np.arange(1 - nx, nx)[:, None], np.arange(1 - ny, ny)[None, :]
    total = np.zeros((2 * nx - 1, 2 * ny - 1))
    for si in (1, -1):
        for sj in (1, -1):
            cell = np.zeros_like(total)
            for a, wa in zip(g, w):
                for b, wb in zip(g, w):
                    cell += wa * wb * (1 - a) * (1 - b) * dx * dy / np.hypot((i + si * a) * dx, (j + sj * b) * dy)
            for oi in (0, -si):                                                                    # the point is a corner of the cell
                for oj in (0, -sj):
                    cell[nx - 1 + oi, ny - 1 + oj] = _corner(lambda a, b: (1 - a if oi == 0 else a) * (1 - b if oj == 0 else b), dx, dy)
            total += cell
    return total


def _corner(hat, dx, dy):
    """int hat(x/dx, y/dy)/r over a cell seen from its corner."""
    g, w = np.polynomial.legendre.leggauss(24)
    split, total = math.atan2(dy, dx), 0.0
    for low, high in ((0.0, split), (split, 0.5 * math.pi)):
        for t, wt in zip(low + 0.5 * (high - low) * (1 + g), 0.5 * (high - low) * w):
            far = dx / math.cos(t) if t < split else dy / math.sin(t)
            r = 0.5 * far * (1 + g)
            total += wt * np.sum(0.5 * far * w * hat(r * math.cos(t) / dx, r * math.sin(t) / dy))
    return total


def film_error(r, radii, modulus, cells):
    """Largest difference of the returned gap from h0 + parabola + (2/(pi E')) int p/r dA at the nodes with pressure, in m; h0 by the point of the
    smallest film."""
    x, y, p = r.position_x, r.position_y, r.pressure
    weights = cells(len(x), len(y), x[1] - x[0], y[1] - y[0])
    gap = x[:, None] ** 2 / (2 * radii[0]) + y[None, :] ** 2 / (2 * radii[1]) + 2 / (math.pi * modulus) * _summed(weights, p, p > 0)
    rest = np.where(p > 0, r.gap - gap, np.nan)
    where = np.unravel_index(np.argmin(np.where(p > 0, r.gap, np.inf)), p.shape)
    return float(np.nanmax(np.abs(rest - rest[where])))


def flow_residual(r, viscosity, density, speed, contact):
    """(sum |net flow out of the control volumes| over the flow through x = 0, share of the loaded nodes left out): central differences, outside two
    cells around the outlet and around the crest of a spike, a maximum along x downstream of 0.3 ``contact`` (the half width)."""
    x, y, p = r.position_x, r.position_y, r.pressure
    dx, dy = x[1] - x[0], y[1] - y[0]
    carried, thin = density(p) * r.gap, lambda q: density(q) / (12 * viscosity(q))
    mean = lambda f, axis: 0.5 * (f[1:] + f[:-1]) if axis == 0 else 0.5 * (f[:, 1:] + f[:, :-1])
    along = dy * (speed * mean(carried, 0) - mean(r.gap, 0) ** 3 * thin(mean(p, 0)) * np.diff(p, axis=0) / dx)
    aside = -dx * mean(r.gap, 1) ** 3 * thin(mean(p, 1)) * np.diff(p, axis=1) / dy
    net = np.diff(along, axis=0)[:, 1:-1] + np.diff(aside, axis=1)[1:-1]
    loaded = p > 0
    rough = np.zeros(p.shape, dtype=bool)
    rough[:-1] |= loaded[:-1] & ~loaded[1:]                                                        # the outlet
    rough[1:-1] |= (p[1:-1] > p[:-2]) & (p[1:-1] > p[2:]) & (x[1:-1, None] > 0.3 * contact)
    band = rough.copy()
    for a in range(-2, 3):
        for b in range(-2, 3):
            band |= np.roll(rough, (a, b), (0, 1))
    judged = (loaded & ~band)[1:-1, 1:-1]
    through = float(np.sum(along[int(np.argmin(np.abs(x)))]))
    return float(np.sum(np.abs(net[judged]))) / through, float(np.sum(band & loaded) / np.sum(loaded))


def simpson_force(r):
    """The integral of the returned pressure by Simpson's rule (odd numbers of nodes)."""
    def rule(z):
        w = np.full(len(z), 2.0)
        w[1::2], w[0], w[-1] = 4.0, 1.0, 1.0
        return w * (z[1] - z[0]) / 3
    return float(rule(r.position_x) @ r.pressure @ rule(r.position_y))
