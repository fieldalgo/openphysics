# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""References for the thin-film gates: closed forms, 1D quadratures and published tables. Imports no galerkin code.

Journal: x = R theta from the largest gap, H = 1 + eps cos theta, pressure in mu omega (R/C)^2. Registered before the solver.
"""
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ive

PI = math.pi


def slider(n):
    """Load/(mu U B^2/h2^2), friction/(mu U B/h2) and flow/(U h2) of the infinite slider h1/h2 = n."""
    k = n - 1
    load = 6 / k**2 * (math.log(n) - 2 * k / (n + 1))
    return load, 4 * math.log(n) / k - 6 / (n + 1), n / (n + 1)


def step_load(n, b):
    """Load of the infinite step bearing, step n = h1/h2 at the fraction b of the width."""
    return 3 * b * (1 - b) * (n - 1) / ((1 - b) * n**3 + b)


def full_sommerfeld_load(eps):
    return 12 * PI * eps / ((2 + eps**2) * math.sqrt(1 - eps**2))


def _slope(t, q, eps):
    h = 1 + eps * math.cos(t)
    return 6 * (h - 2 * q) / h**3


def swift_stieber(eps):
    """(rupture angle, load, attitude in degrees) of the long journal whose film starts at the largest gap."""
    flow = lambda te: (1 + eps * math.cos(te)) / 2
    end = brentq(lambda te: quad(_slope, 0, te, args=(flow(te), eps), epsabs=1e-12)[0], PI + 1e-6, 2 * PI - 1e-6)
    along = -quad(lambda t: _slope(t, flow(end), eps) * math.sin(t), 0, end, epsabs=1e-12)[0]
    across = quad(lambda t: _slope(t, flow(end), eps) * math.cos(t), 0, end, epsabs=1e-12)[0]
    return end, math.hypot(along, across), math.degrees(math.atan2(across, -along))


def ocvirk(eps):
    """S (L/D)^2 of the short bearing."""
    return (1 - eps**2) ** 2 / (PI * eps * math.sqrt(PI**2 * (1 - eps**2) + 16 * eps**2))


def jfo_journal(eps, supply):
    """Long journal with a groove at the largest gap: rupture and reformation angles, flow, load components."""
    gap = lambda t: 1 + eps * math.cos(t)
    end = brentq(lambda te: supply + quad(_slope, 0, te, args=(gap(te) / 2, eps), epsabs=1e-13)[0], PI + 1e-3, 2 * PI - 1e-3)
    q = gap(end) / 2
    rest = lambda tf: quad(_slope, tf, 2 * PI, args=(q, eps), epsabs=1e-13)[0] - supply
    ts = np.linspace(end + 1e-3, 2 * PI - 1e-9, 400)
    v = np.array([rest(t) for t in ts])
    i = np.flatnonzero(np.sign(v[:-1]) != np.sign(v[1:]))[-1]
    start = brentq(rest, ts[i], ts[i + 1])
    # int p cos = [p sin] - int p' sin; int p sin = -[p cos] + int p' cos, over both pieces of the film
    s = quad(lambda t: _slope(t, q, eps) * math.sin(t), 0, end)[0] + quad(lambda t: _slope(t, q, eps) * math.sin(t), start, 2 * PI)[0]
    c = quad(lambda t: _slope(t, q, eps) * math.cos(t), 0, end)[0] + quad(lambda t: _slope(t, q, eps) * math.cos(t), start, 2 * PI)[0]
    return end, start, q, -s, (supply - supply) + c


def gas_slider(n, number, kn, law):
    """(mass flow K, load/(p_a B), friction/(mu U B/h2)) of the gas slider; psi = p h separates for every slip law of Kn/(p h)."""
    factor = {"none": lambda k: 1.0, "first-order": lambda k: 1 + 6 * k, "veijola": lambda k: 1 + 9.638 * k**1.159}[law]
    wall = (lambda k: 1 + 2 * k) if law == "first-order" else (lambda k: 1.0)
    gap = lambda x: n - (n - 1) * x

    def rate(s, y, flow):                                       # s = 1 - x, from the trailing edge back
        h, psi = gap(1 - s), y[0]
        slope = (-(n - 1) * psi + number * (psi - flow) / (psi * factor(kn / psi))) / h
        dp = (slope * h + (n - 1) * psi) / h**2
        return [-slope, psi / h, 1 / (h * wall(kn / psi)) + 3 * h * dp / number]
    shoot = lambda flow: solve_ivp(rate, (0, 1), [1.0, 0.0, 0.0], args=(flow,), rtol=1e-11, atol=1e-13, method="LSODA").y[:, -1]
    flow = brentq(lambda k: shoot(k)[0] - n, 1.0, n, xtol=1e-13)
    out = shoot(flow)
    return flow, out[1] - 1, out[2]


def blech(sigma, beta, terms=1201):
    """(k h/(p_a A), omega c h/(p_a A)) of a rectangle, sigma = 12 mu omega a^2/(p_a h^2), beta = a/b."""
    m = np.arange(1, terms, 2.0)
    m2, n2 = np.meshgrid(m**2, m**2, indexing="ij")
    d = m2 + beta**2 * n2
    weight = 1 / (m2 * n2 * (d * d + sigma**2 / PI**4))
    return 64 * sigma**2 / PI**8 * weight.sum(), 64 * sigma / PI**6 * (d * weight).sum()


def strip(sigma):
    q = np.sqrt(1j * sigma)
    g = 1 - np.tanh(q / 2) / (q / 2)
    return g.real, g.imag


def disc(sigma):
    q = np.sqrt(1j * sigma)
    g = 1 - 2 * ive(1, q) / (q * ive(0, q))
    return g.real, g.imag


def opening_plates(times, supply=0.02):
    """Parallel plates of width 1, 12 mu = 1, h = 1 + sin^2(pi t)/2, edges at ``supply``, ruptured where p would fall below 0.

    Returns for each time the width of the full film at either edge (0.5: none ruptured) and the pressure at the centre.
    Rupture: p = p' = 0 at the front, so supply = h' l^2/(2 h^3). Reformation: the front moves with the flow into the void,
    whose filling at x is h(when x ruptured)/h(t).
    """
    h = lambda t: 1 + 0.5 * np.sin(PI * t) ** 2
    rate = lambda t: 0.5 * PI * np.sin(2 * PI * t)
    width = lambda t: np.sqrt(2 * supply * h(t) ** 3 / rate(t))
    opened = brentq(lambda t: width(t) - 0.5, 1e-6, 0.2)
    grid = np.linspace(opened, 0.45, 20001)
    turn = grid[np.argmin(width(grid))]
    xs, ts = width(np.linspace(opened, turn, 20001))[::-1], np.linspace(opened, turn, 20001)[::-1]
    broke = lambda x: np.interp(x, xs, ts)

    def front(t, y):
        l = y[0]
        void = h(t) - h(broke(l))
        return [(h(t) ** 3 * supply / l - rate(t) * l / 2) / max(void, 1e-9)]
    closed = lambda t, y: y[0] - 0.5
    closed.terminal = True
    run = solve_ivp(front, (turn + 1e-4, 1.0), [width(turn) * (1 + 1e-6)], events=closed, rtol=1e-8, atol=1e-10, method="LSODA",
                    dense_output=True)
    end = run.t_events[0][0]
    film, centre = [], []
    for t in times:
        if opened < t <= turn:
            film.append(float(width(t))), centre.append(0.0)
        elif turn < t < end:
            film.append(float(run.sol(max(t, turn + 1e-4))[0])), centre.append(0.0)
        else:
            film.append(0.5), centre.append(float(supply - rate(t) / (8 * h(t) ** 3)))
    return np.array(film), np.array(centre), opened, end


#: Lund and Thomsen, "A calculation method and data for the dynamic coefficients of oil-lubricated journal bearings" (year not
#: confirmed), Tables 1a and 1b, two-axial-groove bearing: S, eps, attitude (deg), side flow Q/(pi N D L C/2)
LUND_THOMSEN = {
    0.5: ((6.430, 0.071, 81.89, 0.121), (3.937, 0.114, 77.32, 0.192), (2.634, 0.165, 72.36, 0.271), (2.030, 0.207, 68.75, 0.332),
          (1.656, 0.244, 65.85, 0.383), (0.917, 0.372, 57.45, 0.540), (0.580, 0.477, 51.01, 0.651), (0.378, 0.570, 45.43, 0.737),
          (0.244, 0.655, 40.25, 0.804), (0.194, 0.695, 37.72, 0.833), (0.151, 0.734, 35.20, 0.858), (0.133, 0.753, 33.93, 0.870),
          (0.126, 0.761, 33.42, 0.875), (0.116, 0.772, 32.65, 0.881), (0.086, 0.809, 30.04, 0.902), (0.042, 0.879, 24.41, 0.936)),
    1.0: ((1.470, 0.103, 75.99, 0.135), (0.991, 0.150, 70.58, 0.189), (0.635, 0.224, 63.54, 0.264), (0.358, 0.352, 55.41, 0.369),
          (0.235, 0.460, 49.27, 0.436), (0.159, 0.559, 44.33, 0.484), (0.108, 0.650, 39.72, 0.516), (0.071, 0.734, 35.16, 0.534),
          (0.056, 0.773, 32.82, 0.540), (0.050, 0.793, 31.62, 0.541), (0.044, 0.811, 30.39, 0.543), (0.024, 0.883, 25.02, 0.543)),
}
#: the same tables: (L/D, eps) -> ((Kxx, Kxy, Kyx, Kyy), (Bxx, Bxy, Byx, Byy)), C K/W and C omega B/W
LUND_THOMSEN_DYNAMIC = {
    (0.5, 0.207): ((1.65, 5.67, -2.50, 1.93), (11.18, 2.07, 2.07, 5.33)),
    (0.5, 0.477): ((2.67, 3.70, -0.78, 1.75), (6.96, 1.94, 1.94, 2.40)),
    (0.5, 0.809): ((7.51, 4.42, 0.47, 1.59), (8.03, 1.79, 1.79, 1.03)),
    (1.0, 0.224): ((1.62, 5.33, -1.57, 1.56), (10.80, 1.70, 1.70, 3.41)),
    (1.0, 0.460): ((2.19, 3.57, -0.80, 1.55), (7.36, 1.89, 1.89, 2.19)),
    (1.0, 0.793): ((5.69, 3.75, 0.26, 1.45), (7.60, 1.71, 1.71, 1.06)),
}
