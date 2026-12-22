# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Analytic models of the uncertainty checks and their exact values (closed forms, no sampling).

* the linear model Y = sum a_i X_i of five independent inputs, one of each distribution type: exact
  mean, variance and Sobol indices (S_i = S_Ti = a_i^2 Var X_i / V); its quantiles and P(Y > t) from
  the density of Y, the inputs' densities convolved on a fine grid (h = 2e-4, error O(h^2));
* the Ishigami function (a = 7, b = 0.1) on U(-pi, pi)^3;
* the Sobol g-function on U(0, 1)^6 with a = (0, 1, 4.5, 9, 99, 99).
"""
import math

import numpy as np
from scipy import stats
from scipy.signal import fftconvolve


def avx512_loops(*names):
    """Whether NumPy runs its AVX-512 float64 loops for these functions, as on the stored references' machine
    (None: NumPy does not say). Its other loops differ from them in the last digit."""
    try:
        from numpy.lib.introspect import opt_func_info
    except ImportError:
        return None
    current = [loop["current"] for name in names
               for loop in opt_func_info(func_name=f"^{name}$", signature="float64")[name].values()]
    return bool(current) and all(c.startswith(("X86_V4", "AVX512")) for c in current)


WEIGHTS = (1.0, -2.0, 0.5, 1.5, 3.0)
LINEAR_INPUTS = [
    {"name": "x1", "distribution": {"type": "normal", "mean": 1, "std": 0.2}},
    {"name": "x2", "distribution": {"type": "lognormal", "median": 2, "sigma_log": 0.3}},
    {"name": "x3", "distribution": {"type": "uniform", "lower": 0, "upper": 3}},
    {"name": "x4", "distribution": {"type": "triangular", "lower": 0, "mode": 1, "upper": 4}},
    {"name": "x5", "distribution": {"type": "truncated_normal", "mean": 0, "std": 1, "lower": -1, "upper": 2}},
]


def linear(x):
    return {"y": sum(a * x[f"x{i + 1}"] for i, a in enumerate(WEIGHTS))}


def _truncnorm_moments(mu, sigma, lo, hi):
    a, b = (lo - mu) / sigma, (hi - mu) / sigma
    z = stats.norm.cdf(b) - stats.norm.cdf(a)
    pa, pb = stats.norm.pdf(a), stats.norm.pdf(b)
    mean = mu + sigma * (pa - pb) / z
    var = sigma ** 2 * (1 + (a * pa - b * pb) / z - ((pa - pb) / z) ** 2)
    return mean, var


def input_moments():
    """(mean, variance) of each linear-model input, closed form."""
    s = 0.3
    lognormal = (2 * math.exp(s ** 2 / 2), (math.exp(s ** 2) - 1) * math.exp(2 * math.log(2) + s ** 2))
    triangular = (5 / 3, (0 + 1 + 16 - 0 - 0 - 4) / 18)
    return [(1.0, 0.04), lognormal, (1.5, 0.75), triangular, _truncnorm_moments(0, 1, -1, 2)]


def linear_exact():
    m = input_moments()
    mean = sum(a * mi for a, (mi, _) in zip(WEIGHTS, m))
    parts = [a * a * vi for a, (_, vi) in zip(WEIGHTS, m)]
    v = sum(parts)
    return {"mean": mean, "var": v, "std": math.sqrt(v), "S": [p / v for p in parts]}


def _frozen():
    return [stats.norm(1, 0.2), stats.lognorm(s=0.3, scale=2), stats.uniform(0, 3),
            stats.triang(c=0.25, loc=0, scale=4), stats.truncnorm(-1, 2, loc=0, scale=1)]


def linear_distribution(h=2e-4):
    """(grid, cdf) of Y on a uniform grid: the densities of a_i X_i convolved."""
    lo, hi = -40.0, 40.0
    grid = np.arange(lo, hi + h / 2, h)
    density = None
    for a, f in zip(WEIGHTS, _frozen()):
        g = f.pdf(grid / a) / abs(a)                      # density of a X
        g = g / (g.sum() * h)
        density = g if density is None else fftconvolve(density, g, mode="same") * h
    density = density / (density.sum() * h)
    cdf = np.cumsum(density) * h - density * h / 2
    shift = linear_exact()["mean"] - float(np.sum(grid * density) * h)   # the grid's centring error, removed
    return grid + shift, cdf


def linear_quantile(q, dist=None):
    grid, cdf = dist or linear_distribution()
    return float(np.interp(q, cdf, grid))


def linear_exceedance(t, dist=None):
    grid, cdf = dist or linear_distribution()
    return float(1 - np.interp(t, grid, cdf))


ISHIGAMI_A, ISHIGAMI_B = 7.0, 0.1
ISHIGAMI_INPUTS = [{"name": f"x{i}", "distribution": {"type": "uniform", "lower": -math.pi, "upper": math.pi}}
                   for i in (1, 2, 3)]


def ishigami(x):
    return {"y": np.sin(x["x1"]) + ISHIGAMI_A * np.sin(x["x2"]) ** 2 + ISHIGAMI_B * x["x3"] ** 4 * np.sin(x["x1"])}


def ishigami_exact():
    a, b, p = ISHIGAMI_A, ISHIGAMI_B, math.pi
    v1 = 0.5 * (1 + b * p ** 4 / 5) ** 2
    v2 = a ** 2 / 8
    v13 = b ** 2 * p ** 8 * (1 / 18 - 1 / 50)
    v = v1 + v2 + v13
    return {"mean": a / 2, "std": math.sqrt(v), "S": [v1 / v, v2 / v, 0.0], "ST": [(v1 + v13) / v, v2 / v, v13 / v]}


G_A = (0.0, 1.0, 4.5, 9.0, 99.0, 99.0)
G_INPUTS = [{"name": f"x{i + 1}", "distribution": {"type": "uniform", "lower": 0, "upper": 1}} for i in range(6)]


def g_function(x):
    y = 1.0
    for i, a in enumerate(G_A):
        y = y * (np.abs(4 * x[f"x{i + 1}"] - 2) + a) / (1 + a)
    return {"y": y}


def g_exact():
    vi = [1 / (3 * (1 + a) ** 2) for a in G_A]
    prod = math.prod(1 + v for v in vi)
    v = prod - 1
    return {"S": [x / v for x in vi], "ST": [x * prod / (1 + x) / v for x in vi]}
