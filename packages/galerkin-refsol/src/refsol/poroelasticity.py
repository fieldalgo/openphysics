# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form quasi-static Biot consolidation: Terzaghi's column and Mandel's problem (plane strain).

Signs: tension positive; the pore pressure p is positive in compression of the fluid. The total stress is
sigma = C eps(u) - alpha p I with the drained isotropic C (``youngs_modulus`` E, ``poisson_ratio`` nu); the fluid
content is zeta = alpha div u + S p (S the ``storage_coefficient``, 1/M); the Darcy flux is q = -(kappa/mu) grad p
(``permeability`` kappa, ``dynamic_viscosity`` mu); d zeta/dt + div q = 0. G = E/(2(1+nu)),
lambda = E nu/((1+nu)(1-2nu)), K = lambda + 2G/3 (drained bulk modulus), K_v = lambda + 2G (constrained modulus).
The load is a step at t = 0; at t = 0 the undrained response is returned.

terzaghi_consolidation   column 0 <= y <= H = ``length``, base y = 0 fixed and impermeable, lateral rollers,
                         top y = H drained under the ``traction`` (0, -sigma_0), sigma_0 > 0 a compression.
                         With D = S K_v + alpha^2: p_0 = alpha sigma_0/D (undrained), c_v = (kappa/mu) K_v/D,
                         xi = H - y, m_k = (2k+1) pi/2:
                         p = sum_k (2 p_0/m_k) sin(m_k xi/H) exp(-m_k^2 c_v t/H^2),
                         u_y = (-sigma_0 y + alpha sum_k (2 p_0 H/m_k^2) cos(m_k xi/H) exp(...))/K_v, u_x = 0;
                         the settlement of the top is -u_y(H): sigma_0 H S/D (undrained) to sigma_0 H/K_v (drained).
mandel                   quarter [0, a] x [0, b] (``length`` = (a, b)) of the specimen |x| <= a, |y| <= b between
                         rigid frictionless plates; ``force_per_depth`` (0, -F) is the plate force on the quarter
                         (2F on the whole plate); x = a drained and traction-free; symmetry on x = 0 and y = 0.
                         With B = alpha/(S K + alpha^2) (Skempton), nu_u the undrained Poisson's ratio
                         (K_u = K + alpha^2/S), c = 2 (kappa/mu) B^2 G (1-nu)(1+nu_u)^2/(9 (1-nu_u)(nu_u-nu)) and
                         alpha_n the positive roots of tan(alpha_n) = (1-nu)/(nu_u-nu) alpha_n,
                         e_n = exp(-alpha_n^2 c t/a^2), d_n = alpha_n - sin(alpha_n) cos(alpha_n):
                         p = (2 F B (1+nu_u)/(3a)) sum_n (sin(alpha_n)/d_n)(cos(alpha_n x/a) - cos(alpha_n)) e_n,
                         u_x = [F nu/(2Ga) - F nu_u/(Ga) sum_n sin cos/d_n e_n] x
                               + (F/G) sum_n (cos(alpha_n)/d_n) sin(alpha_n x/a) e_n,
                         u_y = [-F (1-nu)/(2Ga) + F (1-nu_u)/(Ga) sum_n sin cos/d_n e_n] y.
                         Abousleiman, Cheng, Cui, Detournay and Roegiers, Geotechnique 46 (1996) 187-195; Cheng and
                         Detournay, Int. J. Numer. Anal. Methods Geomech. 12 (1988) 551-572.

The series are summed until the next term is below 1e-16 of the first at that time (at most 200,000 terms or
roots); a dimensionless time c t/H^2 (or c t/a^2) below 1e-9 that is not 0 is refused. All quantities SI,
keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["TerzaghiConsolidation", "MandelConsolidation", "terzaghi_consolidation", "mandel"]

_MAX_TERMS = 200_000
_MIN_DIMENSIONLESS_TIME = 1e-9


@dataclass
class TerzaghiConsolidation:
    pore_pressure: np.ndarray               # (N,) Pa
    displacement: np.ndarray                # (N, 2) m
    settlement: float                       # m, downward displacement of the top
    initial_pore_pressure: float            # Pa, the undrained p_0
    consolidation_coefficient: float        # m^2/s, c_v
    terms: int                              # series terms summed


@dataclass
class MandelConsolidation:
    pore_pressure: np.ndarray               # (N,) Pa
    displacement: np.ndarray                # (N, 2) m
    initial_pore_pressure: float            # Pa, the undrained uniform pressure F B (1 + nu_u)/(3a)
    consolidation_coefficient: float        # m^2/s, c
    skempton_coefficient: float             # 1, B
    undrained_poisson_ratio: float          # 1, nu_u
    roots: np.ndarray                       # (n,) the alpha_n summed


def _real(value, name, *, low=None, low_open=False, high=None):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    v = float(a)
    if low is not None and (v <= low if low_open else v < low):
        raise ValueError(f"{name} must be {'>' if low_open else '>='} {low}")
    if high is not None and v > high:
        raise ValueError(f"{name} must be <= {high}")
    return v


def _points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be an (N, 2) array of finite coordinates")
    return p.astype(float)


def _material(youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient, permeability, dynamic_viscosity):
    E = _real(youngs_modulus, "youngs_modulus", low=0.0, low_open=True)
    nu = _real(poisson_ratio, "poisson_ratio", low=-1.0, low_open=True)
    if not nu < 0.5:
        raise ValueError("poisson_ratio must be < 0.5")
    alpha = _real(biot_coefficient, "biot_coefficient", low=0.0, high=1.0)
    S = _real(storage_coefficient, "storage_coefficient", low=0.0)
    kappa = _real(permeability, "permeability", low=0.0, low_open=True)
    mu = _real(dynamic_viscosity, "dynamic_viscosity", low=0.0, low_open=True)
    if alpha == 0.0 and S == 0.0:
        raise ValueError("biot_coefficient and storage_coefficient cannot both be 0")
    G = E / (2 * (1 + nu))
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    return dict(nu=nu, alpha=alpha, S=S, mobility=kappa / mu, G=G, lam=lam, K=lam + 2 * G / 3, Kv=lam + 2 * G)


def _time(time, scale):
    t = _real(time, "time", low=0.0)
    if 0.0 < t * scale < _MIN_DIMENSIONLESS_TIME:
        raise ValueError(f"time is too small for the series (dimensionless time {t * scale:.3g} < "
                         f"{_MIN_DIMENSIONLESS_TIME:g}); use time = 0 for the undrained response")
    return t


def _count(first_root_rate, spacing, tau):
    """Terms until exp(-(r_n^2 - r_0^2) tau) < 1e-16 with r_n ~ r_0 + n spacing."""
    if tau == 0.0:
        return 0
    reach = math.sqrt(first_root_rate**2 + 37.0 / tau)
    return min(_MAX_TERMS, int(math.ceil((reach - first_root_rate) / spacing)) + 2)


def terzaghi_consolidation(points, *, time, length, traction, youngs_modulus, poisson_ratio, biot_coefficient,
                           storage_coefficient, permeability, dynamic_viscosity) -> TerzaghiConsolidation:
    """Terzaghi's column of height ``length`` under the top ``traction`` (0, -sigma_0) applied at t = 0; points
    (x, y) with 0 <= y <= length."""
    refuse_text(points=points, time=time, length=length, traction=traction, youngs_modulus=youngs_modulus,
                poisson_ratio=poisson_ratio, biot_coefficient=biot_coefficient,
                storage_coefficient=storage_coefficient, permeability=permeability,
                dynamic_viscosity=dynamic_viscosity)
    m = _material(youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient, permeability,
                  dynamic_viscosity)
    H = _real(length, "length", low=0.0, low_open=True)
    tx, ty = (_real(v, "traction") for v in pair(traction, "traction"))
    if tx != 0.0 or not ty < 0.0:
        raise ValueError("traction must be (0, -sigma_0) with sigma_0 > 0 (a compressive normal load)")
    sigma0 = -ty
    p = _points(points)
    y = p[:, 1]
    if np.any(y < -1e-12 * H) or np.any(y > H * (1 + 1e-12)):
        raise ValueError("points must lie in 0 <= y <= length")
    D = m["S"] * m["Kv"] + m["alpha"] ** 2
    p0 = m["alpha"] * sigma0 / D
    cv = m["mobility"] * m["Kv"] / D
    t = _time(time, cv / H**2)
    xi = np.clip(H - y, 0.0, H) / H
    if t == 0.0:
        pressure = np.where(xi > 0.0, p0, 0.0)
        integral = p0 * y                           # int_0^y p dy' with p = p0 below the top
        n = 0
    else:
        n = _count(math.pi / 2, math.pi, cv * t / H**2)
        pressure = np.zeros_like(y)
        integral = np.zeros_like(y)
        for start in range(0, n, 4096):
            mk = (2 * np.arange(start, min(n, start + 4096)) + 1) * math.pi / 2
            decay = np.exp(-mk**2 * cv * t / H**2)
            pressure += np.sum((2 * p0 / mk * decay)[:, None] * np.sin(np.outer(mk, xi)), axis=0)
            integral += np.sum((2 * p0 * H / mk**2 * decay)[:, None] * np.cos(np.outer(mk, xi)), axis=0)
    uy = (-sigma0 * y + m["alpha"] * integral) / m["Kv"]
    if t == 0.0:
        top = sigma0 * H * m["S"] / D
    else:
        mk = (2 * np.arange(n) + 1) * math.pi / 2
        top = (sigma0 * H - m["alpha"] * np.sum(2 * p0 * H / mk**2 * np.exp(-mk**2 * cv * t / H**2))) / m["Kv"]
    return TerzaghiConsolidation(pore_pressure=pressure, displacement=np.column_stack([np.zeros_like(y), uy]),
                                 settlement=float(top), initial_pore_pressure=float(p0),
                                 consolidation_coefficient=float(cv), terms=int(n))


def _mandel_roots(ratio, count):
    """The first ``count`` positive roots of tan(a) = ratio * a (ratio > 1): one in each (j pi, j pi + pi/2)."""
    j = np.arange(count, dtype=float)
    lo, hi = j * math.pi, j * math.pi + math.pi / 2
    sign = np.where(j % 2 == 0, 1.0, -1.0)                       # g = sign (sin a - ratio a cos a) rises across
    a = np.clip(hi - 1.0 / (ratio * hi), lo + 1e-12, hi - 1e-12)  # near the pole for large j
    for _ in range(200):                                         # Newton, bisection-safeguarded on g
        g = sign * (np.sin(a) - ratio * a * np.cos(a))
        dg = sign * ((1 - ratio) * np.cos(a) + ratio * a * np.sin(a))
        new = a - g / dg
        bad = (new <= lo) | (new >= hi) | ~np.isfinite(new)
        new = np.where(bad, 0.5 * (a + np.where(g > 0, lo, hi)), new)
        if np.all(np.abs(new - a) <= 1e-15 * np.maximum(1.0, np.abs(a))):
            a = new
            break
        a = new
    return a


def mandel(points, *, time, length, force_per_depth, youngs_modulus, poisson_ratio, biot_coefficient,
           storage_coefficient, permeability, dynamic_viscosity) -> MandelConsolidation:
    """Mandel's problem on the quarter [0, a] x [0, b] (``length`` = (a, b)) with the plate ``force_per_depth``
    (0, -F) on the quarter applied at t = 0; points (x, y) in the quarter."""
    refuse_text(points=points, time=time, length=length, force_per_depth=force_per_depth,
                youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, biot_coefficient=biot_coefficient,
                storage_coefficient=storage_coefficient, permeability=permeability,
                dynamic_viscosity=dynamic_viscosity)
    m = _material(youngs_modulus, poisson_ratio, biot_coefficient, storage_coefficient, permeability,
                  dynamic_viscosity)
    if m["alpha"] == 0.0:
        raise ValueError("Mandel's problem needs biot_coefficient > 0")
    a, b = (_real(v, "length", low=0.0, low_open=True) for v in pair(length, "length"))
    fx, fy = (_real(v, "force_per_depth") for v in pair(force_per_depth, "force_per_depth"))
    if fx != 0.0 or not fy < 0.0:
        raise ValueError("force_per_depth must be (0, -F) with F > 0 (a compressive plate force)")
    F = -fy
    p = _points(points)
    x, y = p[:, 0], p[:, 1]
    if np.any(x < -1e-12 * a) or np.any(x > a * (1 + 1e-12)) or np.any(y < -1e-12 * b) or np.any(y > b * (1 + 1e-12)):
        raise ValueError("points must lie in the quarter [0, a] x [0, b]")
    G, nu, alpha, S, K = m["G"], m["nu"], m["alpha"], m["S"], m["K"]
    B = alpha / (S * K + alpha**2)
    nu_u = (3 * (S * K + alpha**2) - 2 * G * S) / (2 * (3 * (S * K + alpha**2) + G * S))
    c = 2 * m["mobility"] * B**2 * G * (1 - nu) * (1 + nu_u) ** 2 / (9 * (1 - nu_u) * (nu_u - nu))
    p0 = F * B * (1 + nu_u) / (3 * a)
    t = _time(time, c / a**2)
    if t == 0.0:
        return MandelConsolidation(pore_pressure=np.where(x < a * (1 - 1e-15), p0, 0.0),
                                   displacement=np.column_stack([F * nu_u / (2 * G * a) * x,
                                                                 -F * (1 - nu_u) / (2 * G * a) * y]),
                                   initial_pore_pressure=float(p0), consolidation_coefficient=float(c),
                                   skempton_coefficient=float(B), undrained_poisson_ratio=float(nu_u),
                                   roots=np.zeros(0))
    ratio = (1 - nu) / (nu_u - nu)
    n = _count(0.0, math.pi, c * t / a**2)
    roots = _mandel_roots(ratio, n)
    sa, ca = np.sin(roots), np.cos(roots)
    d = roots - sa * ca
    e = np.exp(-roots**2 * c * t / a**2)
    pressure = np.zeros_like(x)
    wave = np.zeros_like(x)
    for start in range(0, n, 4096):
        s = slice(start, min(n, start + 4096))
        pressure += np.sum((sa[s] / d[s] * e[s])[:, None] * (np.cos(np.outer(roots[s], x) / a) - ca[s][:, None]),
                           axis=0)
        wave += np.sum((ca[s] / d[s] * e[s])[:, None] * np.sin(np.outer(roots[s], x) / a), axis=0)
    pressure *= 2 * F * B * (1 + nu_u) / (3 * a)
    sum_sc = float(np.sum(sa * ca / d * e))
    ux = (F * nu / (2 * G * a) - F * nu_u / (G * a) * sum_sc) * x + F / G * wave
    uy = (-F * (1 - nu) / (2 * G * a) + F * (1 - nu_u) / (G * a) * sum_sc) * y
    return MandelConsolidation(pore_pressure=pressure, displacement=np.column_stack([ux, uy]),
                               initial_pore_pressure=float(p0), consolidation_coefficient=float(c),
                               skempton_coefficient=float(B), undrained_poisson_ratio=float(nu_u), roots=roots)
