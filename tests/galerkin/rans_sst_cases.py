# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent statements of Menter's k-omega SST model (SSTm, 1994) for the galerkin.rans_sst tests.

Typed from the NASA Turbulence Modeling Resource page of the model in its published variable omega, without
galerkin.rans_sst: ``scalar_terms`` at one point with the math module, and ``manufactured`` with sympy, which gives
the sources that make chosen smooth fields a solution. The sources of the g equation (g = omega^(-1/2)) are derived
from the omega equation by the chain rule and, separately, from the g form.
"""
import math

import numpy as np
import sympy as s

BS, KA, A1 = 0.09, 0.41, 0.31


def scalar_terms(k, w, dk, dw, S, Om, d, nu):
    """The model at one point from k > 0, omega and their gradients; also which side each switch is on."""
    dot = dk[0] * dw[0] + dk[1] * dw[1]
    cd = 2 * 0.856 / w * dot
    t1, t2 = math.sqrt(k) / (BS * w * d), 500 * nu / (d * d * w)
    t3 = 4 * 0.856 * k / (cd * d * d) if cd > 0 else math.inf
    arg1, arg2 = min(max(t1, t2), t3), max(2 * t1, t2)
    f1 = math.tanh(min(arg1, 50.0) ** 4)
    f2 = math.tanh(min(arg2, 50.0) ** 2)
    phi = lambda a, b: f1 * a + (1 - f1) * b                                 # noqa: E731
    ga = [0.075 / BS - 0.5 * KA ** 2 / math.sqrt(BS), 0.0828 / BS - 0.856 * KA ** 2 / math.sqrt(BS)]
    nut = A1 * k / max(A1 * w, Om * f2)
    P = nut * S * S
    limit = 20 * BS * k * w
    sides = {"viscous": t2 > t1, "cross_caps": t3 < max(t1, t2), "cross_positive": cd > 0,
             "shear_limited": Om * f2 > A1 * w, "production_limited": P > limit, "f1_blended": 0.05 < f1 < 0.95}
    return {"eddy_viscosity": nut, "k_production": min(P, limit), "k_destruction": BS * k * w,
            "sigma_k": phi(0.85, 1.0), "sigma_omega": phi(0.5, 0.856), "beta": phi(0.075, 0.0828),
            "gamma": phi(*ga), "f1": f1, "f2": f2, "cross": (1 - f1) * cd,
            "omega_production": phi(*ga) * S * S, "omega_destruction": phi(0.075, 0.0828) * w * w}, sides


x, y = s.symbols("x y", real=True)
_R = s.Rational
_BS, _KA, _A1 = _R(9, 100), _R(41, 100), _R(31, 100)
_SK, _SW, _BE = (_R(85, 100), _R(1)), (_R(1, 2), _R(856, 1000)), (_R(75, 1000), _R(828, 10000))
_GA = [_BE[i] / _BS - _SW[i] * _KA ** 2 / s.sqrt(_BS) for i in (0, 1)]


def manufactured(case):
    """Expressions of a manufactured solution of the steady SSTm equations with rho = 1 on the unit square.

    a: stream function y + 8 y^2 + 0.1 sin(pi x) sin(pi y), F1 between 0.20 and 0.83, nu_t = k/omega.
    b: as a with a smaller omega, nu_t = a1 k/(Omega F2).
    w: a no-slip wall on y = 0 with d = y, k = g = 0 there and g ~ sqrt(beta_1/(6 nu)) y; F1 = F2 = 1.
    Returns the fields, the wall distance, the body force, the k source, the g source derived from the g form
    (``g_source``) and from the omega form (``g_source_from_omega``), and ``switches`` that must keep their sign.
    """
    sin, cos, pi = s.sin, s.cos, s.pi
    if case in ("a", "b"):
        nu, d = _R(1, 100), _R(2, 5) + y / 10
        psi = y + 8 * y ** 2 + sin(pi * x) * sin(pi * y) / 10
        k = 4 + cos(pi * x) * sin(pi * y + _R(3, 10)) / 2
        g = (_R(13, 100) if case == "a" else _R(18, 100)) * (1 + sin(pi * x + _R(1, 5)) * cos(pi * y) / 20)
    elif case == "w":
        nu, d = _R(1, 20), y
        psi = y ** 2 / 2 * _R(9, 10) * (1 + sin(pi * x) * y / 20)
        k = 2 * y ** 2 * (1 + _R(3, 10) * cos(pi * x) * (1 - y / 2))
        g = s.sqrt(_BE[0] / (6 * nu)) * y * (1 + cos(pi * x) * y ** 2 / 20)
    else:
        raise ValueError(f"unknown case {case!r}")
    p = cos(pi * x) * cos(pi * y) / 10
    grad = lambda f: (s.diff(f, x), s.diff(f, y))                            # noqa: E731
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]                             # noqa: E731
    div = lambda a: s.diff(a[0], x) + s.diff(a[1], y)                        # noqa: E731
    u, v, w = s.diff(psi, y), -s.diff(psi, x), g ** -2
    gu, dk, dw, dg = (grad(u), grad(v)), grad(k), grad(w), grad(g)
    vorticity = gu[0][1] - gu[1][0]                                          # positive in every case
    strain2 = 2 * gu[0][0] ** 2 + 2 * gu[1][1] ** 2 + (gu[0][1] + gu[1][0]) ** 2
    cd = 2 * _SW[1] * dot(dk, dw) / w
    t1, t2 = s.sqrt(k) / (_BS * w * d), 500 * nu / (d ** 2 * w)
    f1, f2 = (s.Integer(1), s.Integer(1)) if case == "w" else (s.tanh(t1 ** 4), s.tanh((2 * t1) ** 2))
    nut = _A1 * k / (vorticity * f2) if case == "b" else k / w
    phi = lambda c: f1 * c[0] + (1 - f1) * c[1]                              # noqa: E731
    P, advect = nut * strain2, lambda q: dot((u, v), grad(q))
    stress = [[(nu + nut) * (gu[i][j] + gu[j][i]) for j in (0, 1)] for i in (0, 1)]
    force = [advect((u, v)[i]) - div(stress[i]) + grad(p)[i] for i in (0, 1)]
    k_source = advect(k) - div([(nu + phi(_SK) * nut) * q for q in dk]) - P + _BS * k * w
    D = nu + phi(_SW) * nut
    w_source = advect(w) - div([D * q for q in dw]) - phi(_GA) * strain2 + phi(_BE) * w ** 2 - (1 - f1) * cd
    g_terms = (phi(_BE) / (2 * g) - 3 * D * dot(dg, dg) / g - phi(_GA) * g ** 3 * strain2 / 2
               + 2 * (1 - f1) * _SW[1] * g ** 2 * dot(dk, dg))
    g_source = advect(g) - div([D * q for q in dg]) - g_terms
    # each entry is positive over the whole square when the branch written above is the model's branch
    switches = {"vorticity": vorticity, "production_limit": 20 * _BS * k * w - P,
                "nu_t": (vorticity * f2 - _A1 * w) if case == "b" else (_A1 * w - vorticity * f2)}
    if case == "w":
        switches["no_cross_cap"] = -cd
        switches["f1_saturated"] = t2 - 3                                    # tanh(3^4) = 1 to rounding
    else:
        switches["turbulent_argument"] = t1 - t2
        switches["no_cross_cap"] = 4 * _SW[1] * k / d ** 2 - cd * t1
    return {"nu": nu, "velocity": (u, v), "pressure": p, "k": k, "g": g, "distance": d, "force": force,
            "k_source": k_source, "g_source": g_source, "g_source_from_omega": -g ** 3 / 2 * w_source,
            "switches": switches, "k_gradient": dk, "g_gradient": dg, "strain_rate": s.sqrt(strain2),
            "vorticity": vorticity, "eddy_viscosity": nut, "k_algebraic": P - _BS * k * w, "g_algebraic": g_terms}


def evaluate(expression, X, Y):
    """A sympy expression (or a pair) at arrays X, Y as floats."""
    if isinstance(expression, (tuple, list)):
        return np.stack([evaluate(e, X, Y) for e in expression], axis=-1)
    return np.broadcast_to(np.asarray(s.lambdify((x, y), expression, "numpy")(X, Y), dtype=float), X.shape)
