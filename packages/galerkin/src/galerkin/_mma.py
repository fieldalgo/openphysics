# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The method of moving asymptotes (Svanberg 1987) for one constraint and box bounds.

Each iteration replaces f and g by separable convex approximations
    f~(x) = f(x_k) + sum_j p_j/(U_j - x_j) + q_j/(x_j - L_j) - (the same at x_k),
with p_j = (U_j - x_j)^2 (1.001 max(df/dx_j, 0) + 0.001 max(-df/dx_j, 0) + reg/w_j) and q_j likewise with
(x_j - L_j)^2 and the signs swapped, w_j = upper_j - lower_j and reg = 1e-5. The asymptotes start at
x -+ s0 w and then move apart by ``grow`` where a variable kept its direction, together by ``shrink``
where it reversed (clamped to 0.01 w ... 10 w from x). The subproblem is solved through its dual: for a
multiplier y >= 0 the primal minimizer is x_j(y) = (sqrt(P_j) L_j + sqrt(Q_j) U_j)/(sqrt(P_j) + sqrt(Q_j)),
P = p0 + y p1, Q = q0 + y q1, clipped to the move bounds, and y is found by bisection on the (decreasing)
approximate constraint. ``LinearConstraint`` replaces that last step by the exact linear constraint
w . x = target, as the optimality-criteria update does. Internal to galerkin (the topology optimizers and
their tests).
"""
from __future__ import annotations

import numpy as np

#: Svanberg's raa0: the share of a variable's range added to p and q
REGULARIZATION = 1e-5
#: albefa: the move bound keeps this share of the distance to each asymptote
ASYMPTOTE_MARGIN = 0.1


class Asymptotes:
    """Moving asymptotes across iterations (Svanberg's update with the 1987 factors by default)."""

    def __init__(self, lower, upper, initial=0.5, shrink=0.7, grow=1.2):
        self.lower, self.upper = np.asarray(lower, dtype=float), np.asarray(upper, dtype=float)
        self.width = self.upper - self.lower
        self.initial, self.shrink, self.grow = initial, shrink, grow
        self._history = []
        self.low = self.upp = None

    def update(self, x):
        """(L, U) for the design x of this iteration."""
        h = self._history
        if len(h) < 2:
            self.low, self.upp = x - self.initial*self.width, x + self.initial*self.width
        else:
            turn = (x - h[-1])*(h[-1] - h[-2])
            factor = np.where(turn < 0, self.shrink, np.where(turn > 0, self.grow, 1.0))
            self.low = x - factor*(h[-1] - self.low)
            self.upp = x + factor*(self.upp - h[-1])
            self.low = np.clip(self.low, x - 10*self.width, x - 0.01*self.width)
            self.upp = np.clip(self.upp, x + 0.01*self.width, x + 10*self.width)
        self._history = (h + [np.array(x, dtype=float)])[-2:]
        return self.low, self.upp


def _terms(gradient, x, low, upp, width):
    positive, negative = np.maximum(gradient, 0.0), np.maximum(-gradient, 0.0)
    reg = REGULARIZATION/width
    p = (upp - x)**2*(1.001*positive + 0.001*negative + reg)
    q = (x - low)**2*(0.001*positive + 1.001*negative + reg)
    return p, q


def _bounds(x, low, upp, lower, upper, move):
    width = upper - lower
    alpha = np.maximum.reduce([lower, low + ASYMPTOTE_MARGIN*(x - low), x - move*width])
    beta = np.minimum.reduce([upper, upp - ASYMPTOTE_MARGIN*(upp - x), x + move*width])
    return alpha, beta


def _primal(P, Q, low, upp, alpha, beta):
    sp, sq = np.sqrt(P), np.sqrt(Q)
    return np.clip((sp*low + sq*upp)/(sp + sq), alpha, beta)


def _bisect(decreasing, a=-60.0, b=60.0):
    """The log-multiplier where ``decreasing`` changes sign (the upper end of the last bracket)."""
    for _ in range(200):
        if decreasing(a) >= 0:
            break
        a -= 20.0
    for _ in range(200):
        if decreasing(b) <= 0:
            break
        b += 20.0
    for _ in range(200):
        mid = 0.5*(a + b)
        if mid in (a, b):
            break
        if decreasing(mid) > 0:
            a = mid
        else:
            b = mid
    return b


def step(x, objective_gradient, constraint_value, constraint_gradient, asymptotes, move):
    """One MMA step for min f subject to g <= 0 (g nonlinear, approximated like f)."""
    low, upp = asymptotes.update(x)
    lower, upper, width = asymptotes.lower, asymptotes.upper, asymptotes.width
    alpha, beta = _bounds(x, low, upp, lower, upper, move)
    p0, q0 = _terms(objective_gradient, x, low, upp, width)
    p1, q1 = _terms(constraint_gradient, x, low, upp, width)
    r1 = constraint_value - float(np.sum(p1/(upp - x) + q1/(x - low)))

    def approximate(y):
        z = _primal(p0 + y*p1, q0 + y*q1, low, upp, alpha, beta)
        return r1 + float(np.sum(p1/(upp - z) + q1/(z - low)))

    if approximate(0.0) <= 0:
        return _primal(p0, q0, low, upp, alpha, beta)
    y = np.exp(_bisect(lambda log_y: approximate(np.exp(log_y))))
    return _primal(p0 + y*p1, q0 + y*q1, low, upp, alpha, beta)


def step_linear(x, objective_gradient, weights, target, asymptotes, move):
    """One MMA step for min f subject to weights . x = target (a linear constraint held exactly).

    The objective is approximated as in ``step``; the constraint enters the dual as the MMA term of the
    linear function at x (p1 = (U - x)^2 w for w > 0) and the multiplier makes the exact weights . x equal
    to target, as the optimality-criteria bisection does.
    """
    low, upp = asymptotes.update(x)
    alpha, beta = _bounds(x, low, upp, asymptotes.lower, asymptotes.upper, move)
    p0, q0 = _terms(objective_gradient, x, low, upp, asymptotes.width)
    p1 = (upp - x)**2*weights

    def trial(log_y):
        return _primal(p0 + np.exp(log_y)*p1, q0, low, upp, alpha, beta)

    return trial(_bisect(lambda log_y: float(weights @ trial(log_y)) - target))


def minimize(function, constraint, x0, lower, upper, *, initial=0.5, move=0.5, iteration_limit=500,
             tolerance=1e-9):
    """Minimize function(x) -> (f, df/dx) subject to constraint(x) -> (g, dg/dx) <= 0 and the box.

    Stops when the largest change of x is at most tolerance times the box width. Returns
    (x, f, g, iterations).
    """
    x = np.array(x0, dtype=float)
    asymptotes = Asymptotes(lower, upper, initial=initial)
    f, df = function(x)
    g, dg = constraint(x)
    for k in range(1, iteration_limit + 1):
        new = step(x, df, g, dg, asymptotes, move)
        change = float(np.max(np.abs(new - x)/asymptotes.width))
        x = new
        f, df = function(x)
        g, dg = constraint(x)
        if change <= tolerance:
            return x, f, g, k
    return x, f, g, iteration_limit
