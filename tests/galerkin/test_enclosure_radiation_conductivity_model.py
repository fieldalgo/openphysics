"""Enclosure radiation together with a temperature-dependent conductivity k(T) (2D planar steady heat).

The two features were developed separately and meet in one Newton solve: the k(T) tangent and the
exchange tangent of ``enclosure_radiation`` add. These checks cover the combination.

I1 (post hoc: set after a first run of the combination, measured 2.1e-16): a constant
``ThermalConductivityModel`` with enclosure radiation reproduces the constant-k enclosure solve,
max |T - T_k| / max T <= 1e-12.

I2 (registered before its first run): the concentric rings of the enclosure V6 case (R0 0.25, R1 0.5,
R2 1.0, R3 1.3 m; 1100 K inside, 320 K outside; emissivities 0.7 and 0.45) with
k(T) = 3 exp(1e-3 (T - 300 K)) W/(m K) in both rings. Independent reference: the 1D radial solution by
the Kirchhoff transform phi(T) = int_300^T k, which is linear in log r in each ring, coupled across the gap by
the grey two-cylinder exchange Q = 2 pi R1 sigma (T1^4 - T2^4) / (1/e1 + (R1/R2)(1/e2 - 1)); Q by brentq.
On levels 0-3 (32 2^l x 2 2^l per ring, as V6), with the V6 bounds unchanged:
- relative L2 error of the rise above 320 K: observed orders in [1.6, 2.4], finest <= 2e-3;
- closed exchange |sum X| / sum |X| <= 1e-6;
- Newton corrections <= 20 per level, and observed quadratic orders >= 1.8 (V8's measure).
"""
import math

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin.thermal import ThermalConductivityModel, solve_steady_heat
from test_enclosure_radiation import (CLOSED_BALANCE, E1, E2, FINEST, MAX_ITERATIONS, ORDER, QUADRATIC, R0, R1,
                                      R2, R3, TA, TB, _merge, _orders, _quadratic, _ring)

K0, ALPHA, T_REF = 3.0, 1e-3, 300.0
CONSTANT_MODEL = 1e-12


def _k(T):
    return K0*np.exp(ALPHA*(T-T_REF))


def _phi(T):
    return K0/ALPHA*(np.exp(ALPHA*(T-T_REF))-1.0)


def _phi_inverse(phi):
    return T_REF+np.log1p(ALPHA*phi/K0)/ALPHA


def _rings(level):
    n_theta, n_r = 32*2**level, 2*2**level
    mesh = _merge(_ring(R0, R1, n_theta, n_r, 0.05, "inner"), _ring(R2, R3, n_theta, n_r, 0.05, "outer"))
    r = np.hypot(*mesh.nodes.T)
    prescribed = {int(i): TA for i in np.flatnonzero(np.isclose(r, R0))}
    prescribed.update({int(i): TB for i in np.flatnonzero(np.isclose(r, R3))})
    return mesh, prescribed


EXCHANGE = {"inner_out": (E1, 300.0), "outer_in": (E2, 300.0)}


def _radial_solution():
    """(T1, T2, Q): Q per metre of depth through both rings and across the gap, by the Kirchhoff transform."""
    def temperatures(T1):
        Q = 2*np.pi*(_phi(TA)-_phi(T1))/np.log(R1/R0)
        return Q, _phi_inverse(_phi(TB)+Q*np.log(R3/R2)/(2*np.pi))

    def residual(T1):
        Q, T2 = temperatures(T1)
        return Q-SIGMA*(T1**4-T2**4)*2*np.pi*R1/(1/E1+(R1/R2)*(1/E2-1))
    T1 = brentq(residual, TB, TA, xtol=1e-14, rtol=1e-15)
    Q, T2 = temperatures(T1)
    return T1, T2, Q


def _exact(points):
    _T1, _T2, Q = _radial_solution()
    r = np.hypot(points[..., 0], points[..., 1])
    inner = _phi_inverse(_phi(TA)-Q*np.log(r/R0)/(2*np.pi))
    outer = _phi_inverse(_phi(TB)+Q*np.log(R3/r)/(2*np.pi))
    return np.where(r < 0.5*(R1+R2), inner, outer)


def _l2_rise(mesh, nodal):
    p, t = mesh.nodes, mesh.triangles
    c = p[t]
    mids = np.stack([(c[:, 0]+c[:, 1])/2, (c[:, 1]+c[:, 2])/2, (c[:, 2]+c[:, 0])/2], axis=1)
    d1, d2 = c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]
    w = np.repeat((0.5*abs(d1[:, 0]*d2[:, 1]-d1[:, 1]*d2[:, 0]))[:, None]/3, 3, axis=1)
    v = nodal[t]
    fe = np.stack([(v[:, 0]+v[:, 1])/2, (v[:, 1]+v[:, 2])/2, (v[:, 2]+v[:, 0])/2], axis=1)
    ex = _exact(mids)
    return np.sqrt(np.sum(w*(fe-ex)**2))/np.sqrt(np.sum(w*(ex-TB)**2))


def test_i1_constant_model_reproduces_the_constant_conductivity_solve():
    mesh, prescribed = _rings(0)
    constant = solve_steady_heat(mesh, thermal_conductivity=K0, prescribed_temperature=prescribed,
                                 enclosure_radiation=EXCHANGE)
    model = ThermalConductivityModel(lambda T: np.full(T.shape, K0), (1.0, 5000.0))
    result = solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=prescribed,
                               enclosure_radiation=EXCHANGE)
    gap = float(np.max(np.abs(result.temperature-constant.temperature))/np.max(constant.temperature))
    print(f"I1 constant model: {gap:.3e}")
    assert gap <= CONSTANT_MODEL


@pytest.mark.slow
def test_i2_rings_with_conductivity_model_match_the_kirchhoff_solution():
    model = ThermalConductivityModel(_k, (1.0, 5000.0),
                                     derivative=lambda T: ALPHA*_k(T))
    errors, closed, orders, iterations = [], [], [], []
    for level in range(4):
        mesh, prescribed = _rings(level)
        result = solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=prescribed,
                                   enclosure_radiation=EXCHANGE)
        errors.append(_l2_rise(mesh, result.temperature))
        X = result.outward_enclosure_radiative_heat_rate_per_depth
        closed.append(abs(X.sum())/np.sum(np.abs(X)))
        history = result.newton_residuals
        iterations.append(len(history)-1)
        orders.append(_quadratic(list(history)))
    observed = _orders(errors)
    T1, T2, Q = _radial_solution()
    print(f"I2 reference T1 {T1:.6f} K, T2 {T2:.6f} K, Q {Q:.6e} W/m")
    print(f"I2 errors {[f'{e:.3e}' for e in errors]}, orders {[f'{o:.3f}' for o in observed]}")
    print(f"I2 closed exchange {[f'{c:.2e}' for c in closed]}")
    print(f"I2 iterations {iterations}, orders {[[round(o, 2) for o in level] for level in orders]}")
    assert all(ORDER[0] <= o <= ORDER[1] for o in observed), observed
    assert errors[-1] <= FINEST, errors
    assert all(c <= CLOSED_BALANCE for c in closed), closed
    assert all(n <= MAX_ITERATIONS for n in iterations), iterations
    assert all(level and min(level) >= QUADRATIC for level in orders), orders
    assert math.isfinite(Q)
