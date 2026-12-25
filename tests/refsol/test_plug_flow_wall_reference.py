# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks of the plug-flow wall solution before its use (galerkin.transient_conjugate_heat, G3b): the two inversions
against known transforms and against each other, its limits and scaling, and an independent finite-volume run of the
same model; no engine imports."""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from refsol.plug_flow_wall import PlugFlowWall, _de_hoog as de_hoog, _fixed_talbot as fixed_talbot

K_F, C_F, H_F = 0.6, 4.18e6, 1e-3
#: the G3b case: Pe = 1e3, beta = 1 (a thin wall, H_s = H_f / 100, of 100 times the fluid's heat capacity)
G3B = dict(thickness=(H_F, 1e-5), velocity=1e3 * K_F / C_F / H_F, thermal_conductivity=(K_F, 1.2),
           volumetric_heat_capacity=(C_F, 4.18e8))
DELAYS = np.linspace(0.0, 3.0, 13)


@pytest.mark.parametrize("method", [fixed_talbot, de_hoog])
def test_the_inversions_reproduce_known_transforms(method):
    for t in (0.3, 1.0, 3.0):
        assert abs(method(lambda s: 1 / (s + 1), t) - np.exp(-t)) <= 1e-10
        assert abs(method(lambda s: 1 / s ** 2, t) - t) <= 1e-10 * t


def test_talbot_and_de_hoog_agree_to_1e_8():
    """Amendment 3, item 8: the two inversions of the G3b kernel agree to 1e-8 (beta = 1, x* = 1)."""
    wall = PlugFlowWall(**G3B)
    a = np.array([wall._bulk(1.0, d, "talbot") for d in DELAYS])
    b = np.array([wall._bulk(1.0, d, "de_hoog") for d in DELAYS])
    assert np.max(np.abs(a - b)) <= 1e-8


def test_limits_and_scaling():
    wall = PlugFlowWall(**G3B)
    # a long time heats everything to the inlet value
    assert abs(wall._bulk(1.0, 50.0) - 1.0) <= 1e-9
    # beta -> 0: the wall stores nothing, so the bulk is the inlet step after the front
    thin = PlugFlowWall(**(G3B | {"thickness": (H_F, 1e-8)}))
    assert thin.heat_capacity_ratio == pytest.approx(1e-3)
    assert abs(thin._bulk(1.0, 0.05, "de_hoog") - 1.0) <= 1e-6
    # the delay enters only as t'/beta (the factor in front of the exponent is independent of t')
    half = PlugFlowWall(**(G3B | {"thickness": (H_F, 0.5e-5)}))
    for d in (0.1, 0.7):
        assert abs(half._bulk(1.0, d / 2) - wall._bulk(1.0, d)) \
            <= 1e-10
    # 0 before the front arrives, in SI
    x = 1.0
    assert wall.bulk_temperature(position=x, time=0.99 * x / wall.velocity, temperature_difference=1.0) == 0.0


def test_the_g3b_case_satisfies_the_model_conditions():
    """Amendments 1 and 3: Pe >= 1e3, the wall Biot number <= 1e-2, the wall axial Peclet number U H_f / alpha_s
    >= 1e3, the axial wall conduction measure <= 1e-2 at the station x = Pe H_f; also at Pe x 4."""
    for factor in (1.0, 4.0):
        wall = PlugFlowWall(**(G3B | {"velocity": factor * G3B["velocity"]}))
        v = wall.validity(position=factor * 1.0)
        assert v.peclet_number >= 1e3 * factor * (1 - 1e-12) and v.wall_biot_number <= 1e-2
        assert v.wall_axial_peclet_number >= 1e3 and v.axial_wall_conduction <= 1e-2
        assert v.heat_capacity_ratio == pytest.approx(1.0)


def finite_volumes(beta, nx, ny, nt, t_end):
    """The same model by finite volumes in the characteristic variables (x*, t'), written independently of the
    transform: BDF2 along x* (backward Euler for the first step) with second differences across y*, the lumped wall
    by BDF2 in t' (backward Euler for the first step), the wall flux one-sided to second order, the bulk by Simpson's
    rule. At t' = 0 the wall is cold (W = 0). Returns T_b(x* = 1, t'_j), j = 0 ... nt."""
    dx, dy, dt = 1.0 / nx, 1.0 / ny, t_end / nt
    n_wall = nx + 1
    index = lambda i, k: n_wall + (i - 1) * ny + (k - 1)                         # noqa: E731
    n = n_wall + nx * ny
    rows, cols, vals = [], [], []
    inlet = np.zeros(n)
    for i in range(1, nx + 1):
        march = {i: 1.0 / dx, i - 1: -1.0 / dx} if i == 1 else {i: 1.5 / dx, i - 1: -2.0 / dx, i - 2: 0.5 / dx}
        for k in range(1, ny + 1):
            r = index(i, k)
            for ii, c in march.items():
                if ii == 0:
                    inlet[r] -= c                                                  # the inlet profile is 1
                else:
                    rows.append(r), cols.append(index(ii, k)), vals.append(c)
            for kk, w in ((k - 1, 1.0), (k, -2.0), (k + 1, 1.0)):
                kk = ny - 1 if kk == ny + 1 else kk                                 # insulated top
                rows.append(r), cols.append(i if kk == 0 else index(i, kk)), vals.append(-w / dy ** 2)

    def flux(i):
        return [(i, -1.5 / dy), (None if i == 0 else index(i, 1), 2.0 / dy), (None if i == 0 else index(i, 2),
                                                                                -0.5 / dy)]

    def factor(lead):
        R, C, V = list(rows), list(cols), list(vals)
        for i in range(n_wall):
            if lead is None:
                R.append(i), C.append(i), V.append(1.0)
            else:
                R.append(i), C.append(i), V.append(beta * lead / dt)
                for c, v in flux(i):
                    if c is not None:
                        R.append(i), C.append(c), V.append(-v)
        return splu(sp.csc_matrix((V, (R, C)), shape=(n, n)))

    weights = np.ones(ny + 1)
    weights[1:-1:2], weights[2:-1:2] = 4.0, 2.0

    def bulk(x):
        theta = np.concatenate([[x[nx]], x[index(nx, 1):index(nx, ny) + 1]])
        return float(weights @ theta) * dy / 3.0
    inlet_flux = sum(v for c, v in flux(0) if c is None)
    x = factor(None).solve(inlet.copy())
    out, previous = [bulk(x)], None
    euler, bdf2 = factor(1.0), factor(1.5)
    for j in range(nt):
        rhs = inlet.copy()
        rhs[:n_wall] = beta / dt * (x[:n_wall] if j == 0 else 2.0 * x[:n_wall] - 0.5 * previous[:n_wall])
        rhs[0] += inlet_flux
        previous, x = x, (euler if j == 0 else bdf2).solve(rhs)
        out.append(bulk(x))
    return np.array(out)


def test_an_independent_finite_volume_run_agrees():
    """Amendment 1, section 3: the finite-volume run of the same model agrees to 1e-4 at its finest grid
    (nx = ny = 160, 480 steps to t' = 3) and the difference falls at its order (>= 1.85 at the last pair)."""
    wall = PlugFlowWall(**G3B)
    reference = np.array([wall._bulk(1.0, d) for d in DELAYS])
    errors = []
    for n in (40, 80, 160):
        values = finite_volumes(wall.heat_capacity_ratio, n, n, 3 * n, 3.0)[::n // 4]
        errors.append(np.max(np.abs(values - reference)))
    assert errors[-1] <= 1e-4, errors
    assert np.log2(errors[-2] / errors[-1]) >= 1.85, errors


def test_refusals():
    with pytest.raises(ValueError, match="pair of values > 0"):
        PlugFlowWall(**(G3B | {"thickness": (H_F, 0.0)}))
    with pytest.raises(ValueError, match="velocity"):
        PlugFlowWall(**(G3B | {"velocity": -1.0}))
    with pytest.raises(TypeError, match="SI numbers only"):
        PlugFlowWall(**(G3B | {"velocity": "1 m/s"}))
    with pytest.raises(ValueError, match="method"):
        PlugFlowWall(**G3B).bulk_temperature(position=1.0, time=10.0, temperature_difference=1.0, method="stehfest")
