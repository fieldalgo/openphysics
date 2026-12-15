# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.mindlin_plate: the exact plate fields satisfy the Reissner-Mindlin equations and their supports.

Checked independently of any solver: the Levy single series equal the Navier double series; central
differences of the returned fields satisfy the bending and shear equations, the definitions of curvature,
moment and shear force, and the boundary conditions; the circular closed forms likewise.
"""
import numpy as np
import pytest

from refsol import mindlin_plate as mp

MAT = dict(youngs_modulus=1.0e6, poisson_ratio=0.3, thickness=0.02, shear_correction_factor=5 / 6)
P = 1.0             # gauge pressure on the top face: q = -1 Pa along +z


def _shear_stiffness():
    return 5 / 6 * 1.0e6 / 2.6 * 0.02


def _plate_d():
    return 1.0e6 * 0.02**3 / (12 * 0.91)


def _check_equations(fields, pts, h=1e-5, tol=1e-6):
    """Central differences: div M = Q, div Q = -q, Q = kGt (grad w - beta), kappa = sym grad beta."""
    f0 = fields(pts)
    fx1, fx0, fy1, fy0 = (fields(pts + s) for s in ([h, 0], [-h, 0], [0, h], [0, -h]))
    dx = lambda a, b: (a - b) / (2 * h)
    m, q = f0.moment_per_width, f0.shear_force_per_width
    scale_m, scale_q = np.max(np.abs(m)), np.max(np.abs(q))
    div_mx = dx(fx1.moment_per_width[:, 0], fx0.moment_per_width[:, 0]) + dx(fy1.moment_per_width[:, 2], fy0.moment_per_width[:, 2])
    div_my = dx(fx1.moment_per_width[:, 2], fx0.moment_per_width[:, 2]) + dx(fy1.moment_per_width[:, 1], fy0.moment_per_width[:, 1])
    assert np.max(np.abs(div_mx - q[:, 0])) <= tol * scale_q and np.max(np.abs(div_my - q[:, 1])) <= tol * scale_q
    div_q = dx(fx1.shear_force_per_width[:, 0], fx0.shear_force_per_width[:, 0]) + dx(fy1.shear_force_per_width[:, 1], fy0.shear_force_per_width[:, 1])
    assert np.max(np.abs(div_q - P)) <= tol * P
    grad_w = np.stack([dx(fx1.deflection, fx0.deflection), dx(fy1.deflection, fy0.deflection)], 1)
    assert np.max(np.abs(_shear_stiffness() * (grad_w - f0.rotation) - q)) <= 1e-4 * scale_q
    kxx = dx(fx1.rotation[:, 0], fx0.rotation[:, 0])
    kyy = dx(fy1.rotation[:, 1], fy0.rotation[:, 1])
    kxy = 0.5 * (dx(fy1.rotation[:, 0], fy0.rotation[:, 0]) + dx(fx1.rotation[:, 1], fx0.rotation[:, 1]))
    assert np.allclose(np.stack([kxx, kyy, kxy], 1), f0.curvature, atol=tol * np.max(np.abs(f0.curvature)))
    return f0, scale_m


def test_levy_series_equal_navier_double_series():
    pts = np.array([[0.5, 0.65], [0.25, 0.3], [0.8, 1.1], [0.05, 0.6], [0.6, 0.02]])
    kirchhoff = mp.simply_supported_rectangle(pts, length=(1.0, 1.3), **{**MAT, "shear_correction_factor": 1e300},
                                              gauge_pressure=P).deflection
    navier = mp.navier_uniform(pts, length=(1.0, 1.3), **{k: MAT[k] for k in ("youngs_modulus", "poisson_ratio",
                                                                                  "thickness")},
                               gauge_pressure=P, terms=3000)
    assert np.max(np.abs(kirchhoff / navier - 1)) <= 1e-8
    # the classical centre coefficient of the square, w D / (q a^4) = 0.00406
    thin = mp.simply_supported_rectangle([[0.5, 0.5]], length=(1, 1), **{**MAT, "shear_correction_factor": 1e300},
                                         gauge_pressure=P).deflection[0]
    assert abs(-thin * _plate_d() - 0.00406235266) <= 1e-11
    # Mindlin adds M_K / (k G t) = q phi(centre) / (k G t); phi(centre) of the unit square = 0.0736713532...
    mindlin = mp.simply_supported_rectangle([[0.5, 0.5]], length=(1, 1), **MAT, gauge_pressure=P).deflection[0]
    assert np.isclose(mindlin - thin, -P * 0.07367135328 / _shear_stiffness(), rtol=1e-9)


def test_rectangle_fields_solve_the_mindlin_equations():
    rng = np.random.default_rng(0)
    pts = rng.uniform(0.03, 0.97, (40, 2)) * [1.0, 1.3]
    _check_equations(lambda p: mp.simply_supported_rectangle(p, length=(1.0, 1.3), **MAT, gauge_pressure=P), pts)


def test_rectangle_hard_simple_support_holds_on_the_edges():
    s = np.linspace(0.05, 0.95, 7)
    edges = {"x": np.stack([np.zeros_like(s), 1.3 * s], 1), "y": np.stack([s, np.zeros_like(s)], 1)}
    f = mp.simply_supported_rectangle(np.concatenate([edges["x"], edges["y"]]), length=(1.0, 1.3), **MAT,
                                      gauge_pressure=P)
    n = len(s)
    assert np.max(np.abs(f.deflection)) <= 1e-15
    assert np.max(np.abs(f.rotation[:n, 1])) <= 1e-15 and np.max(np.abs(f.rotation[n:, 0])) <= 1e-15   # beta . tau
    assert np.max(np.abs(f.moment_per_width[:n, 0])) <= 1e-15 and np.max(np.abs(f.moment_per_width[n:, 1])) <= 1e-15


@pytest.mark.parametrize("kind", ["clamped", "simply_supported"])
def test_circular_plate_fields_solve_the_equations_and_supports(kind):
    rng = np.random.default_rng(1)
    r, a = rng.uniform(0.05, 0.95, 30), rng.uniform(0, 2 * np.pi, 30)
    pts = np.stack([r * np.cos(a), r * np.sin(a)], 1)
    fields = lambda p: mp.circular_plate(p, radius=1.0, **MAT, gauge_pressure=P, kind=kind)
    _check_equations(fields, pts)
    rim = np.stack([np.cos(a), np.sin(a)], 1)
    f = fields(rim)
    assert np.max(np.abs(f.deflection)) <= 1e-15
    if kind == "clamped":
        assert np.max(np.abs(f.rotation)) <= 1e-15
    else:
        m_rr = np.einsum("ni,ni->n", rim**2, f.moment_per_width[:, :2]) + 2 * rim[:, 0] * rim[:, 1] * f.moment_per_width[:, 2]
        assert np.max(np.abs(m_rr)) <= 1e-14
    c = fields(np.zeros((1, 2)))
    d, s = _plate_d(), _shear_stiffness()
    w_k = -P / (64 * d) * (1.0 if kind == "clamped" else (5.3 / 1.3))
    assert np.isclose(c.deflection[0], w_k - P / (4 * s), rtol=1e-14)


def test_point_force_series_centre_coefficient():
    w = mp.navier_point_force([[0.5, 0.5]], length=(1, 1), position=(0.5, 0.5),
                              **{k: MAT[k] for k in ("youngs_modulus", "poisson_ratio", "thickness")}, force=1.0,
                              terms=3000)[0]
    assert abs(w * _plate_d() - 0.01160) <= 1e-4          # Timoshenko and Woinowsky-Krieger: 0.01160 P a^2/D


@pytest.mark.parametrize("kwargs", [dict(thickness=0.0), dict(poisson_ratio=0.5), dict(length=(1.0, -1.0))])
def test_inputs_are_checked(kwargs):
    args = dict(MAT, length=(1.0, 1.0), gauge_pressure=P)
    args.update(kwargs)
    with pytest.raises(ValueError):
        mp.simply_supported_rectangle([[0.5, 0.5]], **args)
