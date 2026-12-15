# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.laminated_plate: stiffness matrices against a printed example, and exact laminate fields.

The cross-ply Navier fields are checked by central differences of the FSDT equations (div N = 0,
div M = Q, div Q = -q), the free-plate thermal solution by its zero resultants, and the isotropic
single layer against refsol.mindlin_plate.
"""
import numpy as np
import pytest

from refsol import bimetal, laminated_plate as lp, mindlin_plate as mp

E2 = 1.0e6
M1 = dict(youngs_modulus=(25 * E2, E2), poisson_ratio=0.25, shear_modulus=(0.5 * E2, 0.5 * E2, 0.2 * E2),
          linear_expansion_coefficient=(1e-6, 3e-6))


def plies(angles, h):
    return [lp.layer(thickness=h / len(angles), rotation=np.deg2rad(a), **M1) for a in angles]


def test_roylance_printed_abd():
    """D. Roylance, Laminated Composite Plates, MIT 3.11 notes (2000), Example 2: [0/90] graphite/epoxy,
    two 0.5 m plies (0 deg at the bottom); printed to four digits."""
    g = dict(youngs_modulus=(230e9, 6.6e9), poisson_ratio=0.25, shear_modulus=(4.8e9, 4.8e9, 4.8e9))
    lam = lp.laminate([lp.layer(thickness=0.5, **g), lp.layer(thickness=0.5, rotation=np.pi / 2, **g)],
                      shear_correction_factor=5 / 6)
    a, b, d = lam.extensional_stiffness, lam.coupling_stiffness, lam.bending_stiffness
    printed = [(a[0, 0], 0.1185e12), (a[1, 1], 0.1185e12), (a[0, 1], 0.1653e10), (a[2, 2], 0.4800e10),
               (b[0, 0], -0.2798e11), (b[1, 1], 0.2798e11), (d[0, 0], 0.9876e10), (d[1, 1], 0.9876e10),
               (d[0, 1], 0.1377e9), (d[2, 2], 0.4000e9)]
    for ours, value in printed:
        half_unit = 0.5e-4 * 10.0**np.ceil(np.log10(abs(value)))
        assert abs(ours - value) <= half_unit, (ours, value)
    assert abs(b[0, 1]) <= 1e-12 * np.max(np.abs(a)) and abs(b[2, 2]) <= 1e-12 * np.max(np.abs(a))


def test_symmetric_laminates_have_no_coupling():
    for angles in ([0, 90, 90, 0], [30, -45, -45, 30]):
        lam = lp.laminate(plies(angles, 0.1), shear_correction_factor=5 / 6)
        assert np.max(np.abs(lam.coupling_stiffness)) <= 1e-15 * np.max(np.abs(lam.extensional_stiffness)) * 0.1


def test_isotropic_single_layer_matches_the_mindlin_closed_form():
    iso = [lp.isotropic_layer(thickness=0.05, youngs_modulus=1e6, poisson_ratio=0.3)]
    pts = [[0.5, 0.5], [0.3, 0.2], [0.8, 0.6]]
    lam = lp.cross_ply_navier(pts, layers=iso, length=(1, 1), shear_correction_factor=5 / 6, gauge_pressure=1.0,
                              distribution="uniform", terms=399)
    ref = mp.simply_supported_rectangle(pts, length=(1, 1), youngs_modulus=1e6, poisson_ratio=0.3, thickness=0.05,
                                        shear_correction_factor=5 / 6, gauge_pressure=1.0)
    assert np.max(np.abs(lam.deflection / ref.deflection - 1)) <= 1e-8
    assert np.max(np.abs(lam.displacement)) == 0.0


@pytest.mark.parametrize("angles", [[0, 90], [0, 90, 90, 0]])
@pytest.mark.parametrize("load", ["pressure", "gradient", "mean"])
def test_cross_ply_fields_solve_the_fsdt_equations(angles, load):
    h, k = 0.1, 5 / 6
    kw = {"pressure": dict(gauge_pressure=1.0), "gradient": dict(temperature_gradient=1e3),
          "mean": dict(temperature_change=10.0)}[load]
    layers = plies(angles, h)
    fields = lambda p: lp.cross_ply_navier(p, layers=layers, length=(1.0, 1.3), shear_correction_factor=k, **kw)
    rng = np.random.default_rng(0)
    pts = rng.uniform(0.05, 0.95, (25, 2)) * [1.0, 1.3]
    hstep = 1e-5
    f0 = fields(pts)
    fx1, fx0, fy1, fy0 = (fields(pts + s) for s in ([hstep, 0], [-hstep, 0], [0, hstep], [0, -hstep]))
    dx = lambda a, b: (a - b) / (2 * hstep)
    n, m, q = "membrane_force_per_width", "moment_per_width", "shear_force_per_width"
    div = lambda name, i, j: dx(getattr(fx1, name)[:, i], getattr(fx0, name)[:, i]) + dx(getattr(fy1, name)[:, j], getattr(fy0, name)[:, j])
    scale_n = max(np.max(np.abs(getattr(f0, n))), 1e-300)
    scale_q = max(np.max(np.abs(getattr(f0, q))), 1e-300)
    if np.max(np.abs(getattr(f0, n))) > 0:
        assert np.max(np.abs(div(n, 0, 2))) <= 1e-5 * scale_n and np.max(np.abs(div(n, 2, 1))) <= 1e-5 * scale_n
    assert np.max(np.abs(div(m, 0, 2) - getattr(f0, q)[:, 0])) <= 1e-5 * scale_q
    assert np.max(np.abs(div(m, 2, 1) - getattr(f0, q)[:, 1])) <= 1e-5 * scale_q
    q_load = -np.sin(np.pi * pts[:, 0]) * np.sin(np.pi * pts[:, 1] / 1.3) if load == "pressure" else 0.0
    assert np.max(np.abs(div(q, 0, 1) + q_load)) <= 1e-5 * max(scale_q, 1.0 if load == "pressure" else 0.0)


def test_symmetric_cross_ply_under_mean_temperature_does_not_bend():
    f = lp.cross_ply_navier([[0.3, 0.4], [0.5, 0.5]], layers=plies([0, 90, 90, 0], 0.1), length=(1, 1),
                            shear_correction_factor=5 / 6, temperature_change=10.0)
    assert np.max(np.abs(f.deflection)) <= 1e-12 * np.max(np.abs(f.displacement))


def test_free_bimetal_plate_curvature_is_timoshenko():
    """Equal Poisson ratios: the equibiaxial plate curvature is the beam one (the moduli enter as E/(1-nu)
    in both layers, and Timoshenko's curvature depends on their ratio only); opposite sign convention."""
    b1 = [lp.isotropic_layer(thickness=0.6e-3, youngs_modulus=200e9, poisson_ratio=0.3, linear_expansion_coefficient=12e-6),
          lp.isotropic_layer(thickness=0.4e-3, youngs_modulus=70e9, poisson_ratio=0.3, linear_expansion_coefficient=23e-6)]
    eps, kap = lp.free_plate_thermal(layers=b1, temperature_change=100.0)
    beam = bimetal.timoshenko_curvature(thickness=(0.6e-3, 0.4e-3), youngs_modulus=(200e9, 70e9),
                                        linear_expansion_coefficient=(12e-6, 23e-6), temperature_change=100.0)
    assert abs(kap[0] + beam) <= 1e-12 * beam and abs(kap[1] + beam) <= 1e-12 * beam and kap[2] == 0.0
    # zero resultants: N = A eps0 - B kappa - N_T = 0 and M = B eps0 - D kappa - M_T = 0
    sec = lp._section(b1, 5 / 6)
    n0, m0, _, _ = sec.thermal
    e_v, k_v = eps * [1, 1, 2], kap * [1, 1, 2]
    a, b, d = sec.extensional_stiffness, sec.coupling_stiffness, sec.bending_stiffness
    assert np.allclose(a @ e_v - b @ k_v, 100.0 * n0, rtol=1e-12, atol=1e-12 * np.max(np.abs(n0)) * 100)
    assert np.allclose(b @ e_v - d @ k_v, 100.0 * m0, rtol=1e-12, atol=1e-12 * np.max(np.abs(m0)) * 100)


def test_inputs_are_checked():
    with pytest.raises(ValueError):
        lp.layer(thickness=0.0, **M1)
    with pytest.raises(ValueError):
        lp.cross_ply_navier([[0.5, 0.5]], layers=plies([45, -45], 0.1), length=(1, 1), shear_correction_factor=5 / 6,
                            gauge_pressure=1.0)
    with pytest.raises(TypeError):
        lp.isotropic_layer(thickness=0.1, youngs_modulus="1 MPa", poisson_ratio=0.3)
