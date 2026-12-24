# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric3d modes and harmonic response against 1D closed forms (pre-registered rows M1-M3).

M1 thickness modes of a free plate in its 1D limit: a w x w x t column (t = 1 mm, w = 0.25 mm, 1 x 1 x nz cells),
   PZT-4, density 7500 kg/m^3, rollers on the four sides, both ends free. Open circuit (bottom 0 V, top floating):
   the lowest nonzero mode is f_a = sqrt(c33^D/rho)/(2t); short circuit (both 0 V): f_r, the root of
   k_t^2 = (pi f_r/(2 f_a)) tan(pi (f_a - f_r)/(2 f_a)) (refsol.thickness_mode_resonance, and brentq here).
   Gates: P2 nz = 16: f_a, f_r <= 1e-6, k_t from (f_r, f_a) <= 1e-5; P1 nz = 64: <= 1e-3; orders of the two finest
   meshes (P1 nz = 16, 32, 64; P2 nz = 4, 8, 16): P1 >= 1.8, P2 >= 3.5.
M2 harmonic admittance of the same column, bottom 0 V, top 1 V: Y = i w C0/(1 - k_t^2 tan(g)/g), g = w t/(2 v^D),
   C0 = eps33^S w^2/t, written for exp(+i w t). The solver's phasors are exp(-i w t): its admittance is
   electrode_current/V = -i w Q/V, the conjugate, so Q/V is compared with C0/(1 - k_t^2 tan(g)/g). f/f_a in
   {0.3, 0.6, 1.2, 1.5}. Gates: P2 nz = 16 <= 1e-5, P1 nz = 64 <= 2e-3; f = 1e-3 f_a: Q/V against the static
   capacitance of refsol.thickness_mode("voltage") <= 1e-6 (P1 and P2).
M3 k_33 from two static solves of a 1 x 1 x 4 mm bar (2 x 2 x 6 cells, end electrodes, traction 1e6 Pa on the
   top, u_z = 0 on the bottom and three point constraints): u_top = s33^E T L short, s33^D T L open,
   k33^2 = 1 - u_open/u_short against d33^2/(s33^E eps33^T). Gate <= 1e-10 (P1 and P2).
   Report only: the length mode of the free bar, k_33 from its (f_r, f_a).
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.optimize import brentq

import piezoelectric3d_cases as cases
from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import (solve_piezoelectric_3d, solve_piezoelectric_harmonic_3d,
                                      solve_piezoelectric_modes_3d)
from refsol.piezoelectric import thickness_mode, thickness_mode_resonance

T, W, RHO = 1e-3, 0.25e-3, 7500.0
MAT = cases.material(cases.pzt4())


def _constants():
    c, e, k = cases.pzt4()
    c33, e33, eps33 = c[2, 2], e[2, 2], epsilon_0 * k[2, 2]
    c33d = c33 + e33 ** 2 / eps33
    kt2 = e33 ** 2 / (c33d * eps33)
    fa = np.sqrt(c33d / RHO) / (2 * T)
    g = lambda x: np.pi * x / 2 * np.tan(np.pi * (1 - x) / 2) - kt2          # noqa: E731
    fr = brentq(g, 1e-12, 1 - 1e-15, xtol=1e-16, rtol=4 * np.finfo(float).eps) * fa
    return dict(c33d=c33d, kt2=kt2, fa=fa, fr=fr, eps33=eps33)


def _kt2_from(fr, fa):
    return np.pi / 2 * fr / fa * np.tan(np.pi / 2 * (fa - fr) / fa)


def _modes(order, nz, top):
    mesh = box_mesh(W, W, T, 1, 1, nz)
    r = solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=RHO, electrodes={"bottom": ("z0", 0.0),
                                     "top": ("z1", top)}, prescribed_displacement=cases.ROLLERS, mode_count=2,
                                     element_order=order)
    assert r.frequency[0] < 1e-3 * r.frequency[1]                         # the rigid translation along z
    return r.frequency[1]


@pytest.mark.parametrize("order, meshes", [(1, (16, 32, 64)), (2, (4, 8, 16))])
def test_m1_thickness_modes(order, meshes, record_property):
    k = _constants()
    ref = thickness_mode_resonance(**MAT, thickness=T, mass_density=RHO)
    assert abs(ref.antiresonant_frequency - k["fa"]) <= 1e-13 * k["fa"]
    assert abs(ref.resonant_frequency - k["fr"]) <= 1e-12 * k["fr"]
    fa = np.array([_modes(order, nz, None) for nz in meshes])
    fr = np.array([_modes(order, nz, 0.0) for nz in meshes])
    ea, er = np.abs(fa - k["fa"]) / k["fa"], np.abs(fr - k["fr"]) / k["fr"]
    rate = lambda e: np.log(e[-2] / e[-1]) / np.log(2)                     # noqa: E731
    ekt = abs(np.sqrt(_kt2_from(fr[-1], fa[-1])) - np.sqrt(k["kt2"])) / np.sqrt(k["kt2"])
    record_property("errors", dict(fa=ea.tolist(), fr=er.tolist(), order_fa=float(rate(ea)), order_fr=float(rate(er)), kt=float(ekt)))
    if order == 2:
        assert ea[-1] <= 1e-6 and er[-1] <= 1e-6 and ekt <= 1e-5
        assert rate(ea) >= 3.5 and rate(er) >= 3.5
    else:
        assert ea[-1] <= 1e-3 and er[-1] <= 1e-3
        assert rate(ea) >= 1.8 and rate(er) >= 1.8


@pytest.mark.parametrize("order, nz, gate", [(1, 64, 2e-3), (2, 16, 1e-5)])
def test_m2_admittance(order, nz, gate, record_property):
    k = _constants()
    mesh = box_mesh(W, W, T, 1, 1, nz)
    ratios = np.array([0.3, 0.6, 1.2, 1.5, 1e-3])
    r = solve_piezoelectric_harmonic_3d(mesh, **MAT, mass_density=RHO, frequency=ratios * k["fa"],
                                        electrodes={"bottom": ("z0", 0.0), "top": ("z1", 1.0)},
                                        prescribed_displacement=cases.ROLLERS, element_order=order)
    omega = 2 * np.pi * r.frequency
    vd = np.sqrt(k["c33d"] / RHO)
    g = omega * T / (2 * vd)
    c0 = k["eps33"] * W * W / T
    analytic = c0 / (1 - k["kt2"] * np.tan(g) / g)
    q = r.charge["top"]
    assert np.allclose(r.electrode_current["top"], -1j * omega * q, atol=0)
    errors = np.abs(q[:4].real - analytic[:4]) / np.abs(analytic[:4])
    static = thickness_mode(np.array([T]), **MAT, thickness=T, kind="voltage", electric_potential=1.0)
    c_static = W * W * static.surface_charge_density
    low = abs(q[4].real - c_static) / abs(c_static)
    record_property("errors", dict(admittance=errors.tolist(), low_frequency=float(low),
                                   imag=float(np.max(np.abs(q.imag)))))
    assert np.all(errors <= gate), errors
    assert low <= 1e-6, low


def _bar(order, top):
    L = 4e-3
    mesh = box_mesh(1e-3, 1e-3, L, 2, 2, 6)
    x = mesh.nodes
    corner = int(np.flatnonzero(np.all(x == 0.0, axis=1))[0])
    side = int(np.flatnonzero((x[:, 0] == 0) & (x[:, 1] == 1e-3) & (x[:, 2] == 0))[0])
    supports = {"z0": (None, None, 0.0), corner: (0.0, 0.0, None), side: (0.0, None, None)}
    r = solve_piezoelectric_3d(mesh, **MAT, electrodes={"bottom": ("z0", 0.0), "top": ("z1", top)},
                               prescribed_displacement=supports, traction={"z1": (0.0, 0.0, 1e6)}, element_order=order)
    on_top = r.dof_coordinates[:, 2] == L
    return r.displacement[on_top, 2]


@pytest.mark.parametrize("order", [1, 2])
def test_m3_k33_static(order, record_property):
    c, e, k = cases.pzt4()
    s = np.linalg.inv(c)
    d = e @ s
    eps_t = epsilon_0 * k + d @ e.T
    s33e = s[2, 2]
    s33d = s33e - d[2, 2] ** 2 / eps_t[2, 2]
    T_, L = 1e6, 4e-3
    short, open_ = _bar(order, 0.0), _bar(order, None)
    eu_s = float(np.max(np.abs(short - s33e * T_ * L)) / (s33e * T_ * L))
    eu_o = float(np.max(np.abs(open_ - s33d * T_ * L)) / (s33d * T_ * L))
    k2 = 1 - open_.mean() / short.mean()
    k2_ref = d[2, 2] ** 2 / (s33e * eps_t[2, 2])
    ek = abs(k2 - k2_ref) / k2_ref
    record_property("errors", dict(u_short=eu_s, u_open=eu_o, k33_squared=float(ek), k33_squared_value=float(k2)))
    assert max(eu_s, eu_o, ek) <= 1e-10


def test_m3_dynamic_k33_report(record_property):
    """Report only: the first length mode of the free 1 x 1 x 4 mm bar, k_33 from its (f_r, f_a)."""
    mesh = box_mesh(1e-3, 1e-3, 4e-3, 2, 2, 8)
    freqs = {}
    for name, top in (("short", 0.0), ("open", None)):
        r = solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=RHO, electrodes={"bottom": ("z0", 0.0),
                                         "top": ("z1", top)}, mode_count=14, element_order=2)
        shapes = r.mass_normalized_displacement
        axial = np.sum(shapes[..., 2] ** 2, axis=1) / np.sum(shapes ** 2, axis=(1, 2))
        elastic = r.frequency > 1e-3 * r.frequency.max()
        k_mode = int(np.flatnonzero(elastic & (axial > 0.5))[0])
        freqs[name] = r.frequency[k_mode]
    k2 = _kt2_from(freqs["short"], freqs["open"])
    c, e, kk = cases.pzt4()
    s = np.linalg.inv(c)
    d = e @ s
    eps_t = epsilon_0 * kk + d @ e.T
    record_property("report", dict(f_r=float(freqs["short"]), f_a=float(freqs["open"]), k33_dynamic=float(np.sqrt(k2)),
                                   k33_static=float(np.sqrt(d[2, 2] ** 2 / (s[2, 2] * eps_t[2, 2])))))
    assert 0 < freqs["short"] < freqs["open"]
