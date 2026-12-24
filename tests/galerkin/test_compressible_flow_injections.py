# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: the registered injected defects (a)-(f), each made here by monkeypatching one small
function of the module, and the counters of boundary misuse (registered 2026-12-22;
docs/packages/galerkin/compressible_flow.md).

The registered runs of the defects used the full gates (results on the page); these are short versions of the same
detection, a regression guard that each defect still shows.
"""
import numpy as np

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh


def _sod_l1(n=100):
    result, mesh, (rho, _u, _p) = cc.shock_tube(1, n)
    return cc.l1(cc.cell_areas(mesh), result.density[-1], rho)


def test_a_hllc_star_speed_sign(monkeypatch):
    assert _sod_l1() <= 1e-2
    monkeypatch.setattr(cf, "_star_speed", lambda num, den: -num / den)
    try:
        error = _sod_l1()
    except cf.CompressibleFlowPositivityError:
        return
    assert error > 1e-2


def test_b_limiter_ignored(monkeypatch, record_property):
    limited, mesh, (rho, _u, _p) = cc.shock_tube(3, 50)
    monkeypatch.setattr(cf._Scheme, "_limit", lambda self, w, raw: np.ones_like(w))
    try:
        free, _, _ = cc.shock_tube(3, 50)
    except cf.CompressibleFlowPositivityError:
        return
    area = cc.cell_areas(mesh)
    record_property("l1", [cc.l1(area, limited.density[-1], rho), cc.l1(area, free.density[-1], rho)])
    assert cc.l1(area, free.density[-1], rho) > cc.l1(area, limited.density[-1], rho)


def _subsonic_channel():
    mesh = rectangle_mesh(1.0, 0.2, 20, 4)
    mach, c = 0.5, float(np.sqrt(1.4))
    t0 = 1.0 + 0.2 * mach ** 2
    bc = {"left": cf.SubsonicInflow(total_pressure=t0 ** 3.5, total_temperature=t0, flow_direction=(1, 0)),
          "right": cf.SubsonicOutflow(pressure=1.0), "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                           initial_velocity=(mach * c, 0.0), initial_pressure=1.0,
                                           boundary_conditions=bc, end_time=0.05)
    return float(np.abs(result.pressure[-1] - 1.0).max())


def test_c_subsonic_inflow_normal_flipped(monkeypatch):
    assert _subsonic_channel() <= 1e-12
    real = cf._subsonic_inflow_ghost
    monkeypatch.setattr(cf, "_subsonic_inflow_ghost", lambda q, nn, cond, g, R: real(q, -nn, cond, g, R))
    assert _subsonic_channel() > 1e-6


def test_d_ssp_rk3_stage_weight(monkeypatch):
    monkeypatch.setattr(cf, "_stage_two_weight", lambda: 0.3)
    try:
        errors = [cc.vortex_run(n, "none")[2] for n in (16, 32)]
    except (cf.CompressibleFlowPositivityError, cf.CompressibleFlowCollapseError):      # the defect makes the flow break up: detected too
        return
    assert not np.log2(errors[0] / errors[1]) >= 1.8


def test_e_gamma_for_gamma_minus_one(monkeypatch):
    monkeypatch.setattr(cf, "_pressure", lambda rho, u, v, energy, g: g * (energy - 0.5 * rho * (u * u + v * v)))
    try:
        error = _sod_l1()
    except cf.CompressibleFlowPositivityError:
        return
    assert error > 1e-2


def test_f_carbuncle_sensor_off(monkeypatch, record_property):
    # registered as reported: the sensor flags no cell, so the run is pure HLLC
    remedy, speed = cc.quirk(nx=24, travel=0.5)
    monkeypatch.setattr(cf, "_shocked_cells", lambda geo, p, ghost_p: np.zeros(len(geo.area), dtype=bool))
    off, _ = cc.quirk(nx=24, travel=0.5)
    plain, _ = cc.quirk(nx=24, travel=0.5, carbuncle_remedy=False)
    record_property("remedy", float(np.abs(remedy.velocity[-1][:, 1]).max() / speed))
    record_property("sensor_off", float(np.abs(off.velocity[-1][:, 1]).max() / speed))
    assert np.array_equal(off.velocity, plain.velocity)


def test_extrapolated_inflow_is_counted():
    assert cc.lax_liu3(16).extrapolated_inflow_edge_stages > 0
    sod, _, _ = cc.shock_tube(1, 50)
    assert sod.extrapolated_inflow_edge_stages == 0


def test_clipped_subsonic_inflow_is_counted():
    mesh = rectangle_mesh(1.0, 0.2, 20, 4)
    bc = {"left": cf.SubsonicInflow(total_pressure=1.0, total_temperature=1.0, flow_direction=(1, 0)),
          "right": cf.SlipWall(), "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    # gas inside moving out through the inflow side at M = 0.5: the inflow speed is clipped at 0
    out = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                        initial_velocity=(-0.5 * np.sqrt(1.4), 0.0), initial_pressure=1.0,
                                        boundary_conditions=bc, end_time=0.01)
    assert out.clipped_inflow_edge_stages > 0
    m = 0.5
    t0 = 1.0 + 0.2 * m * m
    bc["left"] = cf.SubsonicInflow(total_pressure=t0 ** 3.5, total_temperature=t0, flow_direction=(1, 0))
    bc["right"] = cf.SubsonicOutflow(pressure=1.0)
    steady = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0,
                                           initial_velocity=(m * np.sqrt(1.4), 0.0), initial_pressure=1.0,
                                           boundary_conditions=bc, end_time=0.01)
    assert steady.clipped_inflow_edge_stages == 0


def test_periodic_match_across_a_rounding_tie():
    # the two first points sit on either side of 0.12345, a tie of 4-decimal rounding; their partners are 1e-13 away
    a = np.array([[0.12347, 0.0], [0.12345 + 1e-13, 0.0], [0.5, 0.0]])
    b = np.array([[0.12347, 0.0], [0.12345 - 1e-13, 0.0], [0.5, 0.0]])
    assert np.array_equal(cf._match(a, b, np.ones(3)), [0, 1, 2])
    assert np.array_equal(cf._match(a, b[[2, 0, 1]], np.ones(3)), [1, 2, 0])
    assert cf._match(a, b + [1e-8, 0.0], np.ones(3)) is None
    assert cf._match(a, b[[0, 0, 2]], np.ones(3)) is None
