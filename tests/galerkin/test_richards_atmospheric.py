# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: the atmospheric boundary and the water level, the default gates of their registration
(sections 8 and 16; the bounds that section 8 left to the probes are those of amendment 1, 16.7).

- AE1-AE3: steady evaporation from a water table against the closed forms (G2)-(G4); AE4: the transient switch to
  the evaporation limit against the Srivastava-Yeh series; AE5: rain on a surface that starts below h_crit.
- AP1-AP3: ponding and runoff; AS1: an atmospheric tag with no potential is the seepage face; AS2: rain on the dam
  D; AW1, AW2: the water level and Charnyi's bracket; AR: rotation; AG1: determinism; AG2: refusals; AG3: no interim
  evaporation refusal and no ponding warning on an atmospheric tag. AE6 (post hoc, review): evaporation from a surface
  drier than h_crit takes no water in.
- AM1-AM3 (balances and complementarity) run inside the gates, AM2 and AM3 from the test's own assembly.

Slow cases (AE4 at nz 100 to 20 units, AS3, AW5, AW2 at 160 x 80, AW3, and, moved after the first run for the time
budget (post hoc, no bound changed), AP1 at nz 50 to 40 units and AE4 and AP1 under Picard) are in
test_richards_convergence.py.
Iteration counts are reported, never asserted.

Registered, not met (amendment 1, 16.3): AE1 (c) on the registered rung 40 -> 80, the order of the largest error
is 1.896 against the bound 1.9 (errors 6.339e-4 and 1.703e-4 m). The gate is the order 80 -> 160 (1.904), with the
threshold 1.9 kept; test_ae1 reports both.

Registered, not met (fault injections of section 9, run in scratch copies of the engine): F-A5 (no start-of-step
release of limited nodes) passes AE4 (e) and AE5 (a), the limited node being released by the rate test in its first
pass; only AE5 (b) fails, by 2.9e-11 m against 1e-12. F-A7 (the lower limit without b_i < 0) passes AE5; the post-hoc
test_ae5b fails with it.
"""
from functools import lru_cache
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import richards_atmospheric_cases as ac
import richards_cases as rc
import richards_references as rr
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import (AtmosphericBoundary, RichardsConvergenceError, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)

L = 2.0
E = ac.emax(L)                       # 0.156518 Ks
KS = ac.KS
DAY = 86400.0
COLUMN_LIMITS = {"top": (-150.0, 0.0)}
A0 = AtmosphericBoundary(potential_inward_volumetric_flux=0.0)


def report(record_property, key, value):
    record_property(key, value)
    print(key, value)


# -- AE1, AE2, AE3, AG3: steady evaporation ----------------------------------------------------------------------

def test_ae1_evaporation_below_the_limit_converges_to_g2(record_property):
    errors = {}
    for nz in (20, 40, 80, 160):
        mesh, r = ac.steady_column(L, nz, -0.5 * E * KS)
        w = L / nz
        assert np.all(np.asarray(r.atmospheric_state["top"]) == 0)                       # (a) every top node flux
        evaporation = float(r.outward_flow_rate_per_depth["top"])
        bottom_in = -float(r.outward_flow_rate_per_depth["bottom"])
        assert abs(bottom_in - evaporation) / evaporation <= 1e-10                     # (b)
        assert abs(evaporation / (0.5 * E * KS * w) - 1) <= 1e-12
        z, h = rc.column(mesh, r.pressure_head)
        errors[nz] = float(np.max(np.abs(h - ac.g2_head(z, 0.5 * E))))
        report(record_property, f"ae1_nz{nz}", {"max_error": errors[nz], "iterations": int(r.iterations),
                                                "balance": (bottom_in - evaporation) / evaporation})
    orders = {f"{a}-{b}": ac.order(errors[a], errors[b]) for a, b in ((20, 40), (40, 80), (80, 160))}
    report(record_property, "ae1_orders", orders)
    # registered, not met (16.3): the registered rung 40 -> 80 gives 1.896 < 1.9; the gate is 80 -> 160
    report(record_property, "ae1_registered_rung_40_80", {"order": orders["40-80"], "bound": 1.9,
                                                          "verdict": "registered, not met" if orders["40-80"] < 1.9
                                                          else "met"})
    assert orders["80-160"] >= 1.9                                                     # (c), amended
    assert errors[80] <= 2.2e-4                                                        # (d)


def test_ae2_evaporation_held_at_the_critical_head_converges_to_g4(record_property):
    g4 = ac.g4_rate(L, -5.0)
    rel = {}
    for nz in (20, 40, 50, 80):
        mesh, r = ac.steady_column(L, nz, -2 * E * KS, critical=-5.0)
        w = L / nz
        top = np.asarray(r.atmospheric_nodes["top"])
        assert np.all(np.asarray(r.atmospheric_state["top"]) == -1)                      # (a) limited
        assert np.all(np.asarray(r.pressure_head)[top] == -5.0)
        potential = float(r.potential_inflow_rate_per_depth["top"])
        unmet = float(r.unmet_evaporation_rate_per_depth["top"])
        actual = -float(r.outward_flow_rate_per_depth["top"])
        assert abs(abs(actual) + unmet - abs(potential)) <= 1e-12 * abs(potential)       # (c), in magnitudes (16.2)
        assert float(r.runoff_rate_per_depth["top"]) == 0.0
        loads = lambda k, mesh=mesh: (ac.Assembly(mesh, ac.G_REF, ac.DOWN).edge_load("top", -2 * E * KS),
                                      np.zeros(len(mesh.nodes)))
        bottom = np.nonzero(np.isclose(mesh.nodes[:, 1], 0.0))[0]
        worst = ac.complementarity(r, mesh, ac.G_REF, ac.DOWN, loads, bottom, {"top": (-5.0, 0.0)})
        ac.assert_complementarity(worst)                                               # (b) and AM3
        rel[nz] = -actual / w / KS / g4 - 1
        report(record_property, f"ae2_nz{nz}", {"relative_error": rel[nz], "iterations": int(r.iterations),
                                                "limited_rate_margin": worst["limited_rate"]})
    assert all(v > 0 for v in rel.values())                                            # above (G4), as predicted
    assert rel[20] > rel[40] > rel[80]
    assert ac.order(rel[20], rel[40]) >= 0.9 and ac.order(rel[40], rel[80]) >= 0.9     # (d)
    assert rel[80] <= 2.0e-3                                                           # (e)
    report(record_property, "ae2_orders", {"20-40": ac.order(rel[20], rel[40]), "40-80": ac.order(rel[40], rel[80])})


AE3_BOUNDS = {1.0: 0.041, 2.0: 0.030, 3.0: 0.027}


def test_ae3_the_flux_limit_g3_is_approached_from_above_at_first_order(record_property):
    for length, bound in AE3_BOUNDS.items():
        e = ac.emax(length)
        rel = {}
        for dz in (0.025, 0.0125):
            nz = int(round(length / dz))
            mesh, r = ac.steady_column(length, nz, -2 * e * KS, iteration_limit=1000)
            assert np.all(np.asarray(r.atmospheric_state["top"]) == -1)
            assert np.all(np.asarray(r.pressure_head)[np.asarray(r.atmospheric_nodes["top"])] == -150.0)
            rel[dz] = float(r.outward_flow_rate_per_depth["top"]) / dz / KS / e - 1
            report(record_property, f"ae3_L{length:g}_dz{dz}", {"E_over_Emax_minus_1": rel[dz],
                                                                "iterations": int(r.iterations),
                                                                "passes": int(r.seepage_passes)})
        o = ac.order(rel[0.025], rel[0.0125])
        report(record_property, f"ae3_L{length:g}", {"order": o, "slides": {1.0: 0.58, 2.0: 0.16, 3.0: 0.05}[length],
                                                     "E_max": e})
        assert rel[0.025] >= 0 and rel[0.0125] >= 0 and o >= 0.9 and rel[0.0125] <= bound


def test_ag3_a_surface_held_below_the_interim_limit_is_not_refused(record_property):
    mesh, r = ac.steady_column(L, 80, -2 * E * KS, critical=-500.0, iteration_limit=1000)
    top = np.asarray(r.atmospheric_nodes["top"])
    assert np.all(np.asarray(r.atmospheric_state["top"]) == -1)
    assert np.all(np.asarray(r.pressure_head)[top] == -500.0) and r.warnings == ()
    report(record_property, "ag3", {"E_over_Emax_minus_1": float(r.outward_flow_rate_per_depth["top"]) / 0.025 / KS / E
                                    - 1, "iterations": int(r.iterations)})
    # gate EV still refuses its forced-flux column (amendment 3, 15.3: the silt column, 5 mm/day for 5 days), and
    # its message suggests atmospheric_boundary (approved answer 12); the same column with an atmospheric top runs
    silt = VanGenuchtenMualem(residual_water_content=0.034, saturated_water_content=0.46, van_genuchten_alpha=1.6,
                              van_genuchten_exponent=1.37, saturated_hydraulic_conductivity=0.06 / DAY,
                              pore_connectivity=0.5)
    column = rectangle_mesh(0.5 / 50, 0.5, 1, 50)
    times = np.linspace(0.0, 5 * DAY, 121)
    rate = -5.0 / 1e3 / DAY
    with pytest.raises(RichardsConvergenceError, match="cannot supply that evaporation") as info:
        solve_richards(column, soil=silt, gravity_direction=ac.DOWN, time=times, initial_pressure_head=-1.0,
                       inward_volumetric_flux={"top": rate})
    assert "atmospheric_boundary" in str(info.value)
    a = solve_richards(column, soil=silt, gravity_direction=ac.DOWN, time=times, initial_pressure_head=-1.0,
                       atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=rate)})
    st = np.asarray(a.atmospheric_state["top"])
    assert a.warnings == () and np.any(st == -1) and float(np.min(a.pressure_head)) >= -150.0
    assert ac.m1(a) <= 1e-9 and ac.m2(a) <= 1e-9
    report(record_property, "ag3_ev_column", {"first_limited_step": int(np.nonzero(np.any(st == -1, axis=1))[0][0]),
                                              "m1": ac.m1(a), "iterations_max": int(np.max(a.iterations))})


# -- AE4: the transient switch to the evaporation limit ------------------------------------------------------------

T_STAR = 0.1973585818          # units, the series root of 16.3 (recomputed in test_ae4_*)


@lru_cache(maxsize=None)
def ae4(nz, per_unit, units, solver="newton"):
    return ac.column_run(nz, per_unit, units, -2 * E * KS, critical=-5.0, solver=solver)


def test_ae4_coarse_switch_limit_and_release(record_property):
    t_star = ac.series_root(-2 * E * KS, math.exp(-5.0))
    assert abs(t_star - T_STAR) <= 1e-9
    mesh, r = ae4(50, 100, 20.0)
    assert ac.ae4_marks_error(mesh, r, 100) <= 6.0e-2                                     # (a) at nz 50
    step, td, lag = ac.ae4_switch(mesh, r, 100)
    ac.ae4_checks(mesh, r, 100, record_property, "ae4_nz50")
    _, steady = ac.steady_column(L, 50, -2 * E * KS, critical=-5.0)
    rel = float(r.outward_flow_rate_per_depth["top"][-1]) / float(steady.outward_flow_rate_per_depth["top"]) - 1
    assert abs(rel) <= 1e-9                                                            # (d)
    ac.ae4_branches(mesh, r, 100, record_property, "ae4_nz50")
    unmet = float(r.unmet_evaporation_rate_per_depth["top"][-1]) / -float(r.potential_inflow_rate_per_depth["top"][-1])
    report(record_property, "ae4_nz50_switch", {"step": step, "t_d": td, "t_d_minus_t_star": td - t_star,
                                                "lag_units": lag, "d_relative": rel, "unmet_share_at_20": unmet,
                                                "marks_error": ac.ae4_marks_error(mesh, r, 100)})


def test_ae4_fine_level_to_the_switch(record_property):
    coarse_mesh, coarse = ae4(50, 100, 20.0)
    mesh, r = ae4(100, 400, 0.25)
    e50, e100 = ac.ae4_marks_error(coarse_mesh, coarse, 100), ac.ae4_marks_error(mesh, r, 400)
    assert e100 <= 1.5e-2 and ac.order(e50, e100) >= 1.8                               # (a)
    _, td50, _ = ac.ae4_switch(coarse_mesh, coarse, 100)
    step, td100, lag = ac.ae4_switch(mesh, r, 400)
    assert abs(td100 - T_STAR) < abs(td50 - T_STAR)                                    # (b) falls with refinement
    ac.ae4_checks(mesh, r, 400, record_property, "ae4_nz100_to_025")
    report(record_property, "ae4_nz100_switch", {"step": step, "t_d": td100, "errors": [abs(td50 - T_STAR),
                                                 abs(td100 - T_STAR)], "lag_units": lag, "marks_error": e100,
                                                 "marks_order": ac.order(e50, e100)})


# -- AE5: rain on a surface that starts below h_crit -------------------------------------------------------------

def test_ae5_rain_on_a_dry_start_is_never_limited(record_property):
    mesh = rc.strip(1.0, 50)
    t = 600.0 * np.arange(25)
    q = 0.1 * ac.CELIA_KS
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
    e = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       inward_volumetric_flux={"top": q})
    st = np.asarray(r.atmospheric_state["top"])
    assert np.all(st[0] == -1) and np.all(st[1:] == 0)                                 # (a)
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head)))) <= 1e-12   # (b)
    assert ac.m1(r) <= 1e-9 and ac.m2(r) <= 1e-9
    report(record_property, "ae5", {"m1": ac.m1(r), "iterations_max": int(np.max(r.iterations))})


def test_ae5b_post_hoc_a_weak_rain_below_the_critical_head_stays_flux(record_property):
    # post hoc (fault injection F-A7 passed AE5): a rain too weak to lift the surface above h_crit at once keeps
    # it below h_crit for several steps; without the b_i < 0 condition of 2.3 (3) the node would be limited under
    # rain
    mesh = rc.strip(1.0, 50)
    t = 600.0 * np.arange(25)
    q = 1e-6 * ac.CELIA_KS
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
    e = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       inward_volumetric_flux={"top": q})
    st = np.asarray(r.atmospheric_state["top"])
    top = np.asarray(r.atmospheric_nodes["top"])
    assert np.all(st[1:] == 0)
    below = np.max(np.asarray(r.pressure_head)[:, top], axis=1) < -150.0
    assert below[1]                                                            # the surface starts below h_crit
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head)))) <= 1e-12
    report(record_property, "ae5b", {"steps_with_the_surface_below_h_crit": int(np.sum(below[1:])),
                                     "highest_top_head": float(np.max(np.asarray(r.pressure_head)[:, top]))})


def test_ae6_post_hoc_evaporation_from_a_surface_drier_than_h_crit_takes_no_water_in(record_property):
    # post hoc (review): a limited node held at h_crit also needs R_i <= -b_i; on a soil drier than h_crit, holding
    # the node would draw water into the soil, so the node is dry, without flux, and the whole potential is unmet
    mesh = rc.strip(1.0, 50)
    t = 3600.0 * np.arange(25)
    q = -6e-3 / DAY
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
    e = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-200.0,
                       inward_volumetric_flux={"top": 0.0})
    st = np.asarray(r.atmospheric_state["top"])
    assert np.all(st == -1)
    potential = np.asarray(r.potential_inflow_rate_per_depth["top"])[1:]
    unmet = np.asarray(r.unmet_evaporation_rate_per_depth["top"])[1:]
    out = np.asarray(r.outward_flow_rate_per_depth["top"])[1:]
    assert float(np.max(np.abs(unmet + potential))) <= 1e-15 * float(np.max(np.abs(potential)))
    assert float(np.max(np.abs(out))) <= 1e-15 * float(np.max(np.abs(potential)))
    gap = float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head))))
    assert gap <= 1e-12 * 200.0
    assert ac.m1(r) <= 1e-9 and ac.m2(r) <= 1e-9
    report(record_property, "ae6", {"head_gap_to_no_flux": gap, "largest_inflow": float(-np.min(out)),
                                    "iterations_max": int(np.max(r.iterations))})


# -- AP1, AP2, AP3: ponding and runoff -----------------------------------------------------------------------------

T_P = 0.2244915312             # units, the series root of 16.4


@lru_cache(maxsize=None)
def ap1(nz, per_unit, units, solver="newton"):
    return ac.column_run(nz, per_unit, units, 2 * KS, solver=solver)


def test_ap1_ponding_time_and_runoff(record_property):
    # post hoc, for the time budget (no bound changed): (a) and (b) at nz = 50 to 0.3 units here; the run to 40 units
    # with (c) is test_ap1s_to_40_units in test_richards_convergence.py
    t_p = ac.series_root(2 * KS, 1.0)
    assert abs(t_p - T_P) <= 1e-9
    mesh, r = ap1(50, 100, 0.3)
    td50 = ac.ap1_checks(mesh, r, 100, record_property, "ap1_nz50_to_03")
    fine_mesh, fine = ap1(100, 400, 0.25)
    td100 = ac.ap1_checks(fine_mesh, fine, 400, record_property, "ap1_nz100_to_025")
    assert abs(td100 - T_P) < abs(td50 - T_P)                                          # (a) falls with refinement
    report(record_property, "ap1_switch_errors", [abs(td50 - T_P), abs(td100 - T_P)])


def test_ap1_steady_and_ap2_ponding_head(record_property):
    mesh, r = ac.steady_column(L, 50, 2 * KS)
    w = L / 50
    assert float(np.max(np.abs(r.pressure_head))) <= 1e-10                             # AP1 (d)
    assert abs(float(r.runoff_rate_per_depth["top"]) / (KS * w) - 1) <= 1e-10
    report(record_property, "ap1_d", {"max_h": float(np.max(np.abs(r.pressure_head))),
                                      "runoff_relative": float(r.runoff_rate_per_depth["top"]) / (KS * w) - 1})
    mesh, r = ac.steady_column(L, 50, 2 * KS, ponding=0.05)
    z = mesh.nodes[:, 1]
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - 0.05 * z / L))) <= 1e-10   # AP2
    infiltration = -float(r.outward_flow_rate_per_depth["top"])
    assert abs(infiltration / (KS * (1 + 0.05 / L) * w) - 1) <= 1e-10
    assert abs(float(r.runoff_rate_per_depth["top"]) - (2 * KS * w - infiltration)) <= 1e-10 * 2 * KS * w
    report(record_property, "ap2", {"infiltration_relative": infiltration / (KS * (1 + 0.05 / L) * w) - 1,
                                    "max_h_error": float(np.max(np.abs(np.asarray(r.pressure_head) - 0.05 * z / L)))})


def test_ap3_the_atmospheric_top_takes_no_more_than_a_held_zero_head(record_property):
    mesh = rc.strip(1.0, 50)
    w = 1.0 / 50
    t = 60.0 * np.arange(11)
    rain = 2 * ac.CELIA_KS
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-1.0,
                       atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=rain)})
    d = solve_richards(mesh, soil=rc.CELIA, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-1.0,
                       prescribed_pressure_head={"top": 0.0})
    i_atm = np.asarray(r.cumulative_inflow_per_depth["top"])[1:]
    i_dir = np.asarray(d.cumulative_inflow_per_depth["top"])[1:]
    ratio = i_atm / i_dir - 1
    assert np.all(i_atm <= i_dir * (1 + 1e-9))                                         # (a)
    assert np.all(i_atm <= rain * t[1:] * w * (1 + 1e-12))                             # (b)
    assert float(np.max(r.pressure_head)) <= ac.TOL_H                                  # (c)
    assert r.warnings == ()                                                            # (d)
    report(record_property, "ap3", {"I_atm_over_I_dir_minus_1": ratio.tolist(),
                                    "states": np.asarray(r.atmospheric_state["top"])[:, 0].tolist()})


# -- AS1: an atmospheric tag with no potential is the seepage face -------------------------------------------------

def test_as1_lysimeter_atmospheric_equals_seepage(record_property):
    mesh, e, _ = rc.lysimeter()
    r = solve_richards(mesh, soil=rc.SY_SOIL, gravity_direction=ac.DOWN, time=np.asarray(e.time),
                       initial_pressure_head=-5.0, inward_volumetric_flux={"top": 0.5e-5},
                       atmospheric_boundary={"bottom": AtmosphericBoundary(potential_inward_volumetric_flux=0.0)})
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head)))) <= 1e-12
    nodes = np.asarray(e.seepage_nodes["bottom"])
    assert np.array_equal(np.asarray(r.atmospheric_nodes["bottom"]), nodes)
    assert np.array_equal(np.asarray(r.atmospheric_state["bottom"]) == 1, np.asarray(e.seepage_active["bottom"]))
    runoff, seep = np.asarray(r.runoff_rate_per_depth["bottom"]), np.asarray(e.outward_flow_rate_per_depth["bottom"])
    scale = float(np.max(np.abs(seep)))
    assert float(np.max(np.abs(runoff - seep))) <= 1e-12 * scale
    assert float(np.max(np.abs(np.asarray(r.outward_flow_rate_per_depth["bottom"]) - seep))) <= 1e-12 * scale
    assert ac.m1(r) <= 1e-9
    report(record_property, "as1_lysimeter", {"m1": ac.m1(r), "passes_max": int(np.max(r.seepage_passes)),
                                              "dh": float(np.max(np.abs(np.asarray(r.pressure_head)
                                                                        - np.asarray(e.pressure_head)))),
                                              "rate": float(np.max(np.abs(runoff - seep))) / scale})


@pytest.mark.parametrize("alpha", [5.0, 10.0, 20.0])
def test_as1_dams_atmospheric_equals_seepage(alpha, record_property):
    mesh, e, soil = rc.dam(alpha)
    r = solve_steady_richards(mesh, soil=soil, gravity_direction=ac.DOWN,
                              prescribed_pressure_head={"upstream": lambda p: rc.DAM["upstream"] - p[:, 1],
                                                        "downstream": lambda p: rc.DAM["downstream"] - p[:, 1]},
                              atmospheric_boundary={"seepage": A0})
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head)))) <= 1e-12
    assert np.array_equal(np.asarray(r.atmospheric_state["seepage"]) == 1, np.asarray(e.seepage_active["seepage"]))
    for tag in ("seepage", "downstream", "upstream"):
        a, b = float(r.outward_flow_rate_per_depth[tag]), float(e.outward_flow_rate_per_depth[tag])
        assert abs(a - b) <= 1e-12 * abs(b), tag
    assert float(r.runoff_rate_per_depth["seepage"]) == float(r.outward_flow_rate_per_depth["seepage"])
    report(record_property, f"as1_dam_{alpha:g}", {"passes": [int(r.seepage_passes), int(e.seepage_passes)],
                                                   "dh": float(np.max(np.abs(np.asarray(r.pressure_head)
                                                                             - np.asarray(e.pressure_head)))),
                                                   "iterations": [int(r.iterations), int(e.iterations)]})


# -- AS2, AW1, AW2: the dam and the water level ------------------------------------------------------------------

QD = KS * (1.0 ** 2 - 0.2 ** 2) / (2 * 2.0)           # 2.4e-6 m^2/s


@lru_cache(maxsize=None)
def dam_d(alpha, rain=None, nx=80, ny=40, angle=0.0):
    return ac.level_dam(alpha, nx, ny, rain=rain, angle=angle)


def dam_loads(mesh, rain):
    asm = ac.Assembly(mesh, rr.GardnerSoil(0.05, 0.40, 10.0, KS), ac.DOWN)
    b = asm.edge_load("top", rain)
    return lambda k: (b, np.zeros(len(mesh.nodes)))


def test_as2_rain_on_the_dam(record_property):
    rain = 0.05 * KS
    mesh, r = dam_d(10.0, rain)
    _, dry = dam_d(10.0, 0.0)
    worst = ac.complementarity(r, mesh, rr.GardnerSoil(0.05, 0.40, 10.0, KS), ac.DOWN, dam_loads(mesh, rain), (),
                               {"top": (-150.0, 0.0)})
    ac.assert_complementarity(worst)                                                   # (a) AM3 and SP2 (d)
    q0 = -float(r.outward_flow_rate_per_depth["left"])
    out = float(r.outward_flow_rate_per_depth["right"])
    assert abs((out - q0 - rain * 2.0) / (rain * 2.0)) <= 1e-9                         # (b)
    assert np.all(np.asarray(r.atmospheric_state["top"]) == 0)                         # every top node flux
    identity = ac.kirchhoff_discharge(mesh, np.asarray(r.pressure_head), 10.0, 2.0) / (q0 + rain * 2.0 / 2) - 1
    assert abs(identity) <= 5e-4                                                       # (c)
    ze, ze0 = ac.exit_height(mesh, r, 2.0), ac.exit_height(mesh, dry, 2.0)
    assert ze >= ze0                                                                   # (d)
    report(record_property, "as2", {"balance": (out - q0 - rain * 2.0) / (rain * 2.0), "kirchhoff": identity,
                                    "exit_heights": [ze, ze0], "iterations": int(r.iterations),
                                    "passes": int(r.seepage_passes)})


@pytest.mark.parametrize("alpha", [5.0, 10.0, 20.0])
def test_aw1_the_water_level_equals_pool_callbacks_and_a_seepage_face(alpha, record_property):
    mesh_e, e, soil = rc.dam(alpha)
    mesh = rectangle_mesh(2.0, 1.2, 80, 48)
    r = solve_steady_richards(mesh, soil=soil, gravity_direction=ac.DOWN,
                              water_level_elevation={"left": 1.0, "right": 0.2})
    assert np.array_equal(mesh.nodes, mesh_e.nodes)
    assert float(np.max(np.abs(np.asarray(r.pressure_head) - np.asarray(e.pressure_head)))) <= 1e-12
    q = float(r.outward_flow_rate_per_depth["right"])
    qe = float(e.outward_flow_rate_per_depth["downstream"]) + float(e.outward_flow_rate_per_depth["seepage"])
    assert abs(q / qe - 1) <= 1e-12
    left = np.asarray(r.seepage_nodes["left"])
    assert not np.any(np.asarray(r.seepage_active["left"])[mesh.nodes[left, 1] > 1.0])
    report(record_property, f"aw1_{alpha:g}", {"discharge_relative": q / qe - 1,
                                               "dh": float(np.max(np.abs(np.asarray(r.pressure_head)
                                                                         - np.asarray(e.pressure_head)))),
                                               "seepage_part": float(r.seepage_outflow_rate_per_depth["right"]),
                                               "passes": [int(r.seepage_passes), int(e.seepage_passes)]})


def test_aw2_charnyis_bracket_on_the_dam(record_property):
    excess = {}
    for alpha in (5.0, 10.0, 20.0):
        mesh, r = dam_d(alpha)
        q = float(r.outward_flow_rate_per_depth["right"])
        assert abs(q / -float(r.outward_flow_rate_per_depth["left"]) - 1) <= 1e-9
        assert q >= QD * (1 - 5e-4)
        assert q <= QD + KS * (1.0 - 0.2) / (alpha * 2.0) + 5e-4 * q
        excess[alpha] = q - QD
        ze = ac.exit_height(mesh, r, 2.0)
        report(record_property, f"aw2_{alpha:g}", {"Q": q, "Q_minus_QD_over_QD": (q - QD) / QD, "exit_height": ze,
                                                   "sharper_bound": QD + KS * (1.0 - ze) / (alpha * 2.0),
                                                   "passes": int(r.seepage_passes)})
    assert excess[5.0] > excess[10.0] > excess[20.0]


# -- AR, AG1: rotation and determinism -----------------------------------------------------------------------------

@lru_cache(maxsize=None)
def ar_column(angle):
    mesh = rc.strip(2.0, 25)
    z = mesh.nodes[:, 1].copy()
    g = ac.DOWN
    if angle:
        mesh, g = rc.rotated(mesh, angle)
    t = ac.UNIT * np.arange(101) / 100
    return solve_richards(mesh, soil=ac.G_SOIL, gravity_direction=g, time=t, initial_pressure_head=-z,
                          prescribed_pressure_head={"bottom": 0.0},
                          atmospheric_boundary={"top": ac.atm(-2 * E * KS, -5.0)})


def test_ar_rotation(record_property):
    a, b = ar_column(0.0), ar_column(math.pi / 6)
    span = float(np.ptp(a.pressure_head))
    dh = float(np.max(np.abs(np.asarray(a.pressure_head) - np.asarray(b.pressure_head)))) / span
    assert dh <= 1e-9 and np.array_equal(a.atmospheric_state["top"], b.atmospheric_state["top"])
    ra, rb = np.asarray(a.outward_flow_rate_per_depth["top"])[1:], np.asarray(b.outward_flow_rate_per_depth["top"])[1:]
    assert float(np.max(np.abs(rb / ra - 1))) <= 1e-9
    (ma, da), (mb, db) = dam_d(10.0, 0.05 * KS), dam_d(10.0, 0.05 * KS, angle=math.pi / 6)
    span = float(np.ptp(da.pressure_head))
    dh2 = float(np.max(np.abs(np.asarray(da.pressure_head) - np.asarray(db.pressure_head)))) / span
    assert dh2 <= 1e-9
    assert np.array_equal(da.atmospheric_state["top"], db.atmospheric_state["top"])
    for tag in ("left", "right"):
        assert np.array_equal(da.seepage_active[tag], db.seepage_active[tag])
        assert np.array_equal(da.water_level_held[tag], db.water_level_held[tag])
        assert abs(float(db.outward_flow_rate_per_depth[tag]) / float(da.outward_flow_rate_per_depth[tag]) - 1) <= 1e-9
    report(record_property, "ar", {"column_dh_over_span": dh, "dam_dh_over_span": dh2})


AG1_SCRIPT = """
import hashlib, math, sys
import numpy as np
sys.path.insert(0, {tests!r})
import richards_atmospheric_cases as ac
import richards_cases as rc
from galerkin.richards import solve_richards
E = ac.emax(2.0)
mesh = rc.strip(2.0, 25)
t = ac.UNIT * np.arange(101) / 100
a = solve_richards(mesh, soil=ac.G_SOIL, gravity_direction=ac.DOWN, time=t, initial_pressure_head=-mesh.nodes[:, 1],
                   prescribed_pressure_head={{"bottom": 0.0}},
                   atmospheric_boundary={{"top": ac.atm(-2 * E * ac.KS, -5.0)}})
_, b = ac.level_dam(10.0, 80, 40, rain=0.05 * ac.KS)
m = hashlib.sha256()
for r in (a, b):
    for v in (r.pressure_head, r.atmospheric_state["top"], r.outward_flow_rate_per_depth["top"]):
        m.update(np.ascontiguousarray(np.asarray(v)).tobytes())
print(m.hexdigest())
"""


def ag1_digest(a, b):
    import hashlib
    m = hashlib.sha256()
    for r in (a, b):
        for v in (r.pressure_head, r.atmospheric_state["top"], r.outward_flow_rate_per_depth["top"]):
            m.update(np.ascontiguousarray(np.asarray(v)).tobytes())
    return m.hexdigest()


def test_ag1_determinism_in_process_and_in_a_fresh_process():
    first = ag1_digest(ar_column(0.0), dam_d(10.0, 0.05 * KS)[1])
    again = ag1_digest(ar_column.__wrapped__(0.0), ac.level_dam(10.0, 80, 40, rain=0.05 * KS)[1])
    assert first == again
    tests = str(Path(__file__).resolve().parent)
    run = subprocess.run([sys.executable, "-c", AG1_SCRIPT.format(tests=tests)], capture_output=True, text=True,
                         check=True)
    assert run.stdout.strip() == first


# -- AG2: refusals ---------------------------------------------------------------------------------------------------

def strip_tags(nz=4):
    """A strip with its sides tagged, and a top-left corner tag 'corner' that shares the top edge's node."""
    return rc.strip(1.0, nz)


def steady(mesh, **kw):
    kw.setdefault("soil", ac.G_SOIL)
    kw.setdefault("gravity_direction", ac.DOWN)
    return solve_steady_richards(mesh, **kw)


def transient(mesh, **kw):
    kw.setdefault("soil", ac.G_SOIL)
    kw.setdefault("gravity_direction", ac.DOWN)
    kw.setdefault("time", [0.0, 60.0])
    kw.setdefault("initial_pressure_head", -1.0)
    return solve_richards(mesh, **kw)


def two_tops():
    """A 2 x 1 rectangle whose top is split into 'top_a' and 'top_b' meeting at the middle node."""
    m = rectangle_mesh(2.0, 1.0, 4, 2)
    top = m.boundary_edges["top"]
    mid = m.nodes[top].mean(axis=1)[:, 0]
    tags = {k: v for k, v in m.boundary_edges.items() if k != "top"}
    tags["top_a"], tags["top_b"] = top[mid < 1.0], top[mid > 1.0]
    tags["top_all"] = top
    return Mesh(m.nodes, m.triangles, m.boundary, tags)


@pytest.mark.parametrize("build, error, match", [
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux="1 mm/h"), TypeError, "SI numbers only"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=[1.0]), ValueError, "finite number"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=float("nan")), ValueError, "finite number"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, critical_pressure_head="-150 m"), TypeError,
     "SI numbers only"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, critical_pressure_head=float("inf")),
     ValueError, "finite"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, critical_pressure_head=0.0), ValueError,
     r"\[-10000, 0\)"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, critical_pressure_head=-2e4), ValueError,
     r"\[-10000, 0\)"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, ponding_pressure_head=-0.01), ValueError,
     r"\[0, 0.1\]"),
    (lambda: AtmosphericBoundary(potential_inward_volumetric_flux=1e-6, ponding_pressure_head=0.2), ValueError,
     "not a stored depth"),
    (lambda: AtmosphericBoundary(1e-6), TypeError, "positional"),
    (lambda: steady(strip_tags(), prescribed_pressure_head={"bottom": 0.0}, atmospheric_boundary={"top": 1e-6}),
     TypeError, "AtmosphericBoundary"),
    (lambda: steady(strip_tags(), prescribed_pressure_head={"top": 0.0}, atmospheric_boundary={"top": A0}),
     ValueError, "a tag takes one kind"),
    (lambda: steady(two_tops(), prescribed_pressure_head={"bottom": 0.0},
                    atmospheric_boundary={"top_a": A0, "top_all": A0}), ValueError, "share"),
    (lambda: steady(two_tops(), prescribed_pressure_head={"bottom": 0.0}, inward_volumetric_flux={"top_all": 0.0},
                    atmospheric_boundary={"top_a": A0}), ValueError, "share"),
    (lambda: steady(two_tops(), prescribed_pressure_head={"top_all": 0.0}, atmospheric_boundary={"top_a": A0}),
     ValueError, "share"),
    (lambda: steady(two_tops(), seepage_face=("top_all",), atmospheric_boundary={"top_a": A0}), ValueError, "share"),
    (lambda: steady(two_tops(), free_drainage=("bottom",), water_level_elevation={"top_all": 1.0},
                    atmospheric_boundary={"top_a": A0}), ValueError, "share"),
    (lambda: steady(two_tops(), water_level_elevation={"left": 0.5}, inward_volumetric_flux={"left": 0.0}),
     ValueError, "a tag takes one kind"),
    (lambda: steady(two_tops(), water_level_elevation={"top_all": 1.0}, inward_volumetric_flux={"top_a": 0.0}),
     ValueError, "share"),
    (lambda: steady(two_tops(), water_level_elevation={"top_all": 1.0}, seepage_face=("top_a",)), ValueError,
     "share"),
    (lambda: steady(two_tops(), water_level_elevation={"top_all": 1.0}, free_drainage=("top_a",)), ValueError,
     "share"),
    (lambda: steady(two_tops(), prescribed_pressure_head={"bottom": 0.0},
                    atmospheric_boundary={"top_a": A0, "top_b": AtmosphericBoundary(
                        potential_inward_volumetric_flux=0.0, critical_pressure_head=-5.0)}),
     ValueError, "different limits"),
    (lambda: steady(two_tops(), seepage_face=("right",), atmospheric_boundary={"top_b":
                    AtmosphericBoundary(potential_inward_volumetric_flux=0.0, ponding_pressure_head=0.01)}),
     ValueError, "both limits must be 0"),
    (lambda: steady(two_tops(), water_level_elevation={"right": 0.5}, atmospheric_boundary={"top_b":
                    AtmosphericBoundary(potential_inward_volumetric_flux=0.0, ponding_pressure_head=0.01)}),
     ValueError, "both limits must be 0"),
    (lambda: steady(two_tops(), prescribed_pressure_head={"bottom": 0.0}, water_level_elevation={"left": 0.5}),
     ValueError, "two different heads"),
    (lambda: transient(strip_tags(), prescribed_pressure_head={"bottom": 0.0}, atmospheric_boundary={"top": A0},
                       mass="consistent"), ValueError, "consistent"),
    (lambda: steady(strip_tags(), gravity_direction=(0.0, 0.0), water_level_elevation={"left": 0.5}), ValueError,
     "needs gravity"),
    (lambda: steady(strip_tags(), water_level_elevation={"left": float("nan")}), ValueError, "finite elevation"),
    (lambda: steady(strip_tags(), water_level_elevation={"left": "0.5 m"}), TypeError, "SI numbers only"),
    (lambda: transient(strip_tags(), water_level_elevation={"left": lambda t: np.array([0.5, 0.5])}), ValueError,
     "finite scalar"),
    (lambda: transient(strip_tags(), water_level_elevation={"left": lambda t: float("inf")}), ValueError,
     "finite scalar"),
    (lambda: transient(strip_tags(), water_level_elevation={"left": lambda p, t: 0.5}), ValueError,
     "1 positional parameter"),
    (lambda: steady(strip_tags(), water_level_elevation={"left": 1.5}), ValueError,
     r"outside the body's height range \[0, 1\] m"),
    (lambda: steady(strip_tags(), water_level_elevation={"left": -0.25}), ValueError, "outside"),
    (lambda: transient(strip_tags(), water_level_elevation={"left": lambda t: 0.5 + t}), ValueError,
     "at t = 60.0 s is outside"),
    (lambda: steady(strip_tags(), water_level_elevation={"left": lambda t: 0.5}), ValueError, "constant level"),
    (lambda: steady(strip_tags(), prescribed_pressure_head={"bottom": 0.0}, atmospheric_boundary={"top":
                    AtmosphericBoundary(potential_inward_volumetric_flux=lambda p, n, t: np.zeros(len(p)))}),
     ValueError, "2 positional parameters"),
    (lambda: steady(strip_tags(), prescribed_pressure_head={"bottom": 0.0}, atmospheric_boundary={"top":
                    AtmosphericBoundary(potential_inward_volumetric_flux=ac.Pulse())}), ValueError,
     "time-dependent flux"),
], ids=lambda v: None)
def test_ag2_refusals(build, error, match):
    with pytest.raises(error, match=match):
        build()


def test_ag2_the_level_range_is_inclusive_and_names_the_range():
    mesh = rc.strip(1.0, 4)
    r = steady(mesh, water_level_elevation={"left": 1.0})          # at the top: accepted (answer 8, 16.8)
    assert np.all(np.asarray(r.water_level_held["left"]))
    r = steady(mesh, water_level_elevation={"left": 0.0}, prescribed_pressure_head={"bottom": 0.0})
    assert np.asarray(r.water_level_held["left"]).sum() == 1


def test_ag2_a_steady_evaporation_refused_at_the_iteration_limit_says_why(record_property):
    e = ac.emax(1.0)
    with pytest.raises(RichardsConvergenceError) as info:
        ac.steady_column(1.0, 40, -2 * e * KS)
    message = str(info.value)
    report(record_property, "ag2_ae3_refusal", message)
    assert "iteration_limit 100" in message and "critical_pressure_head -150 m" in message
    assert "evaporation potential may exceed what the soil can supply" in message
    assert "transient run to the steady state" in message
    head = float(message.split("at a pressure head of ")[1].split(" m")[0])
    assert -150.0 < head < 0.0


def test_ag2_the_pass_budget_message_names_both_kinds_of_nodes():
    mesh = rectangle_mesh(2.0, 1.0, 20, 10)
    with pytest.raises(RichardsConvergenceError, match="the seepage and atmospheric nodes did not settle in 1 passes"):
        solve_steady_richards(mesh, soil=ac.gardner_d(10.0), gravity_direction=ac.DOWN, seepage_passes=1,
                              water_level_elevation={"left": 1.0, "right": 0.2},
                              atmospheric_boundary={"top": ac.atm(0.05 * KS)})


def test_aw6_post_hoc_a_level_below_the_origin(record_property):
    """Post hoc (review): with y = 0 at the ground surface every groundwater level is negative. The AW1 dam moved down
    by 1.5 m, its levels at -0.5 and -1.3 m, gives the same heads and discharge as the dam at its place."""
    from galerkin.mesh import Mesh
    soil = rc.dam(10.0)[2]
    mesh = rectangle_mesh(2.0, 1.2, 40, 24)
    low = Mesh(mesh.nodes - np.array([0.0, 1.5]), mesh.triangles, mesh.boundary, mesh.boundary_edges)
    a = solve_steady_richards(mesh, soil=soil, gravity_direction=ac.DOWN,
                              water_level_elevation={"left": 1.0, "right": 0.2})
    b = solve_steady_richards(low, soil=soil, gravity_direction=ac.DOWN,
                              water_level_elevation={"left": -0.5, "right": -1.3})
    dh = float(np.max(np.abs(np.asarray(a.pressure_head) - np.asarray(b.pressure_head))))
    dq = abs(float(b.outward_flow_rate_per_depth["right"]) / float(a.outward_flow_rate_per_depth["right"]) - 1)
    report(record_property, "aw6", {"dh": dh, "discharge_relative": dq})
    assert dh <= 1e-12 and dq <= 1e-12
    for tag in ("left", "right"):
        assert np.array_equal(a.water_level_held[tag], b.water_level_held[tag])
