# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards3d: the default gates of its registration (written 2026-12-24 before any engine code, with
amendment 1; the study openphysics-galerkin-richards3d).

Exact states (EX1, EX2, EX2T, EX2R, EX3), the face and time rules (FX), the saturated limits against the 3D heat
solvers (SAT1, SAT2), the totals naming (PD), the Tracy-type 3D closed forms (TRS, TRSj, TRT, TRTt) and Philip's
point source (PH), 3D against the 2D engine (EQS, EQL, EQT, CEL, MON, MON2, N1), columns (SY, LAY, LAYW, SP1), the
3D dam (SPX, SP3), the balances (M1, M2, BAL), rotation (ROT), determinism (G1) and the refusals (G2). Bounds are
the registered ones; measured values are printed and recorded with record_property. Iteration counts are printed,
never asserted. The references are checked in test_richards3d_references.py (REF), the fault injections are in
test_richards3d_injections.py and the slow gates (TRSs, TRTs, PHs, SP3s) in test_richards3d_convergence.py. The 2D
engine's own suite (tests/galerkin/test_richards*.py) is unchanged (NR).

Registered, not met or not decidable, listed in docs/validation/registered-not-met.md: BAL on EX3, whose only tag
carries a rounding-sized rate at rest, so the balance ratio is that rounding over itself (not decidable).
"""
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import richards3d_cases as c
import richards3d_references as r3
import richards_cases as rc
import richards_references as rr
from galerkin import richards, richards3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.richards3d import (ExponentialGardner, RichardsConvergenceError, VanGenuchtenMualem,
                                 solve_richards_3d, solve_steady_richards_3d)
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

HERE = Path(__file__).parent


def report(record_property, name, value):
    record_property(name, value)
    print(f"{name}: {value}")


def iterations(record_property, name, result):
    its = np.asarray(result.iterations)
    value = int(its) if its.ndim == 0 else {"mean": float(its[1:].mean()), "max": int(its.max())}
    report(record_property, f"{name}_iterations", value)


def balanced(record_property, name, result):
    """BAL: the steady balance of every steady gate run."""
    report(record_property, f"bal_{name}", float(result.balance_residual))
    assert abs(result.balance_residual) <= 1e-9


def order(a, b, ratio=2.0):
    return math.log(a / b) / math.log(ratio)


# ------------------------------------------------------------------------------------------------ EX1
EX1_CASES = [(soil, g, solver) for soil in ("celia", "clay", "two regions")
             for g in ("vertical", "tilted") for solver in ("newton", "picard")]


@pytest.mark.parametrize("soil, gravity, solver", EX1_CASES)
def test_ex1_a_closed_box_at_rest_stays_at_rest(soil, gravity, solver, record_property):
    g = c.DOWN if gravity == "vertical" else c.tilted_gravity()
    mesh, r, h0 = c.rest(soil, g, solver)
    drift = float(np.max(np.abs(r.pressure_head - h0)))
    report(record_property, f"ex1_{soil}_{gravity}_{solver}", {"max_drift_m": drift,
                                                               "largest_substeps": int(np.max(r.substeps))})
    iterations(record_property, f"ex1_{soil}_{gravity}_{solver}", r)
    assert np.all(np.asarray(r.substeps)[1:] == 1) and drift <= 1e-12


# ------------------------------------------------------------------------------------------------ EX2, EX2T, EX2R, EX3
def test_ex2_unit_gradient_steady(record_property):
    out = {}
    for label, guess in (("default guess", None), ("from -1 m", -1.0)):
        mesh, r = c.unit_gradient(guess)
        error = float(np.max(np.abs(np.asarray(r.pressure_head) - math.log(0.5))))
        q = r.outward_flow_rate
        out[label] = {"max_error_m": error, "outflow_over_inflow_minus_1": abs(q["z0"] / -q["z1"] - 1),
                      "iterations": int(r.iterations)}
        balanced(record_property, f"ex2_{label}", r)
    report(record_property, "ex2", out)
    decides = out["from -1 m"]                                # amendment 1 (1): the run from -1 m decides
    assert decides["max_error_m"] <= 1e-10 and decides["outflow_over_inflow_minus_1"] <= 1e-12


def test_ex2t_unit_gradient_transient(record_property):
    mesh, r = c.unit_gradient_transient()
    error = float(np.max(np.abs(np.asarray(r.pressure_head[-1]) - math.log(0.5))))
    q = r.outward_flow_rate
    ratio = abs(q["z0"][-1] / -q["z1"][-1] - 1)
    report(record_property, "ex2t", {"final_max_error_m": error, "outflow_over_inflow_minus_1": ratio})
    iterations(record_property, "ex2t", r)
    assert error <= 1e-6 and ratio <= 1e-6


def test_ex2r_unit_gradient_with_tilted_gravity(record_property):
    out = {}
    for label, guess in (("default guess", None), ("from -1 m", -1.0)):
        mesh, r = c.unit_gradient_tilted(guess)
        k = float(np.max(np.abs(c.FD_SOIL.conductivity(pressure_head=np.asarray(r.pressure_head)) / 1e-5 - 0.5)))
        out[label] = {"max_error_m": float(np.max(np.abs(np.asarray(r.pressure_head) - math.log(0.5)))),
                      "K_over_Ks_minus_half": k, "iterations": int(r.iterations)}
        balanced(record_property, f"ex2r_{label}", r)
    report(record_property, "ex2r", out)
    assert out["from -1 m"]["max_error_m"] <= 1e-10


def test_ex3_water_table(record_property):
    mesh, r = c.water_table()
    error = float(np.max(np.abs(np.asarray(r.pressure_head) + mesh.nodes[:, 2])))
    report(record_property, "ex3", {"max_error_m": error, "iterations": int(r.iterations)})
    # BAL on EX3 is not decidable: the body is at rest and its one tag's rate is rounding, so the balance ratio
    # (sum of rates over the sum of their sizes) is that rounding over itself (+-1). Reported, not asserted.
    rate = float(r.outward_flow_rate["z0"])
    report(record_property, "bal_ex3_not_decidable", {"balance_residual": float(r.balance_residual),
                                                      "z0_rate_m3_per_s": rate,
                                                      "z0_rate_over_Ks_area": abs(rate) / (9.22e-5 * 1.0)})
    assert error <= 1e-10


# ------------------------------------------------------------------------------------------------ FX
def test_fx_a_the_face_rule_is_exact_for_degree_five(record_property):
    mesh, r = c.face_rule()
    applied = -float(r.outward_flow_rate["z1"])
    gap = abs(applied / c.FX_EXACT - 1)
    report(record_property, "fx_a", {"applied_m3_per_s": applied, "relative": gap})
    balanced(record_property, "fx_a", r)
    assert gap <= 1e-13


def test_fx_b_the_time_rule_is_exact_for_degree_five(record_property):
    mesh, r = c.time_rule()
    t = np.asarray(r.time)
    applied = -np.asarray(r.outward_flow_rate["z1"])[1:] * np.diff(t)
    exact = np.array([0.25 * c.fx_time_integral(a, b) for a, b in zip(t[:-1], t[1:])])
    gap = float(np.max(np.abs(applied / exact - 1)))
    report(record_property, "fx_b", {"largest_relative": gap})
    assert gap <= 1e-12


# ------------------------------------------------------------------------------------------------ SAT1, SAT2
def heat_reference(mesh, held, transient=None):
    k = dict(c.SAT_KS)
    if transient is None:
        return solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=held)
    t, H0 = transient
    return solve_transient_heat_3d(mesh, thermal_conductivity=k, volumetric_heat_capacity=1e-4, time=t,
                                   initial_temperature=H0, prescribed_temperature=held)


def test_sat1_saturated_steady_equals_steady_heat(record_property):
    mesh, r = c.saturated_steady()
    held = c.sat_held(mesh)
    d = heat_reference(mesh, held)
    H = np.asarray(r.pressure_head) + mesh.nodes[:, 2]
    assert np.min(r.pressure_head) > 0
    span = float(np.ptp(d.temperature))
    head = float(np.max(np.abs(H - d.temperature))) / span
    reaction = np.asarray(d.reaction_heat_rate)
    rates = max(abs(r.outward_flow_rate[t] + reaction[np.unique(mesh.tagged_faces[t])].sum())
                / abs(reaction[np.unique(mesh.tagged_faces[t])].sum()) for t in ("x0", "x1"))
    report(record_property, "sat1", {"head_over_span": head, "rates_relative": rates})
    balanced(record_property, "sat1", r)
    assert head <= 1e-10 and rates <= 1e-10


def test_sat2_saturated_transient_equals_transient_heat(record_property):
    mesh, r, H0 = c.saturated_transient()
    held = c.sat_held(mesh)
    d = heat_reference(mesh, held, (np.asarray(r.time), H0))
    H = np.asarray(r.pressure_head) + mesh.nodes[:, 2]
    span = float(np.ptp(d.temperature))
    head = float(np.max(np.abs(H - d.temperature))) / span
    reaction = np.asarray(d.reaction_heat_rate)                    # (S, N), one row per interval
    rates = 0.0
    for t in ("x0", "x1"):
        nodes = np.unique(mesh.tagged_faces[t])
        ref = -reaction[:, nodes].sum(axis=1)
        rates = max(rates, float(np.max(np.abs(np.asarray(r.outward_flow_rate[t])[1:] - ref) / np.abs(ref))))
    report(record_property, "sat2", {"head_over_span": head, "rates_relative": rates})
    assert head <= 1e-10 and rates <= 1e-10


# ------------------------------------------------------------------------------------------------ PD
def test_pd_per_depth_names_name_the_totals():
    _, steady = c.unit_gradient(-1.0)
    _, transient = c.unit_gradient_transient()
    for result in (steady, transient):
        with pytest.raises(AttributeError, match=r"'outward_flow_rate'.*|m\^3/s") as error:
            result.outward_flow_rate_per_depth
        assert "'outward_flow_rate'" in str(error.value) and "m^3/s" in str(error.value)
    with pytest.raises(AttributeError, match="'stored_water'"):
        transient.stored_water_per_depth
    assert steady.BASIS == transient.BASIS == "3d"


# ------------------------------------------------------------------------------------------------ TRS, TRSj
TRACY_INFLOW = 5.269816028111e-4


def test_trs_tracy_steady_3d(record_property):
    d = {n: c.tracy_steady(n)[2] for n in (8, 16)}
    rate = {n: abs(d[n]["inflow"] / TRACY_INFLOW - 1) for n in (8, 16)}
    orders = {"l2": order(d[8]["l2"], d[16]["l2"]), "max": order(d[8]["max"], d[16]["max"]),
              "rate": order(rate[8], rate[16])}
    report(record_property, "trs", {"errors": d, "rate_relative": rate, "orders_8_16": orders})
    for n in (8, 16):
        balanced(record_property, f"trs_{n}", c.tracy_steady(n)[1])
        iterations(record_property, f"trs_{n}", c.tracy_steady(n)[1])
    assert d[16]["l2"] <= 6e-3 and d[16]["max"] <= 1.9e-2
    assert orders["l2"] >= 1.7 and orders["max"] >= 1.5
    assert rate[16] <= 2.5e-3 and orders["rate"] >= 1.7


def test_trsj_tracy_steady_on_moved_nodes(record_property):
    d = {n: c.tracy_steady(n, 0.2)[2] for n in (8, 16)}
    o = order(d[8]["l2"], d[16]["l2"])
    report(record_property, "trsj", {"errors": d, "order_l2_8_16": o, "order_max_8_16": order(d[8]["max"], d[16]["max"])})
    for n in (8, 16):
        balanced(record_property, f"trsj_{n}", c.tracy_steady(n, 0.2)[1])
    assert o >= 1.5


# ------------------------------------------------------------------------------------------------ TRT, TRTt
def test_trt_tracy_transient_3d(record_property):
    mesh, r, e = c.tracy_transient(8, 100)
    report(record_property, "trt", {"l2_and_max": e})
    iterations(record_property, "trt", r)
    assert e[0.2][0] <= 4.8e-2 and e[1.0][0] <= 2.7e-2


def test_trtt_tracy_time_order(record_property):
    runs = {d: c.tracy_transient(8, d) for d in (25, 50, 100)}
    mesh = runs[25][0]
    final = {d: np.asarray(v[1].pressure_head[-1]) for d, v in runs.items()}
    d1 = r3.grid_l2(mesh.nodes, final[25] - final[50], (8, 8, 8), (10.0,) * 3)
    d2 = r3.grid_l2(mesh.nodes, final[50] - final[100], (8, 8, 8), (10.0,) * 3)
    report(record_property, "trtt", {"differences": [d1, d2], "order": order(d1, d2)})
    assert order(d1, d2) >= 0.9


# ------------------------------------------------------------------------------------------------ PH
PHILIP_INFLOW = 5.5191135772e-6


@pytest.mark.slow    # the registration's section 9 moves it to the slow tests after SP1 when the default run passes 60 s
def test_ph_philip_point_source(record_property):
    d = {n: c.philip(n)[2] for n in (8, 16)}
    orders = {"l2": order(d[8]["l2"], d[16]["l2"]), "max": order(d[8]["max"], d[16]["max"])}
    inflow = abs(d[8]["inflow"] / PHILIP_INFLOW - 1)
    report(record_property, "ph", {"errors": d, "orders_8_16": orders, "inflow_relative_8": inflow})
    for n in (8, 16):
        balanced(record_property, f"ph_{n}", c.philip(n)[1])
        iterations(record_property, f"ph_{n}", c.philip(n)[1])
    assert d[16]["l2"] <= 3.2e-4 and d[16]["max"] <= 1.5e-3
    assert orders["l2"] >= 1.8 and orders["max"] >= 1.7 and inflow <= 1e-8


# ------------------------------------------------------------------------------------------------ EQS, EQL, EQT
def test_eqs_saturated_layer_equals_the_2d_engine(record_property):
    m3, m2, r3d, r2d, dy = c.saturated_layer()
    to2 = c.to_2d(m3, m2)
    h3, h2 = np.asarray(r3d.pressure_head), np.asarray(r2d.pressure_head)
    span = float(np.ptp(h2))
    head = float(np.max(np.abs(h3 - h2[to2]))) / span
    rates = max(abs(r3d.outward_flow_rate[t3] / (dy * r2d.outward_flow_rate_per_depth[t2]) - 1)
                for t3, t2 in c.LAYER_TAGS.items())
    report(record_property, "eqs", {"head_over_span": head, "rates_relative": rates})
    balanced(record_property, "eqs", r3d)
    assert h3.min() > 9 and head <= 1e-10 and rates <= 1e-10


def test_eql_tracy_layer_against_the_2d_engine(record_property):
    gaps, l2 = {}, None
    for n in (8, 16, 32):
        m3, m2, r3d, r2d, l2 = c.tracy_layer(n)
        gaps[n] = float(np.max(np.abs(np.asarray(r3d.pressure_head) - np.asarray(r2d.pressure_head)[c.to_2d(m3, m2)])))
        balanced(record_property, f"eql_{n}", r3d)
    o = order(gaps[16], gaps[32])
    report(record_property, "eql", {"max_gap_m": gaps, "order_16_32": o, "l2_closed_form_32": l2})
    assert gaps[8] <= 8.2e-2 and gaps[16] <= 2.25e-2 and gaps[32] <= 5.8e-3
    assert o >= 1.5 and l2 <= 1.6e-3                      # amendment 1 (4): the order decides


def test_eqt_tracy_layer_transient_against_the_2d_engine(record_property):
    m3, m2, r3d, r2d, e = c.tracy_layer_transient()
    gap = float(np.max(np.abs(np.asarray(r3d.pressure_head) - np.asarray(r2d.pressure_head)[:, c.to_2d(m3, m2)])))
    report(record_property, "eqt", {"max_gap_m": gap, "l2_closed_form": e})
    iterations(record_property, "eqt", r3d)
    assert gap <= 8.5e-2 and e[0.2] <= 1.85e-2 and e[1.0] <= 9e-3


# ------------------------------------------------------------------------------------------------ CEL, MON, MON2
CEL_FRONT_CM, CEL_INFLOW_CM = 50.3352, 4.09395


def celia_measures(mesh, r, area):
    z, theta = c.level_mean(mesh, np.asarray(r.water_content[-1]))
    s = c.CELIA
    crossing = 0.5 * float(s.water_content(pressure_head=-10.0) + s.water_content(pressure_head=-0.75))
    inflow = sum(float(v[-1]) for v in r.cumulative_inflow.values())
    stored = float(r.stored_water[-1] - r.stored_water[0])
    return {"front_cm": 100 * rr.front_depth(z, theta, crossing),
            "top_inflow_cm": 100 * float(r.cumulative_inflow["z1"][-1]) / area, "ratio_minus_1": inflow / stored - 1}


def test_cel_celia_column_against_the_2d_strip(record_property):
    mesh, r, area = c.celia()
    m = celia_measures(mesh, r, area)
    report(record_property, "cel", m)
    iterations(record_property, "cel", r)
    assert abs(m["front_cm"] - CEL_FRONT_CM) <= 0.1
    assert abs(m["top_inflow_cm"] / CEL_INFLOW_CM - 1) <= 2e-3 and abs(m["ratio_minus_1"]) <= 1e-8


def test_mon_celia_heads_stay_within_their_data(record_property):
    mesh, r, area = c.celia()
    h = np.asarray(r.pressure_head)
    report(record_property, "mon", {"min_plus_10_m": float(h.min() + 10.0), "max_plus_0.75_m": float(h.max() + 0.75)})
    assert h.min() >= -10.0 - 1e-9 and h.max() <= -0.75 + 1e-9


@pytest.mark.parametrize("cells", [4, 2])
def test_mon2_a_front_reaching_a_drainage_face_unevenly(cells, record_property):
    mesh, r = c.wetting_corner(cells)
    h = np.asarray(r.pressure_head)
    report(record_property, f"mon2_{cells}", {"min_plus_2_m": float(h.min() + 2.0), "max_m": float(h.max())})
    iterations(record_property, f"mon2_{cells}", r)
    assert h.min() >= -2.0 - 1e-9 and h.max() <= 1e-9


@pytest.mark.parametrize("cells", [4, 2])
def test_mon2_closed_bottom_reported(cells, record_property):
    """The reviewer's addition to amendment 1: MON2 with the bottom closed, for the steps before water reaches the
    bottom, to tell the gravity term inside the body from the drainage face. Reported only, no gate. With 1 h steps
    every z0 node already rises by more than 1e-3 m in the first step (reported), so there is no step before the
    water reaches the bottom; both runs' head ranges are reported over the first step and over the whole run (the
    closed box has no outlet and fills, so its heads pass 0 later: that is not a monotonicity measure)."""
    mesh, r = c.wetting_corner(cells, drained=False)
    h = np.asarray(r.pressure_head)
    rise = (h[:, np.isclose(mesh.nodes[:, 2], 0.0)] + 2.0).max(axis=1)
    first = {f"{x:g}": int(np.argmax(rise > x)) if np.any(rise > x) else None for x in (1e-9, 1e-6, 1e-3)}
    hd = np.asarray(c.wetting_corner(cells)[1].pressure_head)

    def ranges(x):
        return {"min_plus_2_m": float(x.min() + 2.0), "max_m": float(x.max())}
    report(record_property, f"mon2_closed_{cells}", {
        "first_step_a_bottom_node_rises_by": first, "bottom_rise_step_1_m": float(rise[1]),
        "closed_step_1": ranges(h[:2]), "drained_step_1": ranges(hd[:2]),
        "closed_whole_run": ranges(h), "drained_whole_run": ranges(hd),
        "closed_lowest_head_each_step_plus_2_m": float(np.min(h.min(axis=1) + 2.0))})


# ------------------------------------------------------------------------------------------------ N1, SY, ROT
def test_n1_picard_equals_newton(record_property):
    _, newton, _ = c.sy_run(25)
    _, picard, _ = c.sy_run(25, "picard", end=1.0)
    k = len(picard.time)
    gap = float(np.max(np.abs(np.asarray(newton.pressure_head)[:k] - picard.pressure_head)))
    decidable = bool(np.all(np.asarray(picard.substeps)[1:] == 1) and np.all(np.asarray(newton.substeps)[1:k] == 1))
    report(record_property, "n1", {"max_gap_m": gap, "decidable": decidable})
    iterations(record_property, "n1_picard", picard)
    assert decidable and gap <= 1e-6


def test_sy_srivastava_yeh_column(record_property):
    e25, e50 = c.sy_run(25)[2], c.sy_run(50)[2]
    orders = [math.log2(a / b) for a, b in zip(e25, e50)]
    report(record_property, "sy", {"nz25": e25, "nz50": e50, "orders": orders})
    iterations(record_property, "sy_50", c.sy_run(50)[1])
    assert all(e <= b for e, b in zip(e50, (1.5e-2, 6e-3, 1.5e-3))) and min(orders) >= 1.8


def rotation_gaps(flat, turned):
    hf, ht = np.asarray(flat.pressure_head), np.asarray(turned.pressure_head)
    head = float(np.max(np.abs(ht - hf))) / float(np.ptp(hf))
    rates = max(float(np.max(np.abs(np.asarray(turned.outward_flow_rate[k]) - np.asarray(v))))
                / float(np.max(np.abs(v))) for k, v in flat.outward_flow_rate.items())
    return head, rates


def test_rot_rotation_invariance(record_property):
    out = {"trs_8": rotation_gaps(c.tracy_steady(8)[1], c.tracy_steady(8, rotate=True)[1]),
           "sy_25": rotation_gaps(c.sy_run(25)[1], c.sy_run(25, rotate=True)[1])}
    report(record_property, "rot", out)
    balanced(record_property, "rot_trs_8", c.tracy_steady(8, rotate=True)[1])
    assert all(head <= 1e-9 and rates <= 1e-9 for head, rates in out.values())


# ------------------------------------------------------------------------------------------------ LAY, LAYW, SP1 (measures)
def test_lay_two_layers(record_property):
    errors = {nz: c.layered(nz)[2] for nz in (20, 40, 80)}
    o = math.log2(errors[40] / errors[80])
    report(record_property, "lay", {"max_error_m": errors, "order_40_80": o})
    for nz in (20, 40, 80):
        balanced(record_property, f"lay_{nz}", c.layered(nz)[1])
    assert errors[80] <= 1e-4 and o >= 1.9


def test_layw_stored_water_at_the_interface(record_property):
    mesh, r, _, area = c.layered(80)
    exact = area * rr.layered_steady_water(c.LAY_LAYERS, c.LAY_FLUX, method="quadrature")
    defect = abs(r.stored_water / exact - 1)
    report(record_property, "layw_relative", defect)
    assert defect <= 1e-4


def sp1_measures(mesh, r, area, nodes=None, active=None):
    """SP1 (a)-(e) with amendment 1's tolerances (12.3 of the 2D registration)."""
    nodes = np.asarray(r.seepage_nodes["z0"]) if nodes is None else nodes
    active = np.asarray(r.seepage_active["z0"]) if active is None else active
    h = np.asarray(r.pressure_head)[:, nodes]
    out = np.asarray(r.outward_flow_rate["z0"])
    head_tol, res_tol = 1e-8, 1e-10
    inactive = ~active.any(axis=1)
    a_ok = bool(np.all(out[inactive] == 0.0) and np.all(h[~active] <= 10 * head_tol))
    dt = np.diff(r.time)
    dW = np.abs(np.diff(r.stored_water))
    rates = np.abs(np.array([np.asarray(v)[1:] for v in r.outward_flow_rate.values()])).sum(axis=0)
    scale = np.concatenate([[np.inf], dW / dt + rates])
    seeping = active.any(axis=1)
    b_worst = float(np.max((-out[seeping]) / (10 * res_tol * scale[seeping]), initial=-np.inf))
    b_ok = bool(np.all(h[active] == 0.0) and np.all(out[seeping] >= -10 * res_tol * scale[seeping]))
    inflow = 0.5e-5 * area
    return {"a": a_ok, "b": b_ok, "b_worst_over_bound": b_worst, "c_ratio_minus_1": abs(out[-1] / inflow - 1),
            "first_active_units": float(r.time[np.argmax(active.any(axis=1))] / c.SY_UNIT),
            "all_active_at_end": bool(active[-1].all()), "max_passes": int(np.max(r.seepage_passes))}


# ------------------------------------------------------------------------------------------------ SPX, SP3
def test_spx_the_dam_as_a_layer_against_the_2d_engine(record_property):
    mesh, r = c.dam(5.0, 40, 1, 24, 0.05)
    m = c.dam_measures(mesh, r, 5.0, (40, 1, 24), 0.05)
    q2 = -float(rc.dam(5.0, 40, 24)[1].outward_flow_rate_per_depth["upstream"])
    m["Q_over_dy_Q2D_minus_1"] = m["Q"] / (0.05 * q2) - 1
    report(record_property, "spx", m)
    iterations(record_property, "spx", r)
    balanced(record_property, "spx", r)
    assert m["a_reported"] and m["d_state"] and m["identity_defect"] <= 8e-4
    assert abs(m["Q_over_dy_Q2D_minus_1"]) <= 1e-3


def test_sp3_a_partial_pool(record_property):
    mesh, r = c.dam(5.0, 20, 10, 12, 1.0, 0.5)
    m = c.dam_measures(mesh, r, 5.0, (20, 10, 12), 1.0)
    full = -float(c.dam(5.0, 20, 10, 12, 1.0)[1].outward_flow_rate["upstream"])
    m["Q_over_full_pool_Q"] = m["Q"] / full
    m["identity_verdict"] = "met" if m["identity_defect"] <= 3.1e-3 else "registered, not met"
    report(record_property, "sp3", m)
    iterations(record_property, "sp3", r)
    balanced(record_property, "sp3", r)
    # amendment 1 (3): a miss of the value (3.1e-3) is registered, not met; the order of SP3s decides
    assert m["a_reported"] and m["d_state"]


# ------------------------------------------------------------------------------------------------ M1, M2
def m2(result):
    dt = np.diff(result.time)
    rates = np.array([np.asarray(v)[1:] for v in result.outward_flow_rate.values()])
    exchanged = float(np.sum(dt * np.abs(rates).sum(axis=0)))
    w = np.asarray(result.stored_water)
    return abs(w[-1] - w[0] + math.fsum(dt * rates.sum(axis=0))) / exchanged if exchanged else 0.0


TRANSIENT_RUNS = {
    "ex2t": lambda: c.unit_gradient_transient()[1],
    "fx_b": lambda: c.time_rule()[1],
    "sat2": lambda: c.saturated_transient()[1],
    "trt": lambda: c.tracy_transient(8, 100)[1],
    "trtt_25": lambda: c.tracy_transient(8, 25)[1],
    "trtt_50": lambda: c.tracy_transient(8, 50)[1],
    "eqt": lambda: c.tracy_layer_transient()[2],
    "cel": lambda: c.celia()[1],
    "mon2_4": lambda: c.wetting_corner(4)[1],
    "mon2_2": lambda: c.wetting_corner(2)[1],
    "sy_25": lambda: c.sy_run(25)[1],
    "sy_50": lambda: c.sy_run(50)[1],
    "n1_picard": lambda: c.sy_run(25, "picard", end=1.0)[1],
    "rot_sy_25": lambda: c.sy_run(25, rotate=True)[1],
}


@pytest.mark.parametrize("name", list(TRANSIENT_RUNS))
def test_m1_m2_mass_balance(name, record_property):
    r = TRANSIENT_RUNS[name]()
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    report(record_property, f"m1_m2_{name}", {"m1": m1, "m2": m2(r),
                                             "front_resolution": float(r.front_resolution),
                                             "front_conductivity_ratio": float(r.front_conductivity_ratio)})
    assert not [w for w in r.warnings if w.startswith("infiltration on ")], r.warnings
    assert m1 <= 1e-9 and m2(r) <= 1e-9


def test_m1_closed_runs_of_ex1(record_property):
    """EX1's closed boxes exchange nothing: M1 is the stored-water change over the floor (BALANCE_SCALE_FLOOR of
    the stored water), M2 is not defined (0/0) and is not computed."""
    worst = 0.0
    for case in EX1_CASES:
        g = c.DOWN if case[1] == "vertical" else c.tilted_gravity()
        worst = max(worst, float(np.max(np.abs(c.rest(case[0], g, case[2])[1].mass_balance_residual))))
    report(record_property, "m1_ex1", worst)
    assert worst <= 1e-9


# ------------------------------------------------------------------------------------------------ G1
def digest(result):
    h = hashlib.sha256()
    for name in ("pressure_head", "water_content", "darcy_flux", "stored_water"):
        h.update(np.ascontiguousarray(getattr(result, name)).tobytes())
    for tag, v in sorted(result.outward_flow_rate.items()):
        h.update(tag.encode() + np.ascontiguousarray(v).tobytes())
    return h.hexdigest()


FRESH = """
import sys
sys.path.insert(0, {here!r})
import richards3d_cases as c
from test_richards3d import digest
print(digest(c.celia.__wrapped__()[1]), digest(c.tracy_steady.__wrapped__(8)[1]))
"""


def test_g1_determinism():
    runs = [(digest(c.celia.__wrapped__()[1]), digest(c.tracy_steady.__wrapped__(8)[1])) for _ in range(2)]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), OPENBLAS_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", FRESH.format(here=str(HERE))], capture_output=True, text=True,
                         env=env, check=True).stdout.split()
    assert runs[0] == runs[1] == tuple(out)


# ------------------------------------------------------------------------------------------------ G2
def small_column():
    return c.column_mesh(1.0, 4)


def kw(**over):
    base = dict(soil=c.FD_SOIL, gravity_direction=c.DOWN, time=[0.0, 1.0], initial_pressure_head=-1.0,
                prescribed_pressure_head={"z0": -1.0})
    base.update(over)
    return base


def test_g2_refusals():
    m = small_column()
    regions = c.with_regions(m, lambda cc: cc[:, 2] > 0.5)
    solve_richards_3d(m, **kw())                                    # the base call is valid
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    doubled = Mesh3D(m.nodes, m.tets, None, m.regions, m.region_names,
                     {**m.tagged_faces, "top_again": m.tagged_faces["z1"]})
    refused = [
        (ValueError, "galerkin.Mesh3D", lambda: solve_richards_3d(object(), **kw())),
        (ValueError, "galerkin.richards", lambda: solve_richards_3d(rc.strip(1.0, 4), **kw())),
        (ValueError, "P2", lambda: solve_richards_3d(QuadraticMesh3D(m), **kw())),
        (ValueError, "region", lambda: solve_richards_3d(regions, **kw(soil={"lower": c.FD_SOIL}))),
        (ValueError, "region", lambda: solve_richards_3d(regions, **kw(soil={"lower": c.FD_SOIL, "upper": c.FD_SOIL,
                                                                             "other": c.FD_SOIL}))),
        (TypeError, "soil", lambda: solve_richards_3d(m, **kw(soil=rr.SY_SOIL))),
        (ValueError, "gravity_direction", lambda: solve_richards_3d(m, **kw(gravity_direction=(0.0, 0.0, -2.0)))),
        (ValueError, "gravity_direction", lambda: solve_richards_3d(m, **kw(gravity_direction=(0.0, -1.0)))),
        (ValueError, "tagged_faces", lambda: solve_richards_3d(m, **kw(prescribed_pressure_head={"nowhere": 0.0}))),
        (ValueError, "one kind", lambda: solve_richards_3d(m, **kw(seepage_face=("z0",)))),
        (ValueError, "two different", lambda: solve_richards_3d(m, **kw(prescribed_pressure_head={"z0": 0.0,
                                                                                                   "x0": -1.0}))),
        (ValueError, "facing against gravity", lambda: solve_richards_3d(m, **kw(free_drainage=("z1",)))),
        (ValueError, "share", lambda: solve_richards_3d(doubled, **kw(inward_volumetric_flux={"z1": 1e-6,
                                                                                             "top_again": 1e-6}))),
        (ValueError, "share", lambda: solve_richards_3d(doubled, **kw(inward_volumetric_flux={"z1": 1e-6},
                                                                      seepage_face=("top_again",)))),
        (ValueError, "share", lambda: solve_richards_3d(doubled, **kw(prescribed_pressure_head={"z1": -1.0},
                                                                      inward_volumetric_flux={"top_again": 1e-6}))),
        (ValueError, "share", lambda: solve_richards_3d(doubled, **kw(prescribed_pressure_head={"z1": -1.0},
                                                                      seepage_face=("top_again",)))),
        (ValueError, "atmospheric_boundary", lambda: solve_richards_3d(m, **kw(atmospheric_boundary={"z1": 1}))),
        (ValueError, "water_level_elevation", lambda: solve_richards_3d(m, **kw(water_level_elevation={"x0": 0.5}))),
        (ValueError, "element_order", lambda: solve_richards_3d(m, **kw(element_order=2))),
        (ValueError, "time_integration", lambda: solve_richards_3d(m, **kw(time_integration="bdf2"))),
        (ValueError, "mass", lambda: solve_richards_3d(m, **kw(mass="diagonal"))),
        (ValueError, "nonlinear_solver", lambda: solve_richards_3d(m, **kw(nonlinear_solver="anderson"))),
        (ValueError, "time", lambda: solve_richards_3d(m, **kw(time=[1.0, 1.0]))),
        (ValueError, "time", lambda: solve_richards_3d(m, **kw(time=[0.0]))),
        (ValueError, "initial_pressure_head", lambda: solve_richards_3d(m, **kw(initial_pressure_head=np.nan))),
        (ValueError, "needs a prescribed_pressure_head",
         lambda: solve_steady_richards_3d(m, soil=c.FD_SOIL, gravity_direction=c.DOWN,
                                          inward_volumetric_flux={"z1": 1e-6})),
        (ValueError, "saturated", lambda: solve_richards_3d(m, **kw(initial_pressure_head=0.5,
                                                                    prescribed_pressure_head=None,
                                                                    inward_volumetric_flux={"z1": 1e-6}))),
        (ValueError, "atmospheric_boundary",
         lambda: solve_steady_richards_3d(m, soil=c.FD_SOIL, gravity_direction=c.DOWN,
                                          prescribed_pressure_head={"z0": 0.0}, atmospheric_boundary={"z1": 1})),
        (ValueError, "element_order",
         lambda: solve_steady_richards_3d(m, soil=c.FD_SOIL, gravity_direction=c.DOWN,
                                          prescribed_pressure_head={"z0": 0.0}, element_order=2)),
        (RichardsConvergenceError, "more water enters",
         lambda: solve_steady_richards_3d(m, soil=c.FD_SOIL, gravity_direction=c.DOWN,
                                          inward_volumetric_flux={"z1": 2e-5}, free_drainage=("z0",))),
        (TypeError, "SI numbers", lambda: solve_richards_3d(m, **kw(time="1 s"))),
        (TypeError, "SI numbers", lambda: solve_richards_3d(m, **kw(prescribed_pressure_head={"z0": "1 m"}))),
        (TypeError, "SI numbers", lambda: solve_richards_3d(m, **kw(specific_storage="1e-4 1/m"))),
    ]
    for kind, words, call in refused:
        with pytest.raises(kind, match=words):
            call()
    up = Mesh3D(m.nodes, m.tets, None, m.regions, m.region_names, m.tagged_faces)
    with pytest.raises(ValueError, match="facing against gravity"):
        solve_steady_richards_3d(up, soil=c.FD_SOIL, gravity_direction=c.DOWN, free_drainage=("z1",),
                                 prescribed_pressure_head={"z0": 0.0})


def test_g2_one_soil_and_one_refusal_for_both_engines():
    assert richards3d.VanGenuchtenMualem is richards.VanGenuchtenMualem
    assert richards3d.ExponentialGardner is richards.ExponentialGardner
    assert richards3d.RichardsConvergenceError is richards.RichardsConvergenceError
    assert issubclass(RichardsConvergenceError, ValueError)


def test_g2_convergence_failures_name_the_step_and_the_hints():
    column = c.column_mesh(1.0, 200)
    common = dict(soil=c.CELIA, gravity_direction=c.DOWN, time=[0.0, 3600.0], initial_pressure_head=-10.0,
                  prescribed_pressure_head={"z1": -0.75}, iteration_limit=2, step_halvings=1)
    with pytest.raises(RichardsConvergenceError, match=r"^solve_richards_3d: the step to t = (1800|3600)\.0 s failed "
                                                       r"after 1 halvings: ") as newton:
        solve_richards_3d(column, **common)
    assert "nonlinear_solver" not in str(newton.value)
    with pytest.raises(RichardsConvergenceError, match='nonlinear_solver="newton" may converge'):
        solve_richards_3d(column, **common, nonlinear_solver="picard")
    # the air-entry hint: a clay column (n 1.09, no air_entry_head) forced to fail
    with pytest.raises(RichardsConvergenceError, match="air_entry_head") as clay:
        solve_richards_3d(c.column_mesh(2.0, 20), soil=c.CLAY_PLAIN, gravity_direction=c.DOWN,
                          time=[0.0, 3600.0], initial_pressure_head=-3.0, prescribed_pressure_head={"z1": 0.0},
                          free_drainage=("z0",), iteration_limit=1, step_halvings=0)
    assert "van_genuchten_exponent 1.09" in str(clay.value)
    with pytest.raises(RichardsConvergenceError, match=r"^solve_steady_richards_3d: no converged solution at "
                                                       r"continuation step 1 of 4: "):
        solve_steady_richards_3d(c.column_mesh(1.0, 4), soil=c.FD_SOIL, gravity_direction=c.DOWN,
                                 inward_volumetric_flux={"z1": 0.5e-5}, free_drainage=("z0",),
                                 initial_pressure_head=-1.0, iteration_limit=1)


def test_large_mesh_sentence_names_the_cost():
    """Amendment 1, the review's answers: above 4e4 nodes the warnings name the time per Newton iteration (checked
    on the rule, without a solve of that size)."""
    from galerkin.richards3d import LARGE_MESH_NODES, _warnings
    big = type("P", (), {"fluxes": {}, "N": LARGE_MESH_NODES + 1})()
    small = type("P", (), {"fluxes": {}, "N": LARGE_MESH_NODES})()
    assert _warnings(small, {}, 1e-8) == ()
    (sentence,) = _warnings(big, {}, 1e-8)
    assert "8.5 s per iteration" in sentence and str(LARGE_MESH_NODES + 1) in sentence


def test_the_free_drainage_rule_as_amended_in_2d():
    """Not a registered gate: the 2D free-drainage default rule after its review (b6468d3609, E1 and E2), carried
    over. E1: the no-steady-state refusal compares the inflow with the drains' capacity, the soil at the drain. E2:
    where Newton fails from the unit-gradient start, h = 0 is tried once, and the refusal names both starts."""
    m = c.with_regions(c.column_mesh(1.0, 4), lambda cc: cc[:, 2] > 0.5)
    low = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                             saturated_hydraulic_conductivity=1e-6)
    common = dict(gravity_direction=c.DOWN, free_drainage=("z0",))
    # 2 Ks of the drained lower soil, below the upper soil's Ks: the drains cannot let it out
    with pytest.raises(RichardsConvergenceError, match="no steady state exists"):
        solve_steady_richards_3d(m, soil={"lower": low, "upper": c.FD_SOIL}, inward_volumetric_flux={"z1": 2e-6},
                                 **common)
    r = solve_steady_richards_3d(m, soil={"lower": c.FD_SOIL, "upper": low}, inward_volumetric_flux={"z1": 0.5e-6},
                                 **common)
    assert abs(r.balance_residual) <= 1e-9
    with pytest.raises(RichardsConvergenceError, match="the starts tried were the unit-gradient state and h = 0"):
        solve_steady_richards_3d(c.column_mesh(1.0, 4), soil=c.FD_SOIL, inward_volumetric_flux={"z1": 0.5e-5},
                                 iteration_limit=1, **common)
