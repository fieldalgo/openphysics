# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards, the slow gates of its registration: SYs (the Srivastava-Yeh column at nz = 100), TR3s (Tracy's
transient series at n = 64, dt = tau/1600), SP2s (the Kirchhoff identity of the dam on three meshes) and TR4 (the
time order of the Tracy case), which moved here for the time budget of the default suite (section 9 of the
registration). The cases are built in richards_cases.py; the bounds are the registered ones.
"""
import math

import numpy as np
import pytest

import richards_cases as rc

pytestmark = pytest.mark.slow


def test_sys_series_nz100(record_property):
    e50, e100 = rc.sy_run(50)[2], rc.sy_run(100)[2]
    orders = [math.log2(a / b) for a, b in zip(e50, e100)]
    record_property("sys", {"nz100": e100, "orders_50_100": orders})
    print("SYs", e100, orders)
    m1 = float(np.max(np.abs(rc.sy_run(100)[1].mass_balance_residual)))
    assert all(e <= b for e, b in zip(e100, (3.5e-3, 1.5e-3, 4e-4))) and min(orders) >= 1.85 and m1 <= 1e-9


def test_tr3s_tracy_transient_n64(record_property):
    mesh, r, e = rc.tracy_transient(64, 1600)
    record_property("tr3s_l2", e)
    print("TR3s", e, "iterations", int(np.max(r.iterations)))
    assert e[0.2] <= 1.2e-3 and e[1.0] <= 6e-4
    assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9 and rc.m2(r) <= 1e-9


def test_tr4_tracy_time_order(record_property):
    runs = {d: rc.tracy_transient(32, d)[1] for d in (100, 200, 400)}
    mesh = rc.tracy_mesh(32)
    a = rc.grid_l2(mesh, runs[100].pressure_head[-1] - runs[200].pressure_head[-1], 32)
    b = rc.grid_l2(mesh, runs[200].pressure_head[-1] - runs[400].pressure_head[-1], 32)
    order = math.log2(a / b)
    record_property("tr4", {"successive_l2": [a, b], "order": order})
    print("TR4", a, b, order)
    for d in (100, 200):
        assert float(np.max(np.abs(runs[d].mass_balance_residual))) <= 1e-9 and rc.m2(runs[d]) <= 1e-9
    assert order >= 0.9


@pytest.mark.parametrize("alpha", [5.0, 10.0, 20.0])
def test_sp2s_kirchhoff_identity_falls_with_refinement(alpha, record_property):
    defects = {}
    for nx, ny in ((40, 24), (80, 48), (160, 96)):
        mesh, r, _ = rc.dam(alpha, nx, ny)
        q = -r.outward_flow_rate_per_depth["upstream"]
        defects[nx] = abs(rc.kirchhoff_discharge(mesh, np.asarray(r.pressure_head), alpha) / q - 1)
    order = math.log2(defects[80] / defects[160])
    record_property(f"sp2s_{alpha:g}", {"defects": defects, "order_last_pair": order})
    print("SP2s", alpha, defects, order)
    assert order >= 1


def test_drns_loam_drainage_to_a_water_table_100_days(record_property):
    # amendment 2 (14.1), DRNs: the loam of the review, bottom head 0, h0 = -0.01 m, 1 m strip nz = 50, dt = 1 h to
    # 100 days; refused at 71 days before the stopping floor of 14.1
    from galerkin.richards import VanGenuchtenMualem, solve_richards
    loam = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                              van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.889e-6)
    t = 3600.0 * np.arange(100 * 24 + 1)
    r = solve_richards(rc.strip(1.0, 50), soil=loam, gravity_direction=rc.DOWN, time=t, initial_pressure_head=-0.01,
                       prescribed_pressure_head={"bottom": 0.0})
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    m2 = rc.m2(r)
    record_property("drns", {"m1": m1, "m2": m2})
    print("DRNs", m1, m2)
    assert len(r.time) == len(t) and m1 <= 1e-9 and m2 <= 1e-9


# ------------------------------------------------------------------------------------------------ atmospheric, slow
# The slow gates of the atmospheric boundary and the water level (its registration's 8.1, 8.4, 8.5; amendment 1,
# 16.9: AE4's finer level to 20 units, AS3, AW5, AW2 at 160 x 80 and AW3). The cases are in
# richards_atmospheric_cases.py; the bounds are the registered ones, with those of 16.7.

def test_ae4s_fine_level_to_20_units(record_property):
    import richards_atmospheric_cases as ac
    e = ac.emax(2.0)
    mesh, r = ac.column_run(100, 400, 20.0, -2 * e * ac.KS, critical=-5.0)
    loads = ac.column_loads(mesh, lambda k: -2 * e * ac.KS)
    bottom = np.nonzero(np.isclose(mesh.nodes[:, 1], 0.0))[0]
    ac.assert_complementarity(ac.complementarity(r, mesh, ac.G_REF, ac.DOWN, loads, bottom, {"top": (-5.0, 0.0)}))
    balance, _ = ac.surface_balance(r, mesh, ac.G_REF, ac.DOWN, loads, bottom)
    assert ac.m1(r) <= 1e-9 and ac.m2(r) <= 1e-9 and balance <= 1e-9                   # (g), AM1, AM2
    st = np.asarray(r.atmospheric_state["top"])
    assert all(int(np.sum(st[1:, j] != st[:-1, j])) == 1 for j in range(st.shape[1]))   # (c) per node
    _, steady = ac.steady_column(2.0, 100, -2 * e * ac.KS, critical=-5.0)
    rel = float(r.outward_flow_rate_per_depth["top"][-1]) / float(steady.outward_flow_rate_per_depth["top"]) - 1
    assert abs(rel) <= 1e-9                                                            # (d)
    for label, q in (("e", 0.1 * ac.KS), ("f", -0.1 * e * ac.KS)):                     # (e), (f)
        _, r2 = ac.column_run(100, 400, 10 / 400, q, critical=-5.0, initial=np.asarray(r.pressure_head)[-1])
        s2 = np.asarray(r2.atmospheric_state["top"])
        assert np.all(s2[0] == -1) and np.all(s2[1:] == 0), label
    record_property("ae4s", {"d_relative": rel, "m1": ac.m1(r), "m2": ac.m2(r), "am2": balance,
                             "iterations_max": int(np.max(r.iterations)), "passes_max": int(np.max(r.seepage_passes))})
    print("AE4s", rel, ac.m1(r), ac.m2(r), balance)


def test_as3_a_rain_pulse_on_the_dam(record_property):
    import richards_atmospheric_cases as ac
    import richards_references as rr
    from galerkin.richards import solve_richards
    mesh, s = ac.level_dam(10.0, 80, 40, rain=0.0)
    t = 300.0 * np.arange(49)
    pulse = ac.Pulse()
    r = solve_richards(mesh, soil=ac.gardner_d(10.0), gravity_direction=ac.DOWN, time=t,
                       initial_pressure_head=np.asarray(s.pressure_head),
                       water_level_elevation={"left": 1.0, "right": 0.2}, atmospheric_boundary={"top": ac.atm(pulse)})
    soil = rr.GardnerSoil(0.05, 0.40, 10.0, ac.KS)
    asm = ac.Assembly(mesh, soil, ac.DOWN)
    zero = np.zeros(len(mesh.nodes))

    def mean(k):
        return pulse.rate * max(0.0, min(t[k], pulse.end) - min(t[k - 1], pulse.end)) / (t[k] - t[k - 1])

    def loads(k):
        return asm.edge_load("top", mean(k)), zero
    worst = ac.complementarity(r, mesh, soil, ac.DOWN, loads, (), {"top": (-150.0, 0.0)})
    ac.assert_complementarity(worst)                                                   # AM3
    balance, potential = ac.surface_balance(r, mesh, soil, ac.DOWN, loads,
                                            potential_exact=lambda k: {"top": mean(k) * 2.0} if mean(k) else {})
    assert ac.m1(r) <= 1e-9 and ac.m2(r) <= 1e-9 and balance <= 1e-9 and potential <= 1e-12   # M1, M2, AM2
    st = np.asarray(r.atmospheric_state["top"])
    runoff = np.asarray(r.runoff_rate_per_depth["top"])
    none_ponded = ~np.any(st == 1, axis=1)
    assert np.all(runoff[none_ponded] == 0.0)                                          # exactly 0 with none ponded
    record_property("as3", {"ponded_steps": int(np.sum(~none_ponded[1:])), "m1": ac.m1(r), "m2": ac.m2(r),
                            "am2": balance, "potential": potential, "passes_max": int(np.max(r.seepage_passes)),
                            "cumulative_runoff": float(r.cumulative_runoff_per_depth["top"][-1])})
    print("AS3", int(np.sum(~none_ponded[1:])), ac.m1(r), ac.m2(r), balance, potential)


def test_aw5_a_rising_tailwater(record_property):
    import richards_atmospheric_cases as ac
    import richards_references as rr
    from galerkin.richards import solve_richards
    mesh, s = ac.level_dam(10.0, 80, 40)
    t = 600.0 * np.arange(21)

    def level(time):
        return 0.2 + 0.4 * min(time / 6000.0, 1.0)
    r = solve_richards(mesh, soil=ac.gardner_d(10.0), gravity_direction=ac.DOWN, time=t,
                       initial_pressure_head=np.asarray(s.pressure_head),
                       water_level_elevation={"left": 1.0, "right": level})
    soil = rr.GardnerSoil(0.05, 0.40, 10.0, ac.KS)
    zero = np.zeros(len(mesh.nodes))
    worst = ac.complementarity(r, mesh, soil, ac.DOWN, lambda k: (zero, zero), (), {})
    ac.assert_complementarity(worst)                                                   # AM3 on the moving sets
    balance, _ = ac.surface_balance(r, mesh, soil, ac.DOWN, lambda k: (zero, zero))
    assert ac.m1(r) <= 1e-9 and ac.m2(r) <= 1e-9 and balance <= 1e-9
    right = np.nonzero(np.isclose(mesh.nodes[:, 0], 2.0))[0]
    z = mesh.nodes[:, 1]
    H = np.asarray(r.pressure_head)
    for k in range(1, 21):
        below = right[z[right] <= level(t[k])]
        assert np.all(H[k, below] == level(t[k]) - z[below]), k
    record_property("aw5", {"m1": ac.m1(r), "am2": balance, "exit_heights": [ac.exit_height(mesh, s, 2.0)],
                            "passes_max": int(np.max(r.seepage_passes))})
    print("AW5", ac.m1(r), balance)


def _bracket(alpha, nx, ny, length, height, upstream, downstream, ks, qd):
    import richards_atmospheric_cases as ac
    mesh, r = ac.level_dam(alpha, nx, ny, length=length, height=height, upstream=upstream, downstream=downstream,
                           ks=ks)
    q = float(r.outward_flow_rate_per_depth["right"])
    assert abs(q / -float(r.outward_flow_rate_per_depth["left"]) - 1) <= 1e-9
    assert q >= qd * (1 - 5e-4)
    assert q <= qd + ks * (upstream - downstream) / (alpha * length) + 5e-4 * q
    return q, ac.exit_height(mesh, r, length), int(r.seepage_passes)


def test_aw2s_charnyis_bracket_at_160_by_80(record_property):
    qd = 1e-5 * (1.0 - 0.04) / 4.0
    q, ze, passes = _bracket(40.0, 160, 80, 2.0, 1.0, 1.0, 0.2, 1e-5, qd)
    q20, _, _ = _bracket(20.0, 80, 40, 2.0, 1.0, 1.0, 0.2, 1e-5, qd)
    assert q - qd < q20 - qd                                                           # decreasing in alpha
    record_property("aw2s", {"Q": q, "Q_minus_QD_over_QD": (q - qd) / qd, "exit_height": ze, "passes": passes})
    print("AW2s", q, (q - qd) / qd, ze)


@pytest.mark.parametrize("nx, ny", [(90, 60), (180, 120)], ids=["90x60", "180x120"])
def test_aw3_the_printed_dam(nx, ny, record_property):
    out = {}
    for alpha in (4.0, 10.0):
        q, ze, passes = _bracket(alpha, nx, ny, 9.0, 6.0, 6.0, 1.2, 1e-6, 1.920e-6)
        out[alpha] = {"Q": q, "Q_minus_QD_over_QD": (q - 1.920e-6) / 1.920e-6, "exit_height": ze,
                      "chart_exit_height": 1.8, "passes": passes}
    assert out[4.0]["Q"] > out[10.0]["Q"]
    record_property(f"aw3_{nx}x{ny}", out)
    print("AW3", nx, ny, out)


# moved here for the time budget of the default suite after the first run (post hoc; no bound changed): AE4 and AP1
# at nz = 50 under Picard (the registration's 8: a Picard refusal is reported, not a failure of the rule)

def test_ae4p_under_picard(record_property):
    import richards_atmospheric_cases as ac
    from galerkin.richards import RichardsConvergenceError
    e = ac.emax(2.0)
    try:
        mesh, r = ac.column_run(50, 100, 20.0, -2 * e * ac.KS, critical=-5.0, solver="picard")
    except RichardsConvergenceError as exc:
        ac.report(record_property, "ae4_picard_refused", str(exc))
        return
    _, newton = ac.column_run(50, 100, 0.3, -2 * e * ac.KS, critical=-5.0)
    picard_steps = {j: s for j, s in ac.first_switches(r).items()}
    assert picard_steps == ac.first_switches(newton)
    ac.ae4_switch(mesh, r, 100, "picard")
    ac.ae4_checks(mesh, r, 100, record_property, "ae4_picard_nz50")
    ac.ae4_branches(mesh, r, 100, record_property, "ae4_picard_nz50")


def test_ap1p_under_picard(record_property):
    import richards_atmospheric_cases as ac
    from galerkin.richards import RichardsConvergenceError
    try:
        mesh, r = ac.column_run(50, 100, 40.0, 2 * ac.KS, solver="picard")
    except RichardsConvergenceError as exc:
        ac.report(record_property, "ap1_picard_refused", str(exc))
        return
    ac.ap1_checks(mesh, r, 100, record_property, "ap1_picard_nz50", "picard")
    assert float(np.max(np.abs(np.asarray(r.pressure_head)[-1]))) <= 1e-9


def test_ap1s_to_40_units(record_property):
    # AP1 at nz = 50 to 40 units, moved here for the time budget after the first run (post hoc; no bound changed):
    # (a), (b) and AM1-AM3 at every step, (c) at 40 units
    import richards_atmospheric_cases as ac
    mesh, r = ac.column_run(50, 100, 40.0, 2 * ac.KS)
    ac.ap1_checks(mesh, r, 100, record_property, "ap1_nz50")
    w = 2.0 / 50
    assert float(np.max(np.abs(np.asarray(r.pressure_head)[-1]))) <= 1e-9              # (c)
    assert abs(float(r.runoff_rate_per_depth["top"][-1]) / (ac.KS * w) - 1) <= 1e-8
    ac.report(record_property, "ap1_c", {"max_h": float(np.max(np.abs(np.asarray(r.pressure_head)[-1]))),
                                         "runoff_relative": float(r.runoff_rate_per_depth["top"][-1]) / (ac.KS * w)
                                         - 1})
