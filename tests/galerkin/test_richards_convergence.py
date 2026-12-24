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
