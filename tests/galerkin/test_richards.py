# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: the gates of its registration (written 2026-12-23 before any engine code, with amendment 1).

Closed forms (VG, FD, FDT, LAY, LAY-W, SY, SYt, ROT, TR1-TR3), the Celia et al. (1990) van Genuchten case against
the stored 1D profile of the same scheme on a finer grid (C1, C2, MON, N1), the mass balances (M1, M2), the
saturated limits against galerkin.porous_flow (SAT1, SAT2), seepage faces (SP1, SP2), Newton against Picard in 2D
(VG2D, registered and not met), determinism (G1) and the refusals (G2). Bounds are the registered ones; measured
values are printed and recorded with record_property. Iteration counts are printed, never asserted. The slow
gates (SYs, TR3s, SP2s) and TR4 (moved for the time budget, section 9) are in test_richards_convergence.py; the
cases are built in richards_cases.py and the references are in richards_references.py. A gate the engine does not
meet is listed in docs/validation/registered-not-met.md.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import richards_cases as rc
import richards_references as rr
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
from galerkin import richards
from galerkin.richards import (ExponentialGardner, RichardsConvergenceError, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)

HERE = Path(__file__).parent


def report(record_property, name, value):
    record_property(name, value)
    print(f"{name}: {value}")


def iterations(record_property, name, result):
    its = np.asarray(result.iterations)
    value = int(its) if its.ndim == 0 else {"min": int(its[1:].min()), "max": int(its.max())}
    report(record_property, f"{name}_iterations", value)


# ------------------------------------------------------------------------------------------------ VG
def test_vg_soil_functions_against_closed_forms():
    ref = rr.CELIA_SOIL
    h = np.array([-0.1, -0.75, -1.0, -10.0])
    s = rc.CELIA
    for ours, theirs in ((s.water_content(pressure_head=h), ref.water_content(h)),
                         (s.conductivity(pressure_head=h), ref.conductivity(h)),
                         (s.capacity(pressure_head=h), ref.capacity(h))):
        assert np.max(np.abs(ours - theirs) / np.abs(theirs)) <= 1e-12
    assert abs(float(s.water_content(pressure_head=-0.75)) - 0.2003657839) <= 5e-11
    assert abs(float(s.water_content(pressure_head=-10.0)) - 0.1099367632) <= 5e-11
    for hh in h:
        d = 1e-6 * abs(hh)
        fd = (s.water_content(pressure_head=hh + d) - s.water_content(pressure_head=hh - d)) / (2 * d)
        assert abs(float(s.capacity(pressure_head=hh)) - fd) <= 1e-7 * abs(fd)
    g = rc.FD_SOIL
    gr = rr.GardnerSoil(0.06, 0.40, 1.0, 1e-5)
    hg = np.array([-0.3, -2.0, -6.0])
    for ours, theirs in ((g.water_content(pressure_head=hg), gr.water_content(hg)),
                         (g.conductivity(pressure_head=hg), gr.conductivity(hg)),
                         (g.capacity(pressure_head=hg), gr.capacity(hg))):
        assert np.max(np.abs(ours - theirs) / np.abs(theirs)) <= 1e-12
    for hh in hg:
        fd = (g.water_content(pressure_head=hh + 1e-6) - g.water_content(pressure_head=hh - 1e-6)) / 2e-6
        assert abs(float(g.capacity(pressure_head=hh)) - fd) <= 1e-7 * abs(fd)


def test_newton_derivative_of_k():
    """The dK/dh the Newton option uses, against a central difference (not a registered gate)."""
    for soil in (rc.CELIA, rc.FD_SOIL):
        for hh in (-0.05, -0.75, -3.0):
            k, dk = richards._k_and_derivative(soil, np.array([hh]))
            up = richards._k_and_derivative(soil, np.array([hh + 1e-7]))[0]
            down = richards._k_and_derivative(soil, np.array([hh - 1e-7]))[0]
            fd = (up - down) / 2e-7
            assert abs(dk[0] - fd[0]) <= 1e-6 * abs(fd[0])


# ------------------------------------------------------------------------------------------------ FD, FDT, LAY
@pytest.mark.parametrize("nz", [10, 40])
def test_fd_free_drainage_steady(nz, record_property):
    mesh, r, width = rc.free_drainage_steady(nz)
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - math.log(0.5))))
    q = r.outward_flow_rate_per_depth
    balance = abs(q["bottom"] / -q["top"] - 1)
    report(record_property, f"fd_{nz}", {"max_error_m": error, "outflow_over_inflow_minus_1": balance})
    iterations(record_property, f"fd_{nz}", r)
    assert error <= 1e-10 and balance <= 1e-12


def test_fdt_free_drainage_transient(record_property):
    mesh, r, width = rc.free_drainage_transient()
    error = float(np.max(np.abs(np.asarray(r.pressure_head[-1]) - math.log(0.5))))
    q = r.outward_flow_rate_per_depth
    balance = abs(q["bottom"][-1] / -q["top"][-1] - 1)
    report(record_property, "fdt", {"final_max_error_m": error, "outflow_over_inflow_minus_1": balance})
    iterations(record_property, "fdt", r)
    assert error <= 1e-6 and balance <= 1e-6


def test_lay_two_layers(record_property):
    errors = {nz: rc.layered(nz)[2] for nz in (20, 40, 80)}
    order = math.log2(errors[40] / errors[80])
    report(record_property, "lay", {"max_error_m": errors, "order_40_80": order})
    assert errors[80] <= 1e-4 and order >= 1.9


def test_lay_w_stored_water_at_the_interface(record_property):
    mesh, r, _, width = rc.layered(80)
    exact = width * rr.layered_steady_water(rc.LAY_LAYERS, rc.LAY_FLUX, method="quadrature")
    defect = abs(r.stored_water_per_depth / exact - 1)
    report(record_property, "lay_w_relative", defect)
    assert defect <= 1e-4


# ------------------------------------------------------------------------------------------------ SY, SYt, ROT
def test_sy_series(record_property):
    e25, e50 = rc.sy_run(25)[2], rc.sy_run(50)[2]
    orders = [math.log2(a / b) for a, b in zip(e25, e50)]
    report(record_property, "sy", {"nz25": e25, "nz50": e50, "orders": orders})
    iterations(record_property, "sy_50", rc.sy_run(50)[1])
    assert all(e <= b for e, b in zip(e50, (1.5e-2, 6e-3, 1.5e-3)))
    assert min(orders) >= 1.8


def test_syt_time_order(record_property):
    errors = [rc.sy_run(200, steps_per_unit=d)[2] for d in (40, 80, 160)]
    orders = [[math.log2(a / b) for a, b in zip(errors[i], errors[i + 1])] for i in (0, 1)]
    report(record_property, "syt", {"errors": errors, "orders": orders})
    assert min(min(o) for o in orders) >= 0.85


def test_rot_rotation_invariance(record_property):
    _, flat, _ = rc.sy_run(25)
    _, turned, _ = rc.sy_run(25, angle=math.radians(30.0))
    span = float(np.ptp(flat.pressure_head))
    head = float(np.max(np.abs(turned.pressure_head - flat.pressure_head))) / span
    rates = max(float(np.max(np.abs(np.asarray(turned.outward_flow_rate_per_depth[k]) - np.asarray(v))))
                / float(np.max(np.abs(v))) for k, v in flat.outward_flow_rate_per_depth.items())
    report(record_property, "rot", {"head_over_span": head, "rates_relative": rates})
    assert head <= 1e-9 and rates <= 1e-9


# ------------------------------------------------------------------------------------------------ Tracy
def test_tr1_tracy_steady_smooth(record_property):
    d = {n: rc.tracy_steady(-2.0, n)[1] for n in (16, 32, 64)}
    orders = {k: math.log2(d[32][k] / d[64][k]) for k in ("l2", "max")}
    report(record_property, "tr1", {"errors": d, "orders_32_64": orders})
    assert d[64]["l2"] <= 2e-4 and min(orders.values()) >= 1.9


def test_tr2_tracy_steady_dry(record_property):
    d = {n: rc.tracy_steady(-10.0, n)[1] for n in (32, 64)}
    order = math.log2(d[32]["l2_kr"] / d[64]["l2_kr"])
    report(record_property, "tr2", {"errors": d, "order_l2_kr_32_64": order})
    assert d[64]["l2_kr"] <= 4e-3 and order >= 1.2 and d[64]["l2"] <= 8e-2


def test_tr3_tracy_transient(record_property):
    mesh, r, e = rc.tracy_transient(32, 400)
    report(record_property, "tr3_l2", e)
    iterations(record_property, "tr3", r)
    assert e[0.2] <= 3.5e-3 and e[1.0] <= 1.6e-3


# ------------------------------------------------------------------------------------------------ Celia
CELIA_RECORD = HERE / "reference_values" / "richards" / "celia1990_vg_1d.json"


def stored_celia():
    data = json.loads(CELIA_RECORD.read_text(encoding="utf-8"))
    values = {v["name"]: np.asarray(v["data"]) for v in data["values"]}
    return values


def celia_front(z, theta):
    s = rc.CELIA
    crossing = 0.5 * float(s.water_content(pressure_head=-10.0) + s.water_content(pressure_head=-0.75))
    return rr.front_depth(z, theta, crossing)


def test_c1_mass_balance_ratio(record_property):
    mesh, r, width = rc.celia()
    inflow = sum(float(v[-1]) for v in r.cumulative_inflow_per_depth.values())
    stored = float(r.stored_water_per_depth[-1] - r.stored_water_per_depth[0])
    ratio = inflow / stored
    report(record_property, "c1_ratio_minus_1", ratio - 1)
    iterations(record_property, "celia_picard", r)
    assert abs(ratio - 1) <= 1e-8


def test_c2_against_the_stored_profile(record_property):
    mesh, r, width = rc.celia()
    ref = stored_celia()
    z, theta = rc.column(mesh, r.water_content[-1])
    front = celia_front(z, theta)
    infiltration = float(r.cumulative_inflow_per_depth["top"][-1]) / width
    theta_ref = np.interp(z, ref["elevation"], ref["water_content"])
    init = float(rc.CELIA.water_content(pressure_head=-10.0))
    gap = np.trapezoid(np.abs(theta - theta_ref), z) / np.trapezoid(np.abs(theta_ref - init), z)
    measured = {"front_cm": front * 100, "reference_front_cm": float(ref["front_depth"][0]) * 100,
                "infiltration_cm": infiltration * 100, "profile_gap": float(gap)}
    report(record_property, "c2", measured)
    assert abs(front - float(ref["front_depth"][0])) <= 0.003
    assert abs(infiltration / 0.041080 - 1) <= 0.01
    assert gap <= 0.02


def test_mon_head_bounds(record_property):
    mesh, r, width = rc.celia()
    h = np.asarray(r.pressure_head)
    report(record_property, "mon", {"min_m": float(h.min()), "max_m": float(h.max())})
    assert h.min() >= -10.0 - 1e-9 and h.max() <= -0.75 + 1e-9


def test_n1_newton_equals_picard(record_property):
    _, picard, _ = rc.celia()
    _, newton, _ = rc.celia("newton")
    gap = float(np.max(np.abs(newton.pressure_head - picard.pressure_head)))
    decidable = bool(np.all(np.asarray(picard.substeps)[1:] == 1) and np.all(np.asarray(newton.substeps)[1:] == 1))
    report(record_property, "n1", {"max_gap_m": gap, "decidable": decidable})
    iterations(record_property, "celia_newton", newton)
    assert decidable and gap <= 1e-6


# ------------------------------------------------------------------------------------------------ M1, M2
TRANSIENT_RUNS = {
    "fdt": lambda: rc.free_drainage_transient()[1],
    "sy_25": lambda: rc.sy_run(25)[1],
    "sy_50": lambda: rc.sy_run(50)[1],
    "syt_40": lambda: rc.sy_run(200, steps_per_unit=40)[1],
    "syt_80": lambda: rc.sy_run(200, steps_per_unit=80)[1],
    "syt_160": lambda: rc.sy_run(200, steps_per_unit=160)[1],
    "rot": lambda: rc.sy_run(25, angle=math.radians(30.0))[1],
    "tr3": lambda: rc.tracy_transient(32, 400)[1],
    "celia": lambda: rc.celia()[1],
    "celia_newton": lambda: rc.celia("newton")[1],
    "sp1": lambda: rc.lysimeter()[1],
    "sat2": lambda: sat2()[0],
    "vg2d_picard": lambda: rc.vg2d("picard")[1],
    "vg2d_newton": lambda: rc.vg2d("newton")[1],
}


@pytest.mark.parametrize("name", list(TRANSIENT_RUNS))
def test_m1_m2_mass_balance(name, record_property):
    r = TRANSIENT_RUNS[name]()
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    m2 = rc.m2(r)
    report(record_property, f"m1_m2_{name}", {"m1": m1, "m2": m2, "steps_above_1e-6": rc.large_step_residuals(r)})
    # amendment 2, WP and WF: the infiltration warning is silent on every registered transient run (asserted); the
    # front warning's silence is reported (a miss is registered, not met, with front_resolution; the threshold stays)
    front = "met" if not [w for w in r.warnings if w.startswith("unresolved front")] else "registered, not met"
    report(record_property, f"wf_silence_{name}", {"front_resolution": float(r.front_resolution), "verdict": front})
    assert not [w for w in r.warnings if w.startswith("infiltration on ")], r.warnings
    assert m1 <= 1e-9 and m2 <= 1e-9


# ------------------------------------------------------------------------------------------------ SAT1, SAT2
RHO, G, MU, KS = 1000.0, 9.81, 1e-3, 1e-5
SAT_SOIL = ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=1.0,
                              saturated_hydraulic_conductivity=KS)


def test_sat1_saturated_steady_equals_darcy(record_property):
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)
    r = solve_steady_richards(mesh, soil=SAT_SOIL, gravity_direction=rc.DOWN,
                              prescribed_pressure_head={"left": 5.0, "right": 4.0})
    d = solve_darcy(mesh, permeability=KS * MU / (RHO * G), dynamic_viscosity=MU,
                    prescribed_pore_pressure={"left": RHO * G * 5.0, "right": RHO * G * 4.0},
                    fluid_mass_density=RHO, gravitational_acceleration=(0.0, -G))
    h = np.asarray(r.pressure_head)
    assert h.min() > 0
    head = float(np.max(np.abs(h - np.asarray(d.pore_pressure) / (RHO * G)))) / 1.0
    rates = max(abs(r.outward_flow_rate_per_depth[t] - d.outward_volumetric_flow_rate_per_depth[t])
                / abs(d.outward_volumetric_flow_rate_per_depth[t]) for t in ("left", "right"))
    report(record_property, "sat1", {"head_over_span": head, "rates_relative": rates})
    assert head <= 1e-10 and rates <= 1e-10


def sat2():
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)
    t = np.linspace(0.0, 5.0, 11)
    r = solve_richards(mesh, soil=SAT_SOIL, gravity_direction=rc.DOWN, time=t, initial_pressure_head=4.5,
                       prescribed_pressure_head={"left": 5.0, "right": 4.0}, specific_storage=1e-4,
                       mass="consistent")
    d = solve_transient_darcy(mesh, permeability=KS * MU / (RHO * G), dynamic_viscosity=MU,
                              storage_coefficient=1e-4 / (RHO * G), time=t, initial_pore_pressure=RHO * G * 4.5,
                              prescribed_pore_pressure={"left": RHO * G * 5.0, "right": RHO * G * 4.0},
                              fluid_mass_density=RHO, gravitational_acceleration=(0.0, -G),
                              time_integration="backward_euler")
    return r, d


def test_sat2_saturated_transient_equals_transient_darcy(record_property):
    r, d = sat2()
    h = np.asarray(r.pressure_head)
    assert h.min() > 0
    head = float(np.max(np.abs(h - np.asarray(d.pore_pressure) / (RHO * G))))
    rates = max(float(np.max(np.abs(np.asarray(r.outward_flow_rate_per_depth[t])[1:]
                                    - np.asarray(d.outward_volumetric_flow_rate_per_depth[t])[1:])
                             / np.abs(np.asarray(d.outward_volumetric_flow_rate_per_depth[t])[1:])))
                for t in ("left", "right"))
    report(record_property, "sat2", {"head_over_span": head, "rates_relative": rates})
    assert head <= 1e-10 and rates <= 1e-10


# ------------------------------------------------------------------------------------------------ SP1
def test_sp1_lysimeter_seepage(record_property):
    mesh, r, width = rc.lysimeter()
    active = np.asarray(r.seepage_active["bottom"])
    nodes = np.asarray(r.seepage_nodes["bottom"])
    h = np.asarray(r.pressure_head)[:, nodes]
    out = np.asarray(r.outward_flow_rate_per_depth["bottom"])
    inflow = 0.5e-5 * width
    head_tol, res_tol = 1e-8, 1e-10
    inactive = ~active.any(axis=1)
    a_ok = bool(np.all(out[inactive] == 0.0) and np.all(h[~active] <= 10 * head_tol))
    # the rate scale of 12.3: |dW|/dt + sum of |tag rates|, per step
    dt = np.diff(r.time)
    dW = np.abs(np.diff(r.stored_water_per_depth))
    rates = np.abs(np.array([np.asarray(v)[1:] for v in r.outward_flow_rate_per_depth.values()])).sum(axis=0)
    scale = np.concatenate([[np.inf], dW / dt + rates])
    seeping = active.any(axis=1)
    b_ok = bool(np.all(h[active] == 0.0) and np.all(out[seeping] >= -10 * res_tol * scale[seeping]))
    ratio = abs(out[-1] / inflow - 1)
    z, hz = rc.column(mesh, r.pressure_head[-1])
    d = float(np.max(np.abs(hz - rr.water_table_steady_head(rr.SY_SOIL, 0.5e-5, z))))
    first = float(r.time[np.argmax(active.any(axis=1))] / rc.SY_UNIT)
    report(record_property, "sp1", {"a": a_ok, "b": b_ok, "c_ratio_minus_1": ratio, "d_max_error_m": d,
                                    "first_active_units": first, "max_passes": int(np.max(r.seepage_passes))})
    assert a_ok and b_ok and ratio <= 1e-6 and d <= 4e-4


# ------------------------------------------------------------------------------------------------ SP2
def own_residual(mesh, h, soil):
    """Steady P1 residual sum_e K_e int grad w . (grad h - g_hat), written here (not the engine's)."""
    p = mesh.nodes[mesh.triangles]
    out = np.zeros(mesh.num_nodes)
    for t, tri in enumerate(mesh.triangles):
        x, y = p[t, :, 0], p[t, :, 1]
        area = 0.5 * ((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]))
        b = np.array([y[1] - y[2], y[2] - y[0], y[0] - y[1]]) / (2 * area)
        c = np.array([x[2] - x[1], x[0] - x[2], x[1] - x[0]]) / (2 * area)
        k = float(np.mean(soil.conductivity(pressure_head=h[tri])))
        gx, gy = b @ h[tri], c @ h[tri] + 1.0                     # grad h - g_hat with g_hat = (0, -1)
        out[tri] += abs(area) * k * (b * gx + c * gy)
    return out


@pytest.mark.parametrize("alpha", [5.0, 10.0, 20.0])
def test_sp2_dam_seepage(alpha, record_property):
    mesh, r, soil = rc.dam(alpha)
    h = np.asarray(r.pressure_head)
    q = -r.outward_flow_rate_per_depth["upstream"]
    kirchhoff = rc.kirchhoff_discharge(mesh, h, alpha)
    defect = abs(kirchhoff / q - 1)
    nodes = np.asarray(r.seepage_nodes["seepage"])
    res = own_residual(mesh, h, soil)
    scale = sum(abs(v) for v in r.outward_flow_rate_per_depth.values())
    on = h[nodes] == 0.0
    complementarity = bool(np.all(h[nodes][~on] <= 10 * 1e-8) and np.all(-res[nodes][on] >= -10 * 1e-10 * scale))
    flagged = np.asarray(r.seepage_active["seepage"])
    reported = bool(np.all(h[nodes][~flagged] <= 1e-7) and np.all(h[nodes][flagged] == 0.0))
    q_d = rr.rectangular_dam_discharge(1e-5, 2.0, 1.0, 0.2)
    report(record_property, f"sp2_{alpha:g}", {"Q": q, "Q_D": q_d, "excess": q - q_d, "kirchhoff_defect": defect,
                                               "a_reported": reported, "d_state": complementarity,
                                               "active_nodes": int(on.sum())})
    iterations(record_property, f"sp2_{alpha:g}", r)
    assert reported and complementarity and defect <= 5e-4 and q > q_d


def test_sp2_c_capillary_excess_decreases(record_property):
    q_d = rr.rectangular_dam_discharge(1e-5, 2.0, 1.0, 0.2)
    excess = [-rc.dam(a)[1].outward_flow_rate_per_depth["upstream"] - q_d for a in (5.0, 10.0, 20.0)]
    report(record_property, "sp2_c_excess", excess)
    assert excess[0] > excess[1] > excess[2] > 0


# ------------------------------------------------------------------------------------------------ VG2D
# VG2D is registered, not met: modified Picard does not converge on the first step (its iterates alternate between
# two states, the patch nodes near +8 m and near -2 m), so the step is halved and the two runs no longer solve the
# same discrete equations. The verdict and the numbers are printed, not asserted; Newton's single substeps and the
# balances of both runs (M1, M2 above) are asserted. docs/packages/galerkin/richards.md records it.
def test_vg2d_newton_against_picard(record_property):
    _, picard = rc.vg2d("picard")
    _, newton = rc.vg2d("newton")
    gap = float(np.max(np.abs(newton.pressure_head - picard.pressure_head)))
    sub = {"picard": int(np.max(picard.substeps)), "newton": int(np.max(newton.substeps))}
    met = sub == {"picard": 1, "newton": 1} and gap <= 1e-6
    report(record_property, "vg2d", {"max_gap_m": gap, "largest_substeps": sub,
                                     "verdict": "met" if met else "registered, not met"})
    iterations(record_property, "vg2d_newton", newton)
    assert sub["newton"] == 1


# ------------------------------------------------------------------------------------------------ G1
def digest(result):
    h = hashlib.sha256()
    for name in ("pressure_head", "water_content", "darcy_flux", "stored_water_per_depth", "mass_balance_residual"):
        h.update(np.ascontiguousarray(getattr(result, name)).tobytes())
    for tag, v in sorted(result.outward_flow_rate_per_depth.items()):
        h.update(tag.encode() + np.ascontiguousarray(v).tobytes())
    return h.hexdigest()


FRESH = """
import hashlib, sys
import numpy as np
import richards_cases as rc
sys.path.insert(0, {here!r})
from test_richards import digest
print(digest(rc.sy_run.__wrapped__(25)[1]), digest(rc.celia.__wrapped__()[1]))
"""


def test_g1_determinism():
    runs = [(digest(rc.sy_run.__wrapped__(25)[1]), digest(rc.celia.__wrapped__()[1])) for _ in range(2)]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), OPENBLAS_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", FRESH.format(here=str(HERE))], capture_output=True, text=True,
                         env=env, check=True).stdout.split()
    assert runs[0] == runs[1] == tuple(out)


# ------------------------------------------------------------------------------------------------ G2
def small_strip():
    return rc.strip(1.0, 4)


def kw(**over):
    base = dict(soil=rc.FD_SOIL, gravity_direction=rc.DOWN, time=[0.0, 1.0], initial_pressure_head=-1.0,
                prescribed_pressure_head={"bottom": -1.0})
    base.update(over)
    return base


def test_g2_refusals():
    m = small_strip()
    regions = rc.strip(1.0, 4, regions=lambda z: z > 0.5)
    solve_richards(m, **kw())                                  # the base call is valid
    refused = [
        (ValueError, lambda: solve_richards(object(), **kw())),
        (ValueError, lambda: solve_richards(regions, **kw(soil={"lower": rc.FD_SOIL}))),
        (ValueError, lambda: solve_richards(regions, **kw(soil={"lower": rc.FD_SOIL, "upper": rc.FD_SOIL,
                                                                "other": rc.FD_SOIL}))),
        (TypeError, lambda: solve_richards(m, **kw(soil=rr.SY_SOIL))),
        (ValueError, lambda: solve_richards(m, **kw(gravity_direction=(0.0, -2.0)))),
        (ValueError, lambda: solve_richards(m, **kw(prescribed_pressure_head={"nowhere": 0.0}))),
        (ValueError, lambda: solve_richards(m, **kw(seepage_face=("bottom",)))),
        (ValueError, lambda: solve_richards(m, **kw(prescribed_pressure_head={"bottom": 0.0, "left": -1.0}))),
        (ValueError, lambda: solve_richards(m, **kw(free_drainage=("top",)))),
        (ValueError, lambda: solve_richards(m, **kw(element_order=2))),
        (ValueError, lambda: solve_richards(m, **kw(time_integration="bdf2"))),
        (ValueError, lambda: solve_richards(m, **kw(mass="diagonal"))),
        (ValueError, lambda: solve_richards(m, **kw(nonlinear_solver="anderson"))),
        (ValueError, lambda: solve_richards(m, **kw(time=[1.0, 1.0]))),
        (ValueError, lambda: solve_richards(m, **kw(time=[0.0]))),
        (ValueError, lambda: solve_richards(m, **kw(initial_pressure_head=np.nan))),
        (ValueError, lambda: solve_steady_richards(m, soil=rc.FD_SOIL, gravity_direction=rc.DOWN,
                                                   inward_volumetric_flux={"top": 1e-6})),
        (ValueError, lambda: solve_richards(m, **kw(initial_pressure_head=0.5, prescribed_pressure_head=None,
                                                    inward_volumetric_flux={"top": 1e-6}))),
        (ValueError, lambda: solve_richards(rc.strip(1.0, 200), soil=rc.CELIA, gravity_direction=rc.DOWN,
                                            time=[0.0, 3600.0], initial_pressure_head=-10.0,
                                            prescribed_pressure_head={"top": -0.75}, iteration_limit=2,
                                            step_halvings=1)),
        (TypeError, lambda: solve_richards(m, **kw(time="1 s"))),
        (TypeError, lambda: solve_richards(m, **kw(prescribed_pressure_head={"bottom": "1 m"}))),
        (TypeError, lambda: solve_richards(m, **kw(specific_storage="1e-4 1/m"))),
    ]
    for kind, call in refused:
        with pytest.raises(kind):
            call()
    with pytest.raises(ValueError, match="t = "):
        refused[18][1]()
    for bad in (dict(residual_water_content=0.5, saturated_water_content=0.4), dict(gardner_alpha=0.0),
                dict(saturated_hydraulic_conductivity=-1.0)):
        args = dict(residual_water_content=0.05, saturated_water_content=0.4, gardner_alpha=1.0,
                    saturated_hydraulic_conductivity=1e-5)
        with pytest.raises(ValueError):
            ExponentialGardner(**{**args, **bad})
    vg = dict(residual_water_content=0.1, saturated_water_content=0.4, van_genuchten_alpha=1.0,
              van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=1e-5)
    for bad in (dict(van_genuchten_exponent=1.0), dict(saturated_water_content=1.2), dict(pore_connectivity=np.inf),
                dict(van_genuchten_alpha=-1.0)):
        with pytest.raises(ValueError):
            VanGenuchtenMualem(**{**vg, **bad})
    with pytest.raises(TypeError):
        VanGenuchtenMualem(**{**vg, "van_genuchten_alpha": "1 1/m"})
    up = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges)
    with pytest.raises(ValueError, match="facing against gravity"):
        solve_steady_richards(up, soil=rc.FD_SOIL, gravity_direction=rc.DOWN, free_drainage=("top",),
                              prescribed_pressure_head={"bottom": 0.0})


def test_g2_convergence_failures_raise_richards_convergence_error():
    # The registered G2 case fails in its first half step or its second (t = 1800 or 3600 s, a plain float in the
    # message). The two non-convergence cases raise RichardsConvergenceError (a ValueError); every other refusal stays a plain
    # ValueError, so a caller can tell a failed solve from invalid input.
    assert issubclass(RichardsConvergenceError, ValueError) and "RichardsConvergenceError" in richards.__all__
    with pytest.raises(RichardsConvergenceError, match=r"^solve_richards: the step to t = (1800|3600)\.0 s failed "
                                                       r"after 1 halvings: "):
        solve_richards(rc.strip(1.0, 200), soil=rc.CELIA, gravity_direction=rc.DOWN, time=[0.0, 3600.0],
                       initial_pressure_head=-10.0, prescribed_pressure_head={"top": -0.75}, iteration_limit=2,
                       step_halvings=1)
    with pytest.raises(RichardsConvergenceError, match=r"^solve_steady_richards: no converged solution at "
                                                       r"continuation step 1 of 4: "):
        solve_steady_richards(small_strip(), soil=rc.FD_SOIL, gravity_direction=rc.DOWN,
                              inward_volumetric_flux={"top": 0.5e-5}, free_drainage=("bottom",),
                              initial_pressure_head=-1.0, iteration_limit=1)
    for refusal in (lambda: solve_richards(small_strip(), **kw(gravity_direction=(0.0, -2.0))),
                    lambda: solve_steady_richards(small_strip(), soil=rc.FD_SOIL, gravity_direction=rc.DOWN,
                                                  inward_volumetric_flux={"top": 1e-6})):
        with pytest.raises(ValueError) as error:
            refusal()
        assert not isinstance(error.value, RichardsConvergenceError)
