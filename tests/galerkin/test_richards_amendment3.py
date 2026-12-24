# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards, the gates of amendment 3 of its registration (section 15, after the second independent review).

- 15.1 and 15.5: K evaluated without cancellation near saturation, and Newton as the default. The review's 15
  infiltration cases (2 m column, h = 0 on top, free drainage, 12 h, Carsel-Parrish soils) complete under the default
  solver with M1 <= 1e-9, except clay at 40 cells and 200 steps (registered, not met: refused; it completes since the
  near-saturation map of Newton's step, post hoc).
- 15.6 NW: they run with NumPy's floating-point messages turned into errors.
- 15.2 WF2 and WF3 (slow, reported): the K ratio against the infiltration error on the calibration table (met) and
  on the held-out cases (registered, not met). 15.10 withdraws the front warning: no run is warned.
- 15.3 EV: an outward flux that the soil cannot supply is refused below EVAPORATION_HEAD_LIMIT.

Iteration counts are reported, never asserted.
"""
import warnings

import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.richards import (EVAPORATION_HEAD_LIMIT, RichardsConvergenceError,
                               VanGenuchtenMualem, solve_richards)

DAY = 86400.0
DOWN = (0.0, -1.0)
#: Carsel and Parrish (1988): theta_r, theta_s, alpha (1/m), n, K_s (m/day)
CARSEL_PARRISH = {"loam": (0.078, 0.43, 3.6, 1.56, 0.2496), "silt": (0.034, 0.46, 1.6, 1.37, 0.06),
                  "clay": (0.068, 0.38, 0.8, 1.09, 0.048)}


def report(record_property, name, value):
    record_property(name, value)
    print(name, value)


def soil(name):
    tr, ts, a, n, ks = CARSEL_PARRISH[name]
    return VanGenuchtenMualem(residual_water_content=tr, saturated_water_content=ts, van_genuchten_alpha=a,
                              van_genuchten_exponent=n, saturated_hydraulic_conductivity=ks / DAY,
                              pore_connectivity=0.5)


def infiltration(name, h0, cells, steps, **options):
    mesh = rectangle_mesh(2.0 / cells, 2.0, 1, cells)
    r = solve_richards(mesh, soil=soil(name), gravity_direction=DOWN, time=np.linspace(0.0, 12 * 3600.0, steps + 1),
                       initial_pressure_head=h0, prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",),
                       **options)
    return r, 1e3 * r.cumulative_inflow_per_depth["top"][-1] / (2.0 / cells)


REVIEW = [(s, h) for s, h in (("loam", -10.0), ("loam", -3.0), ("loam", -1.0), ("silt", -1.0), ("clay", -3.0))]


#: registered, not met (2026-12-23): clay from -3 m at 40 cells and 200 steps was refused (no convergence in 100
#: iterations at t = 12521 s after 8 halvings, residual 4.2e-9 against 7.7e-16). With K exact near saturation dK/dh
#: grows without bound as h -> 0- for n = 1.09, and Newton stalled. Met since the near-saturation map of Newton's
#: step (NEAR_SATURATION_SCALE, 2026-12-24, post hoc): the run completes within the mass-balance bound below
NOT_MET = set()


#: the clay at 40 cells and 200 steps takes about 55 s since it completes (its steps are halved to the last depth
#: before the near-saturation map solves them), so it is slow
SLOW = {("clay", -3.0, 40, 200)}
CASES_15_1 = [pytest.param(*c, marks=pytest.mark.slow) if c in SLOW else c
              for c in ((name, h0, cells, steps) for cells, steps in ((20, 20), (40, 20), (40, 200))
                        for name, h0 in REVIEW)]


@pytest.mark.parametrize("name, h0, cells, steps", CASES_15_1)
def test_15_1_the_review_infiltration_completes_under_the_default_solver(name, h0, cells, steps, record_property):
    with warnings.catch_warnings():
        warnings.simplefilter("error")                           # NW (15.6): no NumPy message reaches the user
        if (name, h0, cells, steps) in NOT_MET:
            with pytest.raises(RichardsConvergenceError) as info:
                infiltration(name, h0, cells, steps)
            report(record_property, f"review_{name}_{h0:g}_{cells}_{steps}", "registered, not met: " + str(info.value))
            return
        r, mm = infiltration(name, h0, cells, steps)
    report(record_property, f"review_{name}_{h0:g}_{cells}_{steps}",
           {"infiltration_mm": mm, "iterations": int(r.iterations.sum()), "substeps": int(r.substeps.sum())})
    assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9


def test_15_5_newton_is_the_default_and_picard_stays_available():
    import inspect
    assert inspect.signature(solve_richards).parameters["nonlinear_solver"].default == "newton"
    with pytest.raises(RichardsConvergenceError, match='nonlinear_solver="newton" may converge'):
        infiltration("loam", -3.0, 20, 20, nonlinear_solver="picard")


# ------------------------------------------------------------------------------------------------ 15.2 the front
#: the calibration table of 15.2: (soil, h0, reference mm) and the cells of each run
CALIBRATION = [("silt", -5.0, 44.2, (10, 20, 40, 80, 160, 320, 640)),
               ("loam", -1.0, 134.2, (5, 10, 20, 40, 80, 160, 320))]
HELD_OUT = [("loam", -10.0, 140.26), ("silt", -1.0, 36.02), ("clay", -3.0, 24.27)]


def front_warned(r):
    return any(w.startswith("unresolved front") for w in r.warnings)


@pytest.mark.slow
def test_15_2_wf2_the_front_warning_on_the_calibration_table(record_property):
    for name, h0, reference, cells in CALIBRATION:
        for n in cells:
            r, mm = infiltration(name, h0, n, 480)
            error = mm / reference - 1.0
            report(record_property, f"wf2_{name}_{n}", {"error": error, "ratio": r.front_conductivity_ratio,
                                                         "front_resolution": r.front_resolution})
            # 15.10: the front warning is withdrawn; WF2 (met for the K ratio) is reported, and no run is warned
            assert not front_warned(r)


@pytest.mark.slow
def test_15_2_wf3_held_out_cases_are_reported():
    """Registered, not met (2026-12-23): 9 of 18 wrong under 15.1's first rule; under the exact K 7 of the 14
    completed runs wrong (silt from -1 m missed up to +57 %, false warnings within 5 % on loam from -10 m and clay at
    10 cells) and clay at 20-160 cells refused. Since the near-saturation map of Newton's step (post hoc): 9 of 18 wrong
    (clay at 10, 20 and 40 cells among them) and none refused. Reported, not asserted; the threshold is unchanged. The
    registered runs go to 160 cells (the table is on the page); the suite, which only sees that no run is warned, stops at 40."""
    wrong, refused = [], []
    for name, h0, reference in HELD_OUT:
        for n in (5, 10, 20, 40):
            try:
                r, mm = infiltration(name, h0, n, 480)
            except RichardsConvergenceError as exc:          # clay at small steps (15.1: registered, not met)
                refused.append((name, h0, n, str(exc)[-90:]))
                continue
            error = mm / reference - 1.0
            assert not front_warned(r)
            if (r.front_conductivity_ratio > 10.0 ** 2.5) != (error > 0.05):     # the withdrawn rule of 15.2
                wrong.append((name, h0, n, round(error, 4), round(r.front_conductivity_ratio, 4)))
    print("WF3 wrong cases:", len(wrong), wrong)
    print("WF3 refused runs:", len(refused), refused)


# ------------------------------------------------------------------------------------------------ 15.3 evaporation
def evaporation(rate_mm_per_day, days, steps):
    mesh = rectangle_mesh(0.5 / 50, 0.5, 1, 50)
    return solve_richards(mesh, soil=soil("silt"), gravity_direction=DOWN, time=np.linspace(0.0, days * DAY, steps + 1),
                          initial_pressure_head=-1.0, inward_volumetric_flux={"top": -rate_mm_per_day / 1e3 / DAY})


def test_15_3_ev_an_evaporation_the_soil_cannot_supply_is_refused():
    with pytest.raises(RichardsConvergenceError) as info:
        evaporation(5.0, 5, 120)
    message = str(info.value)
    assert "cannot supply that evaporation" in message and "'top'" in message, message
    assert f"below {EVAPORATION_HEAD_LIMIT:g} m" in message
    assert getattr(info.value, "evaporation_tag") == "top"
    t = float(message.split("at t = ")[1].split(" s")[0])
    assert t < 5 * DAY, t


def test_15_3_ev_a_small_evaporation_runs():
    r = evaporation(0.1, 1, 24)
    assert float(np.min(r.pressure_head[-1])) > EVAPORATION_HEAD_LIMIT
