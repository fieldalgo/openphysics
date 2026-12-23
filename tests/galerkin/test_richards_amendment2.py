# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards, the gates of amendment 2 of its registration (section 14, after the independent review),
registered before the code changes; the bounds are the registered ones.

- 14.1 the stopping floor max(residual_tolerance x S, FACTOR eps A): REST1, REST2, RED, DRN, STR (DRNs is slow, in
  test_richards_convergence.py).
- 14.2 the flux step mean: FT1 (an exact integral), FT2 (3-point Gauss-Legendre in time on a degree-5 flux).
- 14.4 and 14.9 the warnings: WP (infiltration on upward-facing edges; silent for an upward flux through the bottom)
  and WF (front_resolution above 0.5; its silence at nz = 100 is reported, not asserted: a miss is registered, not
  met, and the threshold stays). Amendment 3 (15.2) withdraws 0.5 as the warning rule: the warning now follows
  front_conductivity_ratio above 10^2.5 (test_richards_amendment3.py); WF reports both measures.
- 14.5 and 14.6 the G2 refusals: tags that hold one edge, and the Picard refusal text.

The reference loam is van Genuchten-Mualem with theta_r 0.078, theta_s 0.43, alpha 3.6 1/m, n 1.56, Ks 2.889e-6 m/s.
Iteration counts are reported, never asserted.
"""
import math

import numpy as np
import pytest

import richards_cases as rc
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import (FRONT_CONDUCTIVITY_RATIO_LIMIT, ExponentialGardner, RichardsConvergenceError,
                               VanGenuchtenMualem, solve_richards, solve_steady_richards)

LOAM = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                          van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.889e-6)
HOUR, DAY = 3600.0, 86400.0


def report(record_property, name, value):
    record_property(name, value)
    print(f"{name}: {value}")


def z_of(mesh):
    return np.asarray(mesh.nodes)[:, 1]


def balances(r):
    """(M1, M2) of a transient result."""
    return float(np.max(np.abs(r.mass_balance_residual))), rc.m2(r)


def assert_balances(r, record_property, name):
    m1, m2 = balances(r)
    report(record_property, f"{name}_m1_m2", {"m1": m1, "m2": m2})
    assert m1 <= 1e-9 and m2 <= 1e-9, (m1, m2)


def infiltration_warnings(r):
    return [w for w in r.warnings if w.startswith("infiltration on ")]


def front_warnings(r):
    return [w for w in r.warnings if w.startswith("unresolved front")]


# ------------------------------------------------------------------------------------------------ 14.1
@pytest.mark.parametrize("solver", ["picard", "newton"])
def test_rest1_closed_hydrostatic_column(solver, record_property):
    mesh = rc.strip(1.0, 50)
    h0 = -1.0 - z_of(mesh)
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=HOUR * np.arange(25),
                       initial_pressure_head=h0, nonlinear_solver=solver)
    drift = float(np.max(np.abs(np.asarray(r.pressure_head) - h0)))
    report(record_property, f"rest1_{solver}", {"max_drift_m": drift, "substeps": int(np.max(r.substeps[1:]))})
    assert np.all(np.asarray(r.substeps)[1:] == 1) and drift <= 1e-12


@pytest.mark.parametrize("solver", ["picard", "newton"])
def test_rest2_hydrostatic_column_on_a_zero_head(solver, record_property):
    mesh = rc.strip(1.0, 50)
    h0 = -z_of(mesh)
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=HOUR * np.arange(25),
                       initial_pressure_head=h0, prescribed_pressure_head={"bottom": 0.0}, nonlinear_solver=solver)
    drift = float(np.max(np.abs(np.asarray(r.pressure_head) - h0)))
    report(record_property, f"rest2_{solver}", {"max_drift_m": drift, "substeps": int(np.max(r.substeps[1:]))})
    assert np.all(np.asarray(r.substeps)[1:] == 1) and drift <= 1e-12


def test_red_closed_redistribution_of_the_loam(record_property):
    mesh = rc.strip(1.0, 50)
    r = solve_richards(mesh, soil=LOAM, gravity_direction=rc.DOWN, time=HOUR * np.arange(241),
                       initial_pressure_head=-1.0)
    assert len(r.time) == 241
    assert np.all(np.asarray(r.substeps)[1:] == 1)
    # Post hoc: M1 and M2 are not defined for a closed run. Nothing is exchanged, so M2 is 0/0, and M1 divides a
    # rounding-sized change by a rounding-sized scale (it reads 1.0). The stored water itself is gated instead:
    # it must not change, to 1e-12 of itself.
    W = np.asarray(r.stored_water_per_depth)
    drift = float(np.max(np.abs(W - W[0]))) / float(W[0])
    report(record_property, "red", {"stored_water_drift": drift, "m1_m2": "not defined for a closed run (0/0)"})
    assert drift <= 1e-12


def test_drn_drainage_to_a_water_table(record_property):
    mesh = rc.strip(1.0, 50)
    t = 600.0 * np.arange(int(5 * DAY / 600.0) + 1)
    assert t[-1] == 5 * DAY
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=t, initial_pressure_head=-0.01,
                       prescribed_pressure_head={"bottom": 0.0})
    gap = float(np.max(np.abs(np.asarray(r.pressure_head[-1]) + z_of(mesh))))
    report(record_property, "drn", {"max_gap_from_minus_z_m": gap})
    assert gap <= 1e-6
    assert_balances(r, record_property, "drn")


def steady_ratio(r, inflow_tag, outflow_tag):
    q = r.outward_flow_rate_per_depth
    return q[outflow_tag] / -q[inflow_tag] - 1


@pytest.mark.parametrize("flux", [1e-8, 1e-9])
def test_str_steady_gardner_recharge(flux, record_property):
    mesh = rc.strip(2.0, 40)
    r = solve_steady_richards(mesh, soil=rc.FD_SOIL, gravity_direction=rc.DOWN, inward_volumetric_flux={"top": flux},
                              free_drainage=("bottom",), initial_pressure_head=-1.0)
    ratio = steady_ratio(r, "top", "bottom")
    report(record_property, f"str_recharge_{flux:g}", ratio)
    assert abs(ratio) <= 1e-6


def test_str_steady_layers_with_a_ks_contrast_of_1e6(record_property):
    # the registration's LAY with the upper Ks divided by 1e6; the top inflow (1e-12 m/s) is chosen here below the
    # upper layer's Ks (2e-12 m/s), the registration not stating it
    upper = ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=0.5,
                               saturated_hydraulic_conductivity=2e-12)
    mesh = rc.strip(2.0, 80, regions=lambda z: z > 1.0)
    r = solve_steady_richards(mesh, soil={"lower": rc.gardner(rc.LAY_LOWER), "upper": upper},
                              gravity_direction=rc.DOWN, prescribed_pressure_head={"bottom": 0.0},
                              inward_volumetric_flux={"top": 1e-12})
    ratio = steady_ratio(r, "top", "bottom")
    report(record_property, "str_layers", ratio)
    assert abs(ratio) <= 1e-6


def test_str_steady_clay_with_n_1_09(record_property):
    clay = VanGenuchtenMualem(residual_water_content=0.07, saturated_water_content=0.46, van_genuchten_alpha=1.0,
                              van_genuchten_exponent=1.09, saturated_hydraulic_conductivity=5.56e-7)
    r = solve_steady_richards(rc.strip(1.0, 50), soil=clay, gravity_direction=rc.DOWN,
                              inward_volumetric_flux={"top": 2e-7}, prescribed_pressure_head={"bottom": 0.0},
                              initial_pressure_head=-0.5)
    ratio = steady_ratio(r, "top", "bottom")
    report(record_property, "str_clay", ratio)
    assert abs(ratio) <= 1e-6


# ------------------------------------------------------------------------------------------------ 14.2
class Pulse:
    """1e-6 m/s for 0.2 < t < 0.6 day, 0 otherwise, with its exact integral over [t0, t1]."""
    rate, start, end = 1e-6, 0.2 * DAY, 0.6 * DAY

    def integral(self, points, normals, t0, t1):
        overlap = max(0.0, min(t1, self.end) - max(t0, self.start))
        return np.full(len(points), self.rate * overlap)


def test_ft1_a_pulse_inside_one_step_with_an_exact_integral(record_property):
    mesh = rc.strip(1.0, 20)
    width = 1.0 / 20
    r = solve_richards(mesh, soil=rc.FD_SOIL, gravity_direction=rc.DOWN, time=[0.0, DAY], initial_pressure_head=-1.0,
                       inward_volumetric_flux={"top": Pulse()}, free_drainage=("bottom",))
    applied = float(r.cumulative_inflow_per_depth["top"][-1]) / width
    gap = abs(applied / 0.03456 - 1)
    report(record_property, "ft1", {"applied_m": applied, "relative_gap": gap})
    assert gap <= 1e-12
    assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9


def test_ft2_a_degree_5_flux_by_gauss_legendre_in_time(record_property):
    sy = rc.SY
    end = 4 * rc.SY_UNIT
    coefficients = (0.5, 0.2, -0.3, 0.4, 0.1, 0.05)          # q / q_B in powers of t / end, up to degree 5

    def q(t):
        s = t / end
        return sy.flux * sum(c * s ** k for k, c in enumerate(coefficients))

    def q_integral(a, b):
        return sy.flux * end * sum(c * ((b / end) ** (k + 1) - (a / end) ** (k + 1)) / (k + 1)
                                   for k, c in enumerate(coefficients))

    mesh = rc.strip(sy.length, 25)
    width = sy.length / 25
    t = end * np.arange(41) / 40
    r = solve_richards(mesh, soil=rc.SY_SOIL, gravity_direction=rc.DOWN, time=t,
                       initial_pressure_head=sy.initial_head(z_of(mesh)), prescribed_pressure_head={"bottom": 0.0},
                       inward_volumetric_flux={"top": lambda points, normals, time: np.full(len(points), q(time))})
    applied = -np.diff(t) * np.asarray(r.outward_flow_rate_per_depth["top"])[1:] / width
    exact = np.array([q_integral(a, b) for a, b in zip(t[:-1], t[1:])])
    gap = float(np.max(np.abs(applied / exact - 1)))
    report(record_property, "ft2", gap)
    assert gap <= 1e-12


# ------------------------------------------------------------------------------------------------ 14.4, 14.9
def test_wp_infiltration_warning_names_the_tag(record_property):
    mesh = rc.strip(1.0, 50)
    # rain 2 Ks on the flat top over a no-flow base, from h = -1 m, ten steps of 60 s (Newton): about 0.11 m of
    # the column's pore space fills, so the run stays solvable with S_s = 0
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=60.0 * np.arange(11),
                       initial_pressure_head=-1.0, inward_volumetric_flux={"top": 2 * 9.22e-5},
                       nonlinear_solver="newton")
    found = infiltration_warnings(r)
    report(record_property, "wp", {"warnings": list(r.warnings),
                                   "largest_infiltration_head_m": float(np.nanmax(r.infiltration_head["top"]))})
    assert len(found) == 1 and "'top'" in found[0]
    assert "still forced in" in found[0] and "not physical" in found[0]


def test_wp_silent_for_an_upward_flux_through_the_bottom(record_property):
    mesh = rc.strip(1.0, 50)
    z = z_of(mesh)
    r = solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=600.0 * np.arange(7),
                       initial_pressure_head=0.3 - z, inward_volumetric_flux={"bottom": 1e-6})
    report(record_property, "wp_silent", {"largest_head_on_the_tag_m": float(np.max(r.max_flux_tag_head["bottom"])),
                                          "warnings": list(r.warnings)})
    assert float(np.max(r.max_flux_tag_head["bottom"])) > 1e-7     # the old rule would have fired
    assert not infiltration_warnings(r)
    assert np.all(np.isnan(np.asarray(r.infiltration_head["bottom"])))


def wf_run(nz):
    mesh = rc.strip(1.0, nz)
    # The Celia sand from h0 = -100 m with h = 0 on the top, 60 s steps over 15 minutes, so the front stays inside the
    # 1 m column. Over 24 hourly steps the column fills within the first hour and leaves no front. Under Celia's
    # top head of -0.75 m an element's theta range is at most (theta(-0.75) - theta_r) / (theta_s - theta_r),
    # about 0.37, below the registered 0.5. Both setups were tried before this one; the threshold was not moved.
    return solve_richards(mesh, soil=rc.CELIA, gravity_direction=rc.DOWN, time=60.0 * np.arange(16),
                          initial_pressure_head=-100.0, prescribed_pressure_head={"top": 0.0},
                          nonlinear_solver="newton")


def test_wf_front_warning(record_property):
    coarse, fine = wf_run(10), wf_run(100)
    verdict = "met" if not front_warnings(fine) else "registered, not met"
    report(record_property, "wf", {"front_resolution_nz10": coarse.front_resolution,
                                   "front_resolution_nz100": fine.front_resolution, "silence_nz100": verdict,
                                   "front_conductivity_ratio_nz10": coarse.front_conductivity_ratio,
                                   "front_conductivity_ratio_nz100": fine.front_conductivity_ratio})
    assert coarse.front_resolution > 0.5
    # amendment 3: the warning follows front_conductivity_ratio
    assert bool(front_warnings(coarse)) == (coarse.front_conductivity_ratio > FRONT_CONDUCTIVITY_RATIO_LIMIT)
    assert front_warnings(coarse)


# ------------------------------------------------------------------------------------------------ 14.5, 14.6 (G2)
def overlapping_mesh():
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    tags = dict(m.boundary_edges)
    tags["part"] = np.asarray(m.boundary_edges["bottom"])[:2]
    return Mesh(m.nodes, m.triangles, m.boundary, tags)


@pytest.mark.parametrize("arguments", [
    dict(free_drainage=("bottom", "part"), prescribed_pressure_head={"top": -1.0}),
    dict(inward_volumetric_flux={"bottom": 1e-7, "part": 1e-7}, prescribed_pressure_head={"top": -1.0}),
    dict(inward_volumetric_flux={"part": 1e-7}, free_drainage=("bottom",)),
    dict(inward_volumetric_flux={"part": 1e-7}, prescribed_pressure_head={"bottom": -1.0}),
    dict(seepage_face=("part",), prescribed_pressure_head={"bottom": -1.0}),
    dict(seepage_face=("part",), free_drainage=("bottom",)),
], ids=["drainage twice", "flux twice", "flux on drainage", "flux on a head", "seepage on a head",
        "drainage on seepage"])
def test_g2_tags_that_hold_one_edge_are_refused(arguments):
    with pytest.raises(ValueError) as error:
        solve_richards(overlapping_mesh(), soil=rc.FD_SOIL, gravity_direction=rc.DOWN, time=[0.0, 1.0],
                       initial_pressure_head=-1.0, **arguments)
    assert "'bottom'" in str(error.value) and "'part'" in str(error.value), str(error.value)


def test_g2_the_picard_refusal_names_newton():
    hint = 'nonlinear_solver="newton" may converge'
    kw = dict(soil=rc.FD_SOIL, gravity_direction=rc.DOWN, time=[0.0, 1e5], initial_pressure_head=-1.0,
              inward_volumetric_flux={"top": 5e-6}, free_drainage=("bottom",), iteration_limit=1, step_halvings=0)
    with pytest.raises(RichardsConvergenceError, match="after 0 halvings") as picard:
        solve_richards(rc.strip(2.0, 10), nonlinear_solver="picard", **kw)   # named: Newton is the default (15.5)
    assert hint in str(picard.value)
    with pytest.raises(RichardsConvergenceError) as newton:
        solve_richards(rc.strip(2.0, 10), nonlinear_solver="newton", **kw)
    assert hint not in str(newton.value)


def test_g2_the_review_s_case_where_picard_fails_and_newton_solves(record_property):
    # the review's case: sand, h0 = -10 m, rain 0.24 Ks, nz = 50 (the time grid, one step of an hour, is chosen here)
    kw = dict(soil=rc.CELIA, gravity_direction=rc.DOWN, time=[0.0, HOUR], initial_pressure_head=-10.0,
              inward_volumetric_flux={"top": 0.24 * 9.22e-5})
    with pytest.raises(RichardsConvergenceError) as picard:
        solve_richards(rc.strip(1.0, 50), nonlinear_solver="picard", **kw)   # named: Newton is the default (15.5)
    assert 'nonlinear_solver="newton" may converge' in str(picard.value)
    newton = solve_richards(rc.strip(1.0, 50), nonlinear_solver="newton", **kw)
    report(record_property, "g2_review_case", {"newton_substeps": int(np.max(newton.substeps))})
    assert len(newton.time) == 2


def test_the_rounding_floor_is_the_shared_factor():
    from galerkin import _rounding_floor, richards
    assert richards._FLOOR_FACTOR == _rounding_floor.FACTOR == 100.0
