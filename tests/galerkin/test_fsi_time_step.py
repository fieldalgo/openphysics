# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._fsi_time_step: the time-step check of the transient fluid–structure runs (W-FSI-TIME-STEP).

- The coarse time list keeps every other instant; an odd number of steps drops the last instant (uniform steps).
- d is measured against the fine run; above TIME_STEP_CHANGE the run warns and recommends its step split by 2^k,
  k = max(1, ceil(log2(d / TIME_STEP_TARGET))).
- A sudden start (first inflow off the fluid's rest by more than SUDDEN_START of the peak) is unchecked (W); a
  coarse run that fails or grows is unchecked (W); fewer than FEWEST_STEPS steps are not checked (I).
- T0/Δt below RING_STEPS adds the ringing line (I); the coarse run's warnings do not escape; it keeps no arrays.
- The solid-only first period of a clamped plate is the beam's (Euler–Bernoulli, plane strain) within 3 %.
- On a real 2D run the check leaves the result's arrays as they were.
"""
import warnings

import numpy as np
import pytest

import fsi_transient_cases as c
from galerkin import _fsi_time_step as ts
from galerkin.fsi import check_time_step_2d, interface_peak_2d, solid_first_period_2d, solve_transient_fsi_2d


def _fake(fine, coarse, n=8, **options):
    """The check with a fine run of peak ``fine`` and a coarse one of peak ``coarse`` (or an exception)."""
    seen = {}

    def solve(**kw):
        seen["time"] = np.asarray(kw["time"])
        if isinstance(coarse, Exception):
            raise coarse
        warnings.warn("the coarse run's own warning")
        return coarse

    check = ts.check_time_step(solve, {"time": np.arange(n + 1) * 0.01}, lambda upto: fine, lambda r: r, **options)
    return check, seen


def test_the_coarse_list_keeps_every_other_instant_and_drops_the_last_for_an_odd_count():
    t, end = ts.coarse_times(np.arange(9) * 0.01)
    assert np.allclose(t, np.arange(5) * 0.02, rtol=0, atol=1e-15) and end == 8
    t, end = ts.coarse_times(np.arange(10) * 0.01)
    assert np.allclose(t, np.arange(5) * 0.02, rtol=0, atol=1e-15) and end == 8
    assert ts.coarse_times(np.arange(4) * 0.01) == (None, None)


def test_the_threshold_and_the_recommended_step():
    assert ts.TIME_STEP_CHANGE == 0.04 and ts.TIME_STEP_TARGET == 0.015
    quiet, seen = _fake(1.0, 0.961)
    assert quiet.status == "silent" and quiet.codes == [] and len(seen["time"]) == 5
    loud, _ = _fake(1.0, 0.959)
    assert loud.status == "warn" and [c for c, _t in loud.codes] == ["W-FSI-TIME-STEP"]
    assert loud.change == pytest.approx(0.041, rel=1e-9)               # measured against the fine run
    assert loud.parts == 4 and loud.recommended == pytest.approx(0.0025, rel=1e-12)
    assert ts.recommended_step(0.02, 0.05) == (0.005, 4)               # ceil(log2(3.33)) = 2, not 1.74
    assert ts.recommended_step(0.02, 0.0401)[1] == 4
    assert ts.recommended_step(0.02, 0.29)[1] == 32
    text = dict(loud.codes)["W-FSI-TIME-STEP"]
    assert "judges only the largest deflection" in text and "at least of this order" in text
    assert "warns again, halve once more" in text


def test_the_coarse_run_is_compared_up_to_the_same_instant():
    asked = []
    ts.check_time_step(lambda **kw: 1.0, {"time": np.arange(8) * 0.01}, lambda upto: asked.append(upto) or 1.0,
                       lambda r: r)
    assert asked == [6]


def test_a_sudden_start_is_unchecked():
    assert ts.sudden_start(0.006, 0.1) and not ts.sudden_start(0.004, 0.1)
    check, seen = _fake(1.0, 1.0, sudden=ts.sudden_start(0.006, 0.1))
    assert check.status == "sudden" and [c for c, _t in check.codes] == ["W-FSI-TIME-STEP-UNCHECKED"]
    assert "starts suddenly" in check.codes[0][1] and not seen
    check, _ = _fake(1.0, 1.0, sudden=ts.sudden_start(0.004, 0.1))
    assert check.status == "silent"


def test_a_coarse_run_that_fails_or_grows_is_a_warning():
    failed, _ = _fake(1.0, RuntimeError("diverged"))
    assert failed.status == "failed" and [c for c, _t in failed.codes] == ["W-FSI-TIME-STEP-UNCHECKED"]
    grew, _ = _fake(1.0, 2.5)
    assert grew.status == "failed" and grew.codes[0][0] == "W-FSI-TIME-STEP-UNCHECKED"
    nan, _ = _fake(1.0, float("nan"))
    assert nan.status == "failed"


def test_too_few_steps_and_no_motion():
    few, seen = _fake(1.0, 1.0, n=3)
    assert few.status == "too few steps" and few.codes[0][0] == "I-FSI-TIME-STEP-NOT-CHECKED" and not seen
    still, _ = _fake(0.0, 0.0)
    assert still.status == "no motion" and still.codes == []


def test_the_ringing_line():
    check, _ = _fake(1.0, 1.0, first_period=0.03)                       # 3 steps of 0.01 s
    assert [c for c, _t in check.codes] == ["I-FSI-TIME-STEP-RINGING"]
    check, _ = _fake(1.0, 1.0, first_period=0.05)
    assert check.codes == []
    check, _ = _fake(1.0, 0.9, first_period=0.03)
    assert [c for c, _t in check.codes] == ["W-FSI-TIME-STEP", "I-FSI-TIME-STEP-RINGING"]


def test_the_coarse_run_leaks_no_warning_and_keeps_no_array():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        check, _ = _fake(1.0, 0.99)
    assert caught == []
    assert not any(isinstance(v, np.ndarray) for v in vars(check).values())


def test_the_last_window_and_the_force_are_reported_and_never_decide():
    def others(value):
        return lambda *args: {"last_window": value, "force": 2 * value}
    quiet = ts.check_time_step(lambda **kw: 0.99, {"time": np.arange(9) * 0.01}, lambda upto: 1.0, lambda r: r,
                               fine_others_of=others(1.0), coarse_others_of=lambda r, start: others(0.5)())
    assert quiet.status == "silent" and quiet.codes == [] and quiet.others == {}   # measured only when it warns
    loud = ts.check_time_step(lambda **kw: 0.9, {"time": np.arange(9) * 0.01}, lambda upto: 1.0, lambda r: r,
                              fine_others_of=others(1.0), coarse_others_of=lambda r, start: others(0.97)())
    assert loud.status == "warn"                                           # decided by the deflection (10 %) alone
    text = dict(loud.codes)["W-FSI-TIME-STEP"]
    assert "for information, not judged" in text and "by 3.0% (RMS" in text and "force by 3.0%" in text
    assert ts.window_start(np.arange(21) * 0.01, 20) == pytest.approx(0.19, rel=1e-12)   # the last 2 of 20 steps
    assert ts.window_start(np.arange(5) * 0.01, 4) == pytest.approx(0.04, rel=1e-12)     # one step at least
    assert ts.window_rms([0, 1, 2, 3], [5, 5, 3, 4], 2.0) == pytest.approx(np.sqrt(12.5), rel=1e-12)


def test_failing_information_numbers_leave_the_verdict():
    def broken(*args):
        raise RuntimeError("planted")
    for fine, coarse in ((broken, lambda r, start: {"last_window": 1.0, "force": 1.0}),
                         (lambda upto, start: {"last_window": 1.0, "force": 1.0}, broken), (broken, broken)):
        loud = ts.check_time_step(lambda **kw: 0.951, {"time": np.arange(9) * 0.01}, lambda upto: 1.0, lambda r: r,
                                  fine_others_of=fine, coarse_others_of=coarse)
        assert loud.status == "warn" and [c for c, _t in loud.codes] == ["W-FSI-TIME-STEP"] and loud.others == {}


def test_a_failing_period_is_none(monkeypatch):
    import galerkin.fsi as fsi

    def broken(*args, **kwargs):
        raise RuntimeError("planted")
    monkeypatch.setattr(fsi, "_Solid", broken)                          # the assembly, not the eigenvalue
    assert solid_first_period_2d(c.plate_cavity(), youngs_modulus=c.E_S, poisson_ratio=c.NU_S,
                                 solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)}) is None


def test_rise_times_of_a_table():
    assert ts.rise_times([0, 0.1, 0.4], [0, 1, 1]) == pytest.approx([0.08], rel=1e-12)
    late = ts.rise_times([0, 0.15, 0.175, 0.2, 0.4], [0, 0, 1, 0, 0])      # a late pulse
    assert late == pytest.approx([0.02], rel=1e-12)
    assert ts.rise_times([0, 0.1, 0.2], [1, 1.05, 1.0]) == []             # below 10 % of the peak


def test_the_solid_period_of_the_clamped_plate_is_the_beams():
    mesh = c.plate_cavity()
    t0 = solid_first_period_2d(mesh, youngs_modulus=c.E_S, poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S,
                               prescribed_displacement={"clamp": (0.0, 0.0)})
    length, thickness = c.PLATE["length"], c.PLATE["thickness"]
    stiffness = c.E_S / (1 - c.NU_S ** 2) * thickness ** 3 / 12
    beam = 2 * np.pi / 1.875104 ** 2 * np.sqrt(c.RHO_S * thickness * length ** 4 / stiffness)
    assert t0 == pytest.approx(beam, rel=3e-2)


def test_a_real_run_keeps_its_arrays():
    mesh = c.plate_cavity()
    def load(x, y, t):                                                 # a ramped weight on the plate
        x = np.asarray(x, float)
        return np.stack(np.broadcast_arrays(np.zeros_like(x), -50.0 * min(t / 0.04, 1.0) * np.ones_like(x)), -1)
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F,
              prescribed_velocity={"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)},
              youngs_modulus=c.E_S, poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S,
              prescribed_displacement={"clamp": (0.0, 0.0)}, body_force_density=load, time=np.arange(5) * 0.02)
    result = solve_transient_fsi_2d(mesh, **kw)
    before = np.array(result.solid.displacement, copy=True)
    check = check_time_step_2d(mesh, result, arguments=kw)
    assert np.array_equal(np.asarray(result.solid.displacement), before)
    assert check.status in ("silent", "warn") and check.fine_peak == interface_peak_2d(result, 4) > 0
    assert check.first_period is not None
    if check.status == "warn":
        assert set(check.others) == {"last_window", "force"} and all(np.isfinite(v) for v in check.others.values())


@pytest.mark.filterwarnings("ignore:the solid has a tetrahedron:UserWarning")     # the fine run's own mesh note
def test_the_3d_run_goes_through_the_same_rule():
    import fsi3d_transient_cases as fc
    import galerkin.fsi3d_transient as ft
    mesh = fc.plug_column(1)
    kw = dict(mass_density=fc.RHO_F, dynamic_viscosity=fc.MU_F, prescribed_velocity=fc.PLUG_FLOW,
              youngs_modulus=fc.YOUNGS, poisson_ratio=fc.NU, solid_mass_density=fc.RHO_S,
              prescribed_displacement=fc.PLUG_SUPPORTS, time=0.004 * np.arange(5),
              initial_displacement=fc.static_start(mesh), coupling="iqn-ils", spectral_radius=0.8,
              consistent_start=True)
    result = ft.solve_transient_fsi_3d(mesh, **kw)
    before = np.array(result.solid_displacement, copy=True)
    check = ft.check_time_step_3d(mesh, result, arguments=kw)
    assert np.array_equal(np.asarray(result.solid_displacement), before)
    assert check.status in ("silent", "warn") and check.fine_peak == ft.interface_peak_3d(result, 4) > 0
    assert check.first_period is not None and check.first_period > 0
    if check.status == "warn":
        assert set(check.others) == {"last_window", "force"} and all(np.isfinite(v) for v in check.others.values())
