# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_conjugate_heat with the time-data probe (galerkin._time_data): the registered gates P2-P5 on
heat cases, the scale per region, a switch at an output time and the probe's sentence in a step-floor error
(docs/packages/galerkin/transient_conjugate_heat.md, Time-dependent data).

The cases: water at rest, 10 x 2.5 mm, the left edge held at 300 K, outputs every 100 s to 1000 s, so that the
default bound of a step (1/8 of the output interval) is 12.5 s; before the probe each pulse below was stepped over
(0 J/m) or, at fixed steps, counted whole.
"""
import warnings

import numpy as np
import pytest

from galerkin.mesh import Mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.transient_conjugate_heat import (ExcursionWarning, LoadResolutionWarning,
                                               solve_transient_conjugate_heat)

VOLUME = 0.01 * 0.0025


def strip(**loads):
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
                  prescribed_temperature={"left": 300.0}, time=np.linspace(0.0, 1000.0, 11), initial_temperature=300.0)
    return solve_transient_conjugate_heat(mesh, **(common | loads))


def pulse(t0, t1, value):
    return lambda t: value if t0 <= t <= t1 else 0.0


def quiet(run, *args, **kwargs):
    """``run`` with LoadResolutionWarning an error (the excursion of the coarse strip is not judged here)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ExcursionWarning)
        warnings.simplefilter("error", LoadResolutionWarning)
        return run(*args, **kwargs)


def test_p2_an_ambient_pulse_is_found():
    """P2: the ambient 40 K above the wall for 20 s (520-540 s) at h = 5000 W/(m^2 K) on the right edge brings
    119 J/m in by convection. Exact: the run with the switching times as breakpoints and 1 s steps (118.90985);
    the probe alone within 1e-2 (measured 118.90770, 1.8e-5, 49 steps cut). Before: 0 J/m (8e-11)."""
    convection = {"right": (5000.0, lambda t: 300.0 + pulse(520.0, 540.0, 40.0)(t))}
    found = quiet(strip, convection=convection)
    exact = quiet(strip, convection=convection, breakpoint_times=[520.0, 540.0], time_step_limit=1.0)
    gained, reference = -found.outward_convective_heat_per_depth, -exact.outward_convective_heat_per_depth
    assert reference == pytest.approx(119.0, rel=1e-2)
    assert found.probe_cut_steps > 0 and exact.probe_cut_steps == 0
    assert abs(gained - reference) <= 1e-2 * reference


@pytest.mark.parametrize("start, end, total", [(513.0, 537.0, 6000.0), (556.0, 561.0, 1250.0)])
def test_p2_source_pulses_are_found(start, end, total):
    """P2: 1e7 W/m^3 over the strip (250 W/m) for 513-537 s and 556-561 s delivers 6000 and 1250 J/m (measured
    6000.0017 and 1249.9890 with 41 and 44 steps cut; before: 0 and 0). A fixed run of one step per interval warns
    once of its one step."""
    source = dict(heat_source_density=lambda p, t: np.full(len(p), pulse(start, end, 1e7)(t)))
    r = quiet(strip, **source)
    assert r.probe_cut_steps > 0
    assert abs(r.generated_heat_per_depth - total) <= 1e-2 * total
    assert r.rejected_steps >= r.probe_cut_steps and r.time_step_limit.tolist() == [12.5] * 10
    with pytest.warns(LoadResolutionWarning, match="'heat_source_density' in 1 fixed step, the first from t = 500 s"):
        strip(**source, time_stepping="fixed")


def channel(**more):
    """Water in a 100 x 5 mm channel, the inlet (left) held at 310 K, at 300 K at first, moved at 1 mm/s for 30 s
    (520-550 s) and at rest otherwise; P1 with SUPG, 40 x 2 cells. Returns the mean rise (K) at x = 22.5 mm at
    600 s."""
    mesh = rectangle_mesh(0.1, 0.005, 40, 2)
    station = np.flatnonzero(np.abs(np.asarray(mesh.nodes)[:, 0] - 0.0225) < 1e-9)

    def velocity(x, y, t):
        return np.stack([np.full_like(x, 1e-3 if 520.0 <= t <= 550.0 else 0.0), np.zeros_like(y)], axis=-1)
    r = quiet(solve_transient_conjugate_heat, mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6,
              prescribed_velocity=velocity, prescribed_temperature={"left": 310.0}, time=np.linspace(0.0, 1000.0, 11),
              initial_temperature=300.0, **more)
    return float(np.mean(r.temperature[6][station]) - 300.0), r


@pytest.mark.slow                    # this piece's 60 s default budget
def test_p2_a_velocity_pulse_is_found():
    """P2, a regression check (not a reproduction: the station x = 22.5 mm was chosen to read about 9.9 K): the 30 s
    velocity pulse carries the inlet temperature 30 mm down the channel: 9.9 K at x = 22.5 mm (exact:
    with the switching times as breakpoints, 9.91083 K); the probe within 1e-2 (measured 9.91085 K, 28 steps cut).
    The error control alone found this pulse before the probe (9.91068 K); a fixed run of one step per interval gives
    0.85 K and warns."""
    rise, r = channel()
    exact, reference = channel(breakpoint_times=[520.0, 550.0])
    assert r.probe_cut_steps > 0 and reference.probe_cut_steps == 0
    assert exact == pytest.approx(9.9, abs=0.05)
    assert abs(rise - exact) <= 1e-2 * exact


@pytest.mark.parametrize("m", [8, 4])
def test_p3_a_square_wave_source_gives_its_mean(m):
    """P3: a square-wave source of period h/8 and h/4 (h = time_step_limit = 0.125 s, 1e5 W/m^3 on and 0 off) over
    [0, 2h]: the delivered heat is within 1e-2 of the mean (measured -4.2e-3 and 5.6e-3, 132 and 76 steps cut)."""
    h, period = 0.125, 0.125 / m
    r = quiet(strip, heat_source_density=lambda p, t: np.full(len(p), 1e5 if t % period < period / 2 else 0.0),
              time=[0.0, 2 * h], time_step_limit=h)
    mean = 0.5e5 * VOLUME * 2 * h
    assert abs(r.generated_heat_per_depth - mean) <= 1e-2 * mean


@pytest.mark.parametrize("limit", [None, 1.0, 5.0, 50.0])
def test_p4_a_smooth_source_never_warns(limit, record_property):
    """P4: 1e5 sin^2(t / 30 s) W/m^3 at any time_step_limit gives no LoadResolutionWarning. Its amount is reported
    (relative error -5.0e-5 at the defaults, -2.0e-6 at 1 s): within the scheme's tolerance read as
    relative_tolerance it is registered, not met at the defaults (page, Validation)."""
    exact = 1e5 * VOLUME * (500.0 - 7.5 * np.sin(1000.0 / 15.0))
    r = quiet(strip, heat_source_density=lambda p, t: np.full(len(p), 1e5 * np.sin(t / 30.0) ** 2),
              **({} if limit is None else dict(time_step_limit=limit)))
    record_property("relative_error", r.generated_heat_per_depth / exact - 1)
    assert abs(r.generated_heat_per_depth / exact - 1) <= 1e-4


def test_p5_data_constant_in_time_are_the_same_to_the_bit_as_numbers():
    """P5: a source, a flux and a prescribed temperature given as callables of time that do not change give the same
    run to the bit as the numbers: the probe judges them and never cuts. (Runs with numbers only are not probed; their
    digests before and after the probe are equal.)"""
    numbers = strip(heat_source_density=2e4, inward_heat_flux={"right": 500.0}, prescribed_temperature={"left": 310.0})
    callables = quiet(strip, heat_source_density=lambda p, t: np.full(len(p), 2e4),
                      inward_heat_flux={"right": lambda t: 500.0}, prescribed_temperature={"left": lambda t: 310.0})
    assert callables.probe_cut_steps == 0
    for name in ("temperature", "step_size", "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth"):
        assert np.array_equal(getattr(numbers, name), getattr(callables, name)), name


def regions_case(pulsed, regions=True):
    """A 10 x 2.5 mm water strip of two regions (left and right halves); 1000 W/m^3 steady in the right, and 9 W/m^3
    for 513-518 s in the left. Returns the generated heat (J/m) and the result."""
    mesh = layered_rectangle_mesh([0.005, 0.01], 0.0025, [4, 4], 2, ["left", "right"])
    if not regions:
        mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)

    def source(p, t):
        q = np.where(p[:, 0] > 0.005, 1000.0, 0.0)
        return q + np.where(p[:, 0] < 0.005, 9.0, 0.0) if pulsed and 513.0 <= t <= 518.0 else q
    r = quiet(solve_transient_conjugate_heat, mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6,
              prescribed_velocity=(0.0, 0.0), prescribed_temperature={"left": 300.0},
              time=np.linspace(0.0, 1000.0, 11), initial_temperature=300.0, heat_source_density=source)
    return r.generated_heat_per_depth, r


def test_a_pulse_beside_a_large_steady_source_is_judged_per_region():
    """The source's points are grouped by their region, each judged against its own scale: the pulse of 9 W/m^3 in
    the left region beside 1000 W/m^3 in the right delivers its 9 x 5 s x 1.25e-5 m^2 within 1e-2 (measured
    -9.83e-3, 11 steps cut). Without regions in the mesh the steady 1000 sets the scale and the pulse is not seen
    (the documented limit: measured 0 J/m of it)."""
    pulse_heat = 9.0 * 5.0 * 0.005 * 0.0025
    base, _ = regions_case(False)
    pulsed, r = regions_case(True)
    assert r.probe_cut_steps > 0
    assert abs((pulsed - base) - pulse_heat) <= 1e-2 * pulse_heat
    base, _ = regions_case(False, regions=False)
    pulsed, _ = regions_case(True, regions=False)
    assert abs(pulsed - base) < 0.5 * pulse_heat


def box(source, times, **more):
    """An insulated water box at rest, 10 x 2.5 mm, 4 x 2 cells: the heat added per unit area."""
    r = quiet(solve_transient_conjugate_heat, rectangle_mesh(0.01, 0.0025, 4, 2), thermal_conductivity=0.6,
              volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0), prescribed_temperature={}, time=times,
              initial_temperature=300.0, heat_source_density=source, **more)
    return r.generated_heat_per_depth / VOLUME, r


@pytest.mark.parametrize("on, exact, breaks", [(lambda t: t >= 32400.0, 54000.0, [32400.0]),
                                              (lambda t: 32400.0 <= t <= 36000.0, 3600.0, [32400.0, 36000.0])])
def test_a_switch_at_an_output_time_is_taken_one_sided(on, exact, breaks):
    """Amendment 1, A: hourly outputs over a day, a source of 1 from 9:00 (and for 9:00-10:00): the amount equals
    that of the run with breakpoint_times at the switches to 1e-9 and both are within 1e-9 of exact, without a
    warning (measured to the bit, 1.3e-16)."""
    hours = np.arange(25) * 3600.0
    found, _ = box(lambda p, t: np.full(len(p), 1.0 if on(t) else 0.0), hours)
    given, _ = box(lambda p, t: np.full(len(p), 1.0 if on(t) else 0.0), hours, breakpoint_times=breaks)
    assert found == pytest.approx(given, rel=1e-9) and given == pytest.approx(exact, rel=1e-9)


def test_a_step_floor_error_names_the_datum_and_breakpoint_times():
    """A step-floor error appends the probe's sentence: the datum it last found unresolved on a step holding the
    time, and breakpoint_times (forced here with tolerances of 1e-30, which no step meets)."""
    with pytest.raises(ValueError, match=r"fell below its floor at t = 0 s; the time-data probe found "
                                         r"'heat_source_density' changing.*breakpoint_times"):
        strip(time=[0.0, 10.0], heat_source_density=lambda p, t: np.full(len(p), 1e6 if t >= 0.0089 else 0.0),
              relative_tolerance=1e-30, temperature_tolerance=1e-30)


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_a_datum_that_is_not_finite_is_refused_with_its_time(bad):
    """R4: a flux that is not finite for 490-495 s is refused, naming the datum and a time inside the window."""
    with pytest.raises(ValueError, match=r"inward_heat_flux\['right'\] is not finite at t = 49[0-5]") as caught:
        strip(inward_heat_flux={"right": lambda t: bad if 490.0 <= t <= 495.0 else 1.0})
    assert caught.value is not None


def test_breakpoints_and_the_step_bound_are_checked():
    with pytest.raises(ValueError, match="time_step_limit must be > 0"):
        strip(time_step_limit=0.0)
    with pytest.raises(ValueError, match="breakpoint_times must be finite"):
        strip(breakpoint_times=[np.nan])
    with pytest.raises(TypeError):
        strip(time_step=1.0)
    r = strip(time_stepping="fixed", breakpoint_times=[250.0, 2000.0])
    assert r.accepted_steps == 11 and r.time_step_limit.tolist() == [100.0] * 10


# --- GJ (amendment 1, addenda 5 and 5b): jumps that the probe's two quadratures agree on ---------------------------

H = 12.5
HELD_OUT = {
    0.1: [0.7028, 0.6172, 0.5390, 0.0581, 0.3418, 0.6843, 0.3028, 0.0023, 0.9064, 0.4419, 0.0597, 0.5101, 0.0960,
          0.7842, 0.2730, 0.4779, 0.4521, 0.4375, 0.1994, 0.3661],
    0.55: [0.8659, 0.1471, 0.4184, 0.2303, 0.7382, 0.0011, 0.7215, 0.4355, 0.0935, 0.7243, 0.4502, 0.1206, 0.6497,
           0.0246, 0.0035, 0.3598, 0.4798, 0.5534, 0.7044, 0.9493],
    2.3: [0.9932, 0.3674, 0.9443, 0.4500, 0.9933, 0.8624, 0.9517, 0.2474, 0.4770, 0.9335, 0.1493, 0.4556, 0.4646,
          0.8618, 0.3979, 0.0313, 0.4611, 0.3680, 0.8241, 0.2853],
    "double": [0.0176, 0.3882, 0.8554, 0.6864, 0.0583, 0.1700, 0.2182, 0.5951, 0.6641, 0.4586, 0.8722, 0.5294,
               0.6157, 0.3357, 0.5015, 0.6514, 0.1879, 0.0050, 0.8309, 0.0538]}


def delivered(kind, on):
    """The run and the heat delivered by a load of 1 while ``on(t)``: a flux on "right" (W/m^2) or a source (W/m^3),
    per unit of the edge or the area; and whether it gave a LoadResolutionWarning."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if kind == "flux":
            r = strip(inward_heat_flux={"right": lambda t: 1.0 if on(t) else 0.0})
            heat = -r.outward_prescribed_heat_per_depth / 0.0025
        else:
            r = strip(heat_source_density=lambda p, t: np.full(len(p), 1.0 if on(t) else 0.0))
            heat = r.generated_heat_per_depth / VOLUME
    return heat, any(issubclass(w.category, LoadResolutionWarning) for w in caught)


def silent_errors(kind, runs):
    """``(L - heat) / L`` of the runs that gave no LoadResolutionWarning; ``runs`` is ``[(on, L)]``."""
    out = []
    for on, length in runs:
        heat, warned = delivered(kind, on)
        if not warned:
            out.append((length - heat) / length)
    return np.array(out)


# measured: the largest silent shortfall and excess of each set (relative), 48-50 of the 50 runs silent
GJ = {("flux", 0.3): (0.07412, 0.1107), ("flux", 1.0): (0.03641, 0.03859), ("flux", 3.6): (0.02778, 0.01597),
      ("source", 0.3): (0.05695, 0.128), ("source", 1.0): (0.04788, 0.0624), ("source", 3.6): (0.02778, 0.02133)}


@pytest.mark.slow                    # this piece's 60 s default budget
@pytest.mark.parametrize("kind, share", list(GJ))
def test_gj_a_jump_where_the_two_quadratures_agree_is_not_cut_for(kind, share):
    """GJ, registered, not met: a pulse of 1 for ``share`` h (h = 12.5 s) starting at 50 positions within the step
    [400, 412.5] s. A jump between the samples 0.2842 and 0.4281 of a step, where the samples' integral and the
    scheme's agree within 1e-2, is accepted silently, off by up to 0.0745 of the step. Gate: the largest silent
    shortfall below 1e-2. Measured (recorded here, not a gate): up to 7.4 % short and 12.8 % in excess."""
    runs = [(lambda t, a=400.0 + H * (j + 0.5) / 50: a <= t <= a + share * H, share * H) for j in range(50)]
    errors = silent_errors(kind, runs)
    short, excess = GJ[(kind, share)]
    assert errors.size >= 48
    assert errors.max() == pytest.approx(short, rel=1e-2) and -errors.min() == pytest.approx(excess, rel=1e-2)


# measured on the held-out set: (largest silent shortfall, largest silent |error|, pulses missed whole)
HELD = {("flux", 0.1): (1.0, 1.0, 5), ("flux", 0.55): (0.009287, 0.04904, 0), ("flux", 2.3): (0.02833, 0.02833, 0),
        ("flux", "double"): (0.2096, 0.2096, 0), ("source", 0.1): (1.0, 1.0, 5),
        ("source", 0.55): (0.09091, 0.09091, 0), ("source", 2.3): (0.02833, 0.02833, 0),
        ("source", "double"): (0.05695, 0.07114, 0)}


@pytest.mark.slow                    # this piece's 60 s default budget
@pytest.mark.parametrize("kind, length", list(HELD))
def test_gj_held_out_jumps(kind, length):
    """GJ's held-out set (addendum 5b, seeded 20261224, 20 phases each), registered, not met: pulses of 0.1, 0.55 and
    2.3 h and a double pulse (on for 0.2 h, off 0.25 h, on 0.15 h). A pulse of 0.1 h, shorter than a gap between the
    samples, is missed whole when it falls in one (5 of 20); the double pulse was up to 21 % short. Samples inside one
    step cannot tell every pattern of jumps from a smooth curve: declare jumps with breakpoint_times."""
    def on(a):
        if length == "double":
            return lambda t: a <= t <= a + 0.2 * H or a + 0.45 * H <= t <= a + 0.6 * H
        return lambda t: a <= t <= a + length * H
    total = 0.35 * H if length == "double" else length * H
    errors = silent_errors(kind, [(on(400.0 + p * H), total) for p in HELD_OUT[length]])
    short, largest, missed = HELD[(kind, length)]
    assert errors.size >= 19 and int(np.sum(errors == 1.0)) == missed
    assert errors.max() == pytest.approx(short, rel=1e-2) and np.abs(errors).max() == pytest.approx(largest, rel=1e-2)
