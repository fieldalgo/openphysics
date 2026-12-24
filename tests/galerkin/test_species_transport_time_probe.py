# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-data probe in a 2D transient species run: a closed box with a uniform source (the concentration stays
uniform, so the amount added is the time integral of the source, per unit area) and loads that change within a
step. The gates are the registered P1 and P3-P6 and the species case of P2."""
import re
import time as wall
import warnings

import numpy as np
import pytest

from galerkin import _time_data
from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh

SPECIES = st.DilutedSpecies(name="A", diffusion_coefficient=1e-3)


def closed_box(source, time, cells=4, **kwargs):
    """The run and its LoadResolutionWarnings: a closed unit box, a uniform source ``source(t)`` mol/(m^3 s)."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = st.solve_species_transport(
            rectangle_mesh(1.0, 1.0, cells, cells), species=[SPECIES], initial_concentration={"A": 0.0},
            time=time, species_source_density={"A": lambda p, t: np.full(p.shape[:-1], source(t))}, **kwargs)
    found = [w for w in caught if issubclass(w.category, st.LoadResolutionWarning)]
    assert result.balance["A"]["source"] == pytest.approx(result.balance["A"]["accumulation"], rel=1e-9)
    return result, found


def box(a, b):
    return lambda t: 1.0 if a <= t <= b else 0.0


def test_p1_a_pulse_is_added_by_the_probe_alone_and_exactly_at_its_breakpoints():
    """P1: a source 1 for 5 <= t <= 6 s, outputs [0, 10]. Without breakpoints the probe cuts the steps over the
    switches: 1.000000015 (86 cuts), within 1e-2. With breakpoints [5, 6]: 1 to 1e-15 and no cut, adaptive or
    fixed."""
    result, found = closed_box(box(5.0, 6.0), [0.0, 10.0])
    assert abs(result.balance["A"]["accumulation"] - 1.0) <= 1e-2
    assert result.probe_cut_steps > 0 and result.rejected_steps >= result.probe_cut_steps and not found
    assert result.time_step_limit.tolist() == [10.0 / 8]
    for stepping in ("adaptive", "fixed"):
        result, found = closed_box(box(5.0, 6.0), [0.0, 10.0], breakpoint_times=[5.0, 6.0], time_stepping=stepping)
        assert abs(result.balance["A"]["accumulation"] - 1.0) <= 1e-6
        assert result.probe_cut_steps == 0 and not found


def test_p2_a_10_s_pulse_at_30_s_of_100_s():
    """P2 (the species case): a source 1 for 30 <= t <= 40 s in outputs [0, 100] (default time_step_limit 12.5 s): 10
    within 1e-2 (9.9999995)."""
    result, found = closed_box(box(30.0, 40.0), [0.0, 100.0], cells=2)
    assert abs(result.balance["A"]["accumulation"] - 10.0) <= 1e-2 and not found


@pytest.mark.parametrize("m", [8, 4])
def test_p3_square_waves_of_period_time_step_limit_over_8_and_4(m):
    """P3: a square wave of period h/m, h = time_step_limit = 0.125 s, mean 1/2, over [0, 2 h]: the amount is within
    1e-2 of the mean over the run (1.6e-7 and 4.7e-7 of it). The run ends where the wave switches on; that output time
    is taken one-sided (amendment 1, A2), so the last step is no longer cut to the floor and warned."""
    h = 0.125
    result, found = closed_box(lambda t: 1.0 if np.mod(t * m / h, 1.0) < 0.5 else 0.0, [0.0, 2 * h], cells=1,
                               time_step_limit=h)
    assert abs(result.balance["A"]["accumulation"] - 0.5 * 2 * h) <= 1e-2 * 0.5 * 2 * h
    assert result.probe_cut_steps > 0 and result.step_sizes.max() <= h * (1 + 1e-12)
    assert not found


@pytest.mark.parametrize("time_step_limit", [None, 0.05, 0.3, 1.0, 3.0, 10.0])
def test_p4_a_smooth_source_never_warns(time_step_limit):
    """P4: sin^2 t over [0, 10] s at any time_step_limit gives no LoadResolutionWarning; with relative and concentration
    tolerances 1e-3, so that the steps reach time_step_limit, the amount is within 1e-3 of exact (at most 6.5e-4; the
    scheme alone, without the probe, 9.9e-4). At the default tolerances the amount's error is the scheme's own
    (1.3e-6 to 1.0e-5 of it, with or without the probe)."""
    exact = 5.0 - np.sin(20.0) / 4
    result, found = closed_box(lambda t: np.sin(t) ** 2, [0.0, 10.0], cells=1, time_step_limit=time_step_limit,
                               relative_tolerance=1e-3, concentration_tolerance=1e-3)
    assert not found
    assert abs(result.balance["A"]["accumulation"] - exact) <= 1e-3 * exact


def test_p5_data_constant_in_time_are_not_probed(monkeypatch):
    """P5: numbers, a constant velocity, prescribed values and mass transfer are not probed: the run is the same to the
    bit with the probe given nothing, and every step is bounded by time_step_limit alone."""
    mesh = rectangle_mesh(1.0, 0.5, 4, 2)
    b = st.DilutedSpecies(name="B", diffusion_coefficient=2e-2)
    kwargs = dict(species=[SPECIES, b], initial_concentration={"A": 1.0, "B": 0.0}, time=[0.0, 1.0, 2.0],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.7)],
                  advection_velocity=[0.1, 0.0], species_source_density={"A": 2.0},
                  prescribed_concentration={"left": {"A": 1.0, "B": 0.0}}, inward_species_flux={"top": {"B": 0.5}},
                  mass_transfer={"right": {"A": st.MassTransfer(mass_transfer_coefficient=0.1,
                                                                bulk_concentration=1.0)}})
    probed = []
    real = st._Problem.time_probe
    monkeypatch.setattr(st._Problem, "time_probe",
                        lambda problem, *a, **k: probed.append(real(problem, *a, **k)) or probed[-1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", st.CellPecletWarning)
        on = st.solve_species_transport(mesh, **kwargs)
        monkeypatch.setattr(st._Problem, "time_probe", lambda problem, *a, **k: _time_data.DataProbe({}))
        off = st.solve_species_transport(mesh, **kwargs)
    assert not probed[0].active and on.probe_cut_steps == 0
    assert np.array_equal(on.step_sizes, off.step_sizes) and on.rejected_steps == off.rejected_steps
    for a, c in zip(on.states, off.states):
        assert all(np.array_equal(a.concentration[n], c.concentration[n]) for n in ("A", "B"))
    assert on.step_sizes.max() <= 1.0 / 8 * (1 + 1e-12)


def test_the_probed_data_are_the_callables_of_time():
    """Sources and fluxes given as callbacks and a velocity callback are probed, each under its own name; a
    prescribed concentration's callback of the nodes is not."""
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    problem = st._Problem(mesh, [SPECIES], [], lambda x, y, t: (0.0 * x + t, 0.0 * y), None,
                          {"right": {"A": lambda nodes: nodes[:, 1]}}, {"left": {"A": lambda p, t: t + 0 * p[..., 0]}},
                          None, None, {"A": lambda p, t: np.ones(p.shape[:-1])}, "none", True)
    probe = problem.time_probe()
    assert set(probe.data) == {"species_source_density['A']", "inward_species_flux['left']['A']",
                               "advection_velocity"}
    assert all(kind == _time_data.RATE for kind, _ in probe.data.values())


def test_fixed_steps_warn_once_with_the_count_and_the_first_time():
    """A fixed run (34 steps of 10/34 s) over the pulse at 5-6 s takes it as its stage times see it (0.88) and warns
    once, naming the source; with the switching times as breakpoints it does not warn."""
    result, found = closed_box(box(5.0, 6.0), [0.0, 10.0], cells=1, time_stepping="fixed", time_step_limit=0.3)
    assert len(found) == 1 and result.probe_cut_steps == 0
    assert "species_source_density['A']" in str(found[0].message) and "1 fixed step," in str(found[0].message)
    assert "the first from t = 5 s" in str(found[0].message)
    assert result.time_step_limit.tolist() == [0.3]
    _, found = closed_box(box(5.0, 6.0), [0.0, 10.0], cells=1, time_stepping="fixed", time_step_limit=0.3,
                          breakpoint_times=[5.0, 6.0])
    assert not found


def test_a_switch_at_the_end_of_the_run_is_taken_one_sided():
    """A source that switches on at the run's end: the last step's end stage saw it at every size, so the step was
    halved down to the floor and warned. The probe now finds it resolved with that stage 1e-9 of the step inside the
    end (amendment 1, A2), as at a breakpoint: no cut, no warning, nothing added."""
    result, found = closed_box(lambda t: 1.0 if t >= 1.0 else 0.0, [0.0, 1.0], cells=1)
    assert not found and result.probe_cut_steps == 0
    assert result.balance["A"]["accumulation"] == 0.0


@pytest.mark.slow
def test_p6_seeded_pulses_of_a_fifth_to_half_a_step_are_detected():
    """P6 (held out; run once, numbers recorded, never retuned): 200 pulses of amplitude 1, width uniform in 0.2-0.5 h
    and phase uniform in the step that the probe judges (h = time_step_limit = 1 s; the run's steps are h there):
    every one is detected (cut or warned), and the amount is within 1e-2 of the width (relative) where cut. The
    detection rate of 200 pulses of 0.05-0.2 h is reported, not gated."""
    h = 1.0
    run = lambda source: closed_box(source, [0.0, 12.0], cells=1, time_step_limit=h)
    reference, _ = run(lambda t: 0.0)
    edges = np.concatenate([[0.0], np.cumsum(reference.step_sizes)])
    k = int(np.flatnonzero(edges >= 6.0)[0])
    assert reference.step_sizes[k] == pytest.approx(h, rel=1e-12)
    start = edges[k]
    rng = np.random.default_rng(20261223)

    def detected(widths):
        out = []
        for share, phase in zip(widths, rng.uniform(0.0, 1.0, widths.size)):
            a, w = start + phase * h, share * h
            result, found = run(box(a, a + w))
            cut = result.probe_cut_steps > 0
            error = abs(result.balance["A"]["accumulation"] - w) / w
            out.append((cut or bool(found), cut, error))
        return out

    gated = detected(rng.uniform(0.2, 0.5, 200))
    short = detected(rng.uniform(0.05, 0.2, 200))
    errors = [e for _, cut, e in gated if cut]
    print(f"P6: 0.2-0.5 h: {sum(d for d, _, _ in gated)}/200 detected, {len(errors)} cut, largest relative error "
          f"where cut {max(errors):.3g}; 0.05-0.2 h: {sum(d for d, _, _ in short)}/200 detected")
    assert all(d for d, _, _ in gated)
    assert max(errors) <= 1e-2


# --- amendment 1 of the registration (and its two addenda) ---------------------------------------------------------


NOISE = {"sin^2 + cos^2 - 1": lambda t: np.sin(t) ** 2 + np.cos(t) ** 2 - 1,
         "exp(-t) exp(t) - 1": lambda t: np.exp(-t) * np.exp(t) - 1}
NAME = "species_source_density['A']"


def bounded(monkeypatch, solves=3000):
    """Stop a run that takes more than ``solves`` step solves (before the amendment the noise runs crawled)."""
    real, count = st._tr_bdf2, [0]

    def counted(*args, **kwargs):
        count[0] += 1
        if count[0] > solves:
            raise AssertionError(f"more than {solves} step solves")
        return real(*args, **kwargs)
    monkeypatch.setattr(st, "_tr_bdf2", counted)


@pytest.mark.parametrize("noise", list(NOISE))
def test_g1_data_zero_up_to_rounding_finish(noise, monkeypatch):
    """G1: values 0 and a few 1e-16 never resolved against their own scale, so every step was halved to the floor
    (t = 5.7e-7 s after 20 s of wall time). They do not localize under halving and their unresolved part is below
    concentration_tolerance: 0.1 s, no cut, no warning, adaptive or fixed."""
    bounded(monkeypatch)
    start = wall.perf_counter()
    result, found = closed_box(NOISE[noise], [0.0, 10.0])
    assert wall.perf_counter() - start <= 15.0
    assert abs(result.balance["A"]["accumulation"]) <= 1e-14 and not found and result.probe_cut_steps <= 20
    result, found = closed_box(NOISE[noise], [0.0, 10.0], time_stepping="fixed", time_step_limit=0.3)
    assert abs(result.balance["A"]["accumulation"]) <= 1e-14 and not found


@pytest.mark.parametrize("noise", list(NOISE))
def test_g1_noise_beside_a_real_slowly_varying_source(noise, monkeypatch):
    """G1 addition: the noise as species A's source beside 1 + 0.5 sin(0.5 t) on species B finishes in <= 5 s, B
    within 1e-5 of exact (4.4e-6 and 3.5e-6), A within 1e-14, at most 20 cuts, no warning. For sin^2 + cos^2 - 1 the
    last was registered, not met at first: its sparse rounding spikes localize in one re-test after the 32-step
    window (4 cuts), which warned that the datum changed within it. Met after addendum 3 (post hoc): the re-test
    warns only when the step's unresolved part also exceeds the datum's tolerance."""
    bounded(monkeypatch)
    b = st.DilutedSpecies(name="B", diffusion_coefficient=1e-3)
    f = NOISE[noise]
    start = wall.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = st.solve_species_transport(
            rectangle_mesh(1.0, 1.0, 4, 4), species=[SPECIES, b], initial_concentration={"A": 0.0, "B": 0.0},
            time=[0.0, 10.0], species_source_density={
                "A": lambda p, t: np.full(p.shape[:-1], f(t)),
                "B": lambda p, t: np.full(p.shape[:-1], 1.0 + 0.5 * np.sin(0.5 * t))})
    assert wall.perf_counter() - start <= 5.0
    assert abs(result.balance["B"]["accumulation"] / (11.0 - np.cos(5.0)) - 1) <= 1e-5
    assert abs(result.balance["A"]["accumulation"]) <= 1e-14 and result.probe_cut_steps <= 20
    assert not [w for w in caught if issubclass(w.category, st.LoadResolutionWarning)]


def test_g2_a_real_source_of_1e_18_is_still_resolved():
    """G2: 1e-18 sin^2 t: no warning and within 1e-3 of exact (-4.65e-4; -3.1e-3 without the probe). The first
    tiny steps near t = 0, where it contributes below 8 ulps of concentration_tolerance, are no longer cut (57 cuts
    against 53)."""
    exact = 1e-18 * (5.0 - np.sin(20.0) / 4)
    result, found = closed_box(lambda t: 1e-18 * np.sin(t) ** 2, [0.0, 10.0], cells=1)
    assert not found and abs(result.balance["A"]["accumulation"] / exact - 1) <= 1e-3


DAY = 86400.0
JUMPS = [(lambda t: 1e4 if t >= 5.0 else 0.0, [0.0, 10.0], [5.0], 5e4, "5 s"),
         (lambda t: 1.0 if 9 * 3600 <= t <= 10 * 3600 else 0.0, [0.0, DAY], [9 * 3600.0, 10 * 3600.0], 3600.0,
          "32400 s"),
         (lambda t: 1.0 if 100 * DAY <= t <= 130 * DAY else 0.0, [0.0, 365 * DAY], [100 * DAY, 130 * DAY], 30 * DAY,
          "8.64e+06 s")]


@pytest.mark.parametrize("source, time, breaks, exact, at", JUMPS)
def test_g3_a_strong_jump_that_is_not_a_breakpoint_stops_with_the_probe_sentence(source, time, breaks, exact, at):
    """G3: the probe locates the jump down to the step floor, where the error control rejects the step. The error
    names the datum, the time and breakpoint_times; with the switching times as breakpoints the runs finish."""
    with pytest.raises(st.SpeciesTransportConvergenceError) as caught:
        closed_box(source, time, cells=2)
    text = str(caught.value)
    assert "fell below its floor" in text and NAME in text and f"t = {at}" in text and "breakpoint_times" in text
    result, _ = closed_box(source, time, cells=2, breakpoint_times=breaks)
    assert abs(result.balance["A"]["accumulation"] / exact - 1) <= 1e-6


@pytest.mark.parametrize("hz", [10, 1000])
def test_g4_a_datum_that_switches_often_warns_at_1000_cuts(hz):
    """G4: a square wave of 10 Hz or 1000 Hz (mean 1/2): at the 1,000th probe cut within one output interval the
    probe warns at once (3.4 s and 3.9 s of wall time); the warning is turned into an error here to stop the run."""
    start = wall.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.LoadResolutionWarning)
        with pytest.raises(st.LoadResolutionWarning, match=re.escape(f'"{NAME}" switches often: 1000 steps cut')):
            st.solve_species_transport(
                rectangle_mesh(1.0, 1.0, 4, 4), species=[SPECIES], initial_concentration={"A": 0.0}, time=[0.0, 10.0],
                species_source_density={"A": lambda p, t: np.full(p.shape[:-1], 1.0 if np.mod(t * hz, 1.0) < 0.5
                                                                  else 0.0)})
    assert wall.perf_counter() - start <= 30.0


@pytest.mark.slow
def test_g4_the_10_hz_run_goes_on_with_one_warning():
    """G4: run to its end, 10 Hz: 18 s (11.8 s before), the amount 1.96e-6 off 5, one warning (switches often)."""
    start = wall.perf_counter()
    result, found = closed_box(lambda t: 1.0 if np.mod(t * 10, 1.0) < 0.5 else 0.0, [0.0, 10.0])
    assert wall.perf_counter() - start <= 24.0
    assert abs(result.balance["A"]["accumulation"] / 5.0 - 1) <= 1e-2
    assert len(found) == 1 and "switches often" in str(found[0].message)


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_g5_data_not_finite_between_the_stage_times_are_refused(bad):
    """G5: a value that is not finite for 4.90-4.95 s passed silently (the amount was 9.99999999999999); the probe
    now refuses a source, a flux and a velocity callback by name and time."""
    window = lambda t: bad if 4.90 <= t <= 4.95 else 1.0
    with pytest.raises(ValueError, match=re.escape(NAME) + r" is not finite at t = 4\.9\d* s"):
        closed_box(window, [0.0, 10.0], cells=1)
    with pytest.raises(ValueError, match=r"inward_species_flux\['left'\]\['A'\] is not finite at t = 4\.9\d* s"):
        st.solve_species_transport(rectangle_mesh(1.0, 1.0, 2, 2), species=[SPECIES], initial_concentration={"A": 0.0},
                                   time=[0.0, 10.0],
                                   inward_species_flux={"left": {"A": lambda q, t: np.full(q.shape[:-1], window(t))}})
    with pytest.raises(ValueError, match=r"advection_velocity is not finite at t = 4\.9\d* s"):
        st.solve_species_transport(rectangle_mesh(2.0, 1.0, 4, 2), species=[SPECIES], initial_concentration={"A": 0.0},
                                   time=[0.0, 10.0], prescribed_concentration={"left": {"A": 1.0}},
                                   advection_velocity=lambda x, y, t: np.stack([0 * x + window(t), 0 * y], axis=-1))


def two_regions(regions=True):
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    right = (mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 0.5).astype(int)
    if regions:
        mesh.regions, mesh.region_names = right, ["left", "right"]
    return mesh, (right == 0)[:, None]


@pytest.mark.parametrize("width", [0.05, 0.3])
def test_g6_a_pulse_in_one_region_beside_a_large_steady_source(width):
    """G6: 9 for ``width`` s at 5.13 s in region "left" beside 1000 in "right": each region keeps its own scale, so
    the probe cuts for the pulse (34 cuts) and its amount is within 1e-2 (2.5e-5 and 3.7e-7). Against the scale of
    the whole body (one region) the 0.05 s pulse was missed (-1, no cut)."""
    mesh, left = two_regions()

    def run(pulse):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", st.NegativeConcentrationWarning)
            return st.solve_species_transport(
                mesh, species=[SPECIES], initial_concentration={"A": 0.0}, time=[0.0, 10.0],
                species_source_density={"A": lambda q, t: np.where(left, pulse(t), 1000.0) + 0.0 * q[..., 0]})
    reference = run(lambda t: 0.0).balance["A"]["accumulation"]
    result = run(lambda t: 9.0 if 5.13 <= t <= 5.13 + width else 0.0)
    assert result.probe_cut_steps > 0
    assert abs((result.balance["A"]["accumulation"] - reference) / (9.0 * width * 0.5) - 1) <= 1e-2


def pulse(t):
    return 1.0 if 5.13 <= t <= 5.43 else 0.0


@pytest.mark.parametrize("time_step_limit", [None, 2.0])
def test_g7_flux_and_velocity_pulses_are_probed_and_resolved(time_step_limit):
    """G7: a flux pulse (1 for 0.3 s on "left", closed box) adds 0.3 within 2.0e-7 (73 or 74 cuts); a velocity
    pulse (u = (1, 0) for 0.3 s, c = 1 prescribed on "left") brings in 0.300000007 (49 cuts). A fixed run warns once
    naming each."""
    flux = dict(mesh=rectangle_mesh(1.0, 1.0, 4, 4), species=[SPECIES], initial_concentration={"A": 0.0},
                time=[0.0, 10.0], inward_species_flux={"left": {"A": lambda q, t: np.full(q.shape[:-1], pulse(t))}})
    flow = dict(mesh=rectangle_mesh(2.0, 1.0, 8, 4), species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-2)],
                initial_concentration={"A": 0.0}, time=[0.0, 10.0], prescribed_concentration={"left": {"A": 1.0}},
                advection_velocity=lambda x, y, t: np.stack([0 * x + pulse(t), 0 * y], axis=-1))
    for case, read, name in [(flux, lambda r: r.balance["A"]["accumulation"], "inward_species_flux['left']['A']"),
                             (flow, lambda r: r.balance["A"]["advective_inflow"]["left"], "advection_velocity")]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = st.solve_species_transport(time_step_limit=time_step_limit, **case)
            fixed = st.solve_species_transport(time_stepping="fixed", time_step_limit=0.3, **case)
        found = [str(w.message) for w in caught if issubclass(w.category, st.LoadResolutionWarning)]
        assert result.probe_cut_steps > 0 and abs(read(result) / 0.3 - 1) <= 1e-2
        assert len(found) == 1 and name in found[0] and "fixed step" in found[0] and fixed.probe_cut_steps == 0


@pytest.mark.parametrize("source, breaks, exact", [
    (lambda t: 1.0 if t >= 9 * 3600 else 0.0, [9 * 3600.0], 15 * 3600.0),
    (lambda t: 1.0 if 9 * 3600 <= t <= 10 * 3600 else 0.0, [9 * 3600.0, 10 * 3600.0], 3600.0)])
def test_ga_a_switch_exactly_at_an_output_time(source, breaks, exact):
    """GA: outputs every hour, a heater on from 9:00 (or 9:00-10:00). Before, both stopped at the step floor, even
    with the switching times as breakpoints (a breakpoint at an output time was not one-sided at the end of the step
    before it). Now the given breakpoint is one-sided on both sides, and without it the probe makes the output time
    a breakpoint: the same amount to the bit, within 1e-14 of exact, no cut, no warning."""
    hours = list(np.arange(25) * 3600.0)
    given, found_given = closed_box(source, hours, cells=2, breakpoint_times=breaks)
    alone, found_alone = closed_box(source, hours, cells=2)
    a, b = alone.balance["A"]["accumulation"], given.balance["A"]["accumulation"]
    assert abs(a / b - 1) <= 1e-9 and abs(b / exact - 1) <= 1e-9
    assert not found_given and not found_alone and alone.probe_cut_steps == 0


@pytest.mark.parametrize("step, warned", [(0.02, False), (0.3, False), (0.5, True)])
def test_gb_a_fixed_run_is_judged_against_the_largest_value_of_the_run(step, warned):
    """GB: sin^2 t at fixed steps of 0.02 s (3.1e-6 off) warned for its first 2 steps, judged against its small values
    near t = 0; judged at the end against its largest value over the run it is silent. At 0.5 s (0.20 % off) it warns,
    14 fixed steps (largest difference 2.1 % of that value); at 0.3 s (0.068 % off) it is silent."""
    _, found = closed_box(lambda t: np.sin(t) ** 2, [0.0, 10.0], cells=1, time_stepping="fixed", time_step_limit=step)
    assert bool(found) is warned
    if warned:
        assert len(found) == 1 and "in 14 fixed steps" in str(found[0].message)


def test_gn_noise_then_a_real_jump_inside_its_window():
    """GN: sin^2 t + cos^2 t - 1, then 1 from t = 5 s: the first step opens the window of 32 steps in which the
    datum is taken as noise, and the jump falls inside it. Before addendum 4 the error control resolved the jump
    (-4.6e-13) and one warning named the window; now the jump's step leaves the window and the probe cuts for it
    (50 cuts): 3.4e-14, no warning."""
    bounded_start = wall.perf_counter()
    result, found = closed_box(lambda t: np.sin(t) ** 2 + np.cos(t) ** 2 - 1 + (1.0 if t >= 5.0 else 0.0),
                               [0.0, 10.0])
    assert wall.perf_counter() - bounded_start <= 5.0
    assert abs(result.balance["A"]["accumulation"] / 5.0 - 1) <= 1e-2
    assert result.probe_cut_steps > 0 and not found


# --- addendum 4 (post hoc): a real change inside a noise window ----------------------------------------------------

ROUNDING = NOISE["sin^2 + cos^2 - 1"]
POSITIONS = np.linspace(20.3, 85.1, 12)


def gw_run(kind, pulse, noise=ROUNDING):
    """A closed unit box (4 x 4, D = 1e-3) over [0, 100] s with ``noise`` (rounding noise) and ``pulse``: (a) one source,
    (b) an inward flux on "left", (c) one source callable with the noise in region "left" and the pulse in "right"."""
    base = dict(species=[SPECIES], initial_concentration={"A": 0.0}, time=[0.0, 100.0])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if kind == "source":
            result = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 4, 4), species_source_density={
                "A": lambda q, t: np.full(q.shape[:-1], noise(t) + pulse(t))}, **base)
        elif kind == "flux":
            result = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 4, 4), inward_species_flux={
                "left": {"A": lambda q, t: np.full(q.shape[:-1], noise(t) + pulse(t))}}, **base)
        else:
            mesh, left = two_regions()
            result = st.solve_species_transport(mesh, species_source_density={
                "A": lambda q, t: np.where(left, noise(t), pulse(t)) + 0.0 * q[..., 0]}, **base)
    return result, [str(w.message) for w in caught if issubclass(w.category, st.LoadResolutionWarning)]


@pytest.mark.parametrize("kind", ["source", "flux", "regions"])
def test_gw_noise_alone_is_not_cut_for(kind):
    result, found = gw_run(kind, lambda t: 0.0)
    assert result.probe_cut_steps == 0 and not found


@pytest.mark.parametrize("kind, share", [("source", 1.0), pytest.param("regions", 0.5, marks=pytest.mark.slow)])
@pytest.mark.parametrize("width", [2.0, 3.0, 5.0])
def test_gw_a_pulse_inside_a_noise_window_is_resolved(kind, share, width):
    """GW (addendum 4): 12 pulses of 1 for ``width`` s at 20.3-85.1 s beside rounding noise were 12/12 (2 and 3 s)
    and 11/12 (5 s) lost silently, taken as noise in the window. Now each is within 1e-2 (source 3.5e-7, regions
    1.7e-6 at most), at most 200 cuts (163). The only warnings are the step-floor ones a clean run gives too."""
    for a in POSITIONS:
        result, found = gw_run(kind, lambda t: 1.0 if a <= t <= a + width else 0.0)
        assert abs(result.balance["A"]["accumulation"] / (width * share) - 1) <= 1e-2
        assert result.probe_cut_steps <= 200
        assert all("cut down to the step floor" in text for text in found)


@pytest.mark.slow
def test_gw_a_flux_pulse_inside_a_noise_window_behaves_as_without_the_noise():
    """GW (b), registered, not met: a flux pulse of 1 on "left" stops 33 of 36 runs at the step floor with the probe's
    sentence, with the noise or without it (the flux into the boundary cells jumps by more than the error control
    accepts at the floor); the other 3 are within 1.3e-8. Not one is lost to the noise window. A pulse of 1e-3: all
    36 within 8.4e-8."""
    for width in (2.0, 3.0, 5.0):
        for a in POSITIONS:
            for amplitude in (1.0, 1e-3):
                pulse = lambda t: amplitude if a <= t <= a + width else 0.0
                try:
                    result, _ = gw_run("flux", pulse)
                except st.SpeciesTransportConvergenceError as error:
                    assert amplitude == 1.0 and "inward_species_flux['left']['A']" in str(error)
                    continue
                assert abs(result.balance["A"]["accumulation"] / (width * amplitude) - 1) <= 1e-2


def test_gw_the_floor_stop_of_a_unit_flux_pulse_goes_away_when_the_jump_is_declared(width=2.0):
    """The way out of GW (b)'s stop, stated on the page: with the switching times as breakpoint_times the unit flux
    pulse is added to 1e-12 (1.2e-13 measured over all 36 runs); a 0.1 s ramp instead of the jump, without
    breakpoints, finishes too (6.4e-7 at most). The first position, where the undeclared jump stops at the floor."""
    for a in POSITIONS[:1]:
        with pytest.raises(st.SpeciesTransportConvergenceError, match="breakpoint_times"):
            gw_run("flux", lambda t: 1.0 if a <= t <= a + width else 0.0, lambda t: 0.0)
        base = dict(species=[SPECIES], initial_concentration={"A": 0.0}, time=[0.0, 100.0])
        declared = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 4, 4), inward_species_flux={"left": {
            "A": lambda q, t: np.full(q.shape[:-1], 1.0 if a <= t <= a + width else 0.0)}},
            breakpoint_times=[a, a + width], **base)
        assert abs(declared.balance["A"]["accumulation"] / width - 1) <= 1e-12

        def ramp(t):
            return float(np.clip((t - a) / 0.1, 0, 1) - np.clip((t - a - width) / 0.1, 0, 1))
        ramped = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 4, 4), inward_species_flux={
            "left": {"A": lambda q, t: np.full(q.shape[:-1], ramp(t))}}, **base)
        assert abs(ramped.balance["A"]["accumulation"] / width - 1) <= 1e-6


def scaled(amplitude):
    """Rounding noise scaled to ``amplitude``: values 0, +-amplitude/2, +-amplitude."""
    return lambda t: amplitude * ROUNDING(t) / 2.220446049250313e-16


def test_f1_noise_beside_a_pulse_is_not_called_a_change():
    """F1: noise of 1e-10 beside a pulse of 1 for 30-33 s gave one "changed within" warning per window (31 and 53
    in one run). Now the pulse is within 1.3e-7 and nothing is said to have changed (no warning at all)."""
    result, found = gw_run("source", lambda t: 1.0 if 30 <= t <= 33 else 0.0, scaled(1e-10))
    assert abs(result.balance["A"]["accumulation"] / 3.0 - 1) <= 1e-2
    assert not [text for text in found if "changed while" in text] and len(found) <= 1


def test_f2_noise_alone_is_not_called_a_change():
    """F2: noise of 1e-3 alone (above concentration_tolerance) was said to have changed; now one warning says only
    that it does not settle."""
    result, found = gw_run("source", lambda t: 0.0, scaled(1e-3))
    assert len(found) == 1 and "do not settle" in found[0]


# --- GJ (amendment 1, addenda 5 and 5b): jumps where the two quadratures agree ---------------------------------------

GJ_START = 6.171872         # the first step edge at or after 6 s of the run without a pulse (time_step_limit 1 s)
HELD_OUT = {
    0.1: [0.7028, 0.6172, 0.5390, 0.0581, 0.3418, 0.6843, 0.3028, 0.0023, 0.9064, 0.4419, 0.0597, 0.5101, 0.0960,
          0.7842, 0.2730, 0.4779, 0.4521, 0.4375, 0.1994, 0.3661],
    0.55: [0.8659, 0.1471, 0.4184, 0.2303, 0.7382, 0.0011, 0.7215, 0.4355, 0.0935, 0.7243, 0.4502, 0.1206, 0.6497,
           0.0246, 0.0035, 0.3598, 0.4798, 0.5534, 0.7044, 0.9493],
    2.3: [0.9932, 0.3674, 0.9443, 0.4500, 0.9933, 0.8624, 0.9517, 0.2474, 0.4770, 0.9335, 0.1493, 0.4556, 0.4646,
          0.8618, 0.3979, 0.0313, 0.4611, 0.3680, 0.8241, 0.2853],
    "double": [0.0176, 0.3882, 0.8554, 0.6864, 0.0583, 0.1700, 0.2182, 0.5951, 0.6641, 0.4586, 0.8722, 0.5294,
               0.6157, 0.3357, 0.5015, 0.6514, 0.1879, 0.0050, 0.8309, 0.0538]}


def gj_errors(kind, runs):
    """``(L - amount) / L`` of the runs without a LoadResolutionWarning: a source of 1 or an inward flux of 1 on "left"
    of a closed 1 x 1 box while ``on(t)``, outputs [0, 12] s, time_step_limit 1 s; ``runs`` is ``[(on, L)]``."""
    out = []
    for on, length in runs:
        f = lambda q, t, on=on: np.full(q.shape[:-1], 1.0 if on(t) else 0.0)
        loads = {"species_source_density": {"A": f}} if kind == "source" else {"inward_species_flux": {"left": {"A": f}}}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = st.solve_species_transport(rectangle_mesh(1.0, 1.0, 1, 1), species=[SPECIES],
                                                initial_concentration={"A": 0.0}, time=[0.0, 12.0], time_step_limit=1.0,
                                                **loads)
        if not any(issubclass(w.category, st.LoadResolutionWarning) for w in caught):
            out.append((length - result.balance["A"]["accumulation"]) / length)
    return np.array(out)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["source", "flux"])
@pytest.mark.parametrize("share", [0.3, 1.0, 3.6])
def test_gj_jumps_at_50_positions_within_a_step(kind, share):
    """GJ: a pulse of 1 for ``share`` steps starting at 50 positions within one step. In the conjugate heat engine a
    jump between the samples 0.2842 and 0.4281 of a step was accepted silently (up to 7.4 % short); here the error
    control rejects those steps: every run without a warning is within 1e-2 (measured 4.7e-7 at most; 0-10 runs of
    50 warn at the step floor)."""
    errors = gj_errors(kind, [(lambda t, a=GJ_START + (j + 0.5) / 50: a <= t <= a + share, share) for j in range(50)])
    assert errors.size >= 40 and np.abs(errors).max() <= 1e-2


@pytest.mark.parametrize("kind", ["source", "flux"])
@pytest.mark.parametrize("length", list(HELD_OUT))
def test_gj_held_out_jumps(kind, length):
    """GJ's held-out set (addendum 5b, seeded 20261224, 20 phases each): pulses of 0.55 and 2.3 steps and a double
    pulse (on 0.2, off 0.25, on 0.15 step) are within 1e-2 where no warning is given (5.6e-7 at most). Pulses of 0.1
    step, shorter than a gap between the samples, are registered, not met: 5 of 20 are missed whole without a
    warning (source and flux); the others within 1e-2."""
    def on(a):
        if length == "double":
            return lambda t: a <= t <= a + 0.2 or a + 0.45 <= t <= a + 0.6
        return lambda t: a <= t <= a + length
    total = 0.35 if length == "double" else length
    errors = gj_errors(kind, [(on(GJ_START + p), total) for p in HELD_OUT[length]])
    missed = errors == 1.0
    assert int(np.sum(missed)) == (5 if length == 0.1 else 0)
    assert errors.size >= 13 and np.abs(errors[~missed]).max() <= 1e-2
