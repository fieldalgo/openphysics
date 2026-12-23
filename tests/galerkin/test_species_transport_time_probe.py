# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-data probe in a 2D transient species run: a closed box with a uniform source (the concentration stays
uniform, so the amount added is the time integral of the source, per unit area) and loads that change within a
step. The gates are the registered P1 and P3-P6 and the species case of P2."""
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
    1e-2 of the mean over the run (1.6e-7 and 4.7e-7 of it). The run ends where the wave switches on, so its last step,
    whose end stage sees the switched value, is cut down to the floor and accepted there with one warning."""
    h = 0.125
    result, found = closed_box(lambda t: 1.0 if np.mod(t * m / h, 1.0) < 0.5 else 0.0, [0.0, 2 * h], cells=1,
                               time_step_limit=h)
    assert abs(result.balance["A"]["accumulation"] - 0.5 * 2 * h) <= 1e-2 * 0.5 * 2 * h
    assert result.probe_cut_steps > 0 and result.step_sizes.max() <= h * (1 + 1e-12)
    assert len(found) <= 1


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
    monkeypatch.setattr(st._Problem, "time_probe", lambda problem: probed.append(real(problem)) or probed[-1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", st.CellPecletWarning)
        on = st.solve_species_transport(mesh, **kwargs)
        monkeypatch.setattr(st._Problem, "time_probe", lambda problem: _time_data.DataProbe({}))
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


def test_a_switch_at_the_end_of_the_run_is_cut_to_the_floor_and_warned():
    """A source that switches on at the run's end: the last step's end stage sees it at every size, so the step is
    halved down to the floor and accepted there with one warning; the amount it adds is below 1e-12."""
    result, found = closed_box(lambda t: 1.0 if t >= 1.0 else 0.0, [0.0, 1.0], cells=1)
    assert len(found) == 1 and "step cut down to the step floor" in str(found[0].message)
    assert abs(result.balance["A"]["accumulation"]) <= 1e-12 and result.probe_cut_steps > 0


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
