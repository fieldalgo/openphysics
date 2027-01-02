# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time error estimated from neighbouring steps (``simcase.time_step_error``) and ``W-TIME-STEP`` of the transient heat documents."""
import numpy as np
import pytest

from simcase import Document, run
from simcase.time_step_error import CODE, time_error, time_step_note


def decay(z, steps, growth=1.0):
    """Backward Euler of y' = -y from 1 with a first step z: (times, computed, exact)."""
    h = z*growth**np.arange(steps)
    t = np.concatenate([[0.0], np.cumsum(h)])
    return t, np.concatenate([[1.0], np.cumprod(1/(1+h))]), np.exp(-t)


@pytest.mark.parametrize("z, steps, growth", [(0.05, 60, 1.0), (0.2, 15, 1.0), (0.05, 18, 1.15)])
def test_a_decay_is_estimated_at_every_time_with_its_sign(z, steps, growth):
    t, y, exact = decay(z, steps, growth)
    ratio = time_error(t, y)[1:]/(y-exact)[1:]
    assert ratio.min() > 0.5 and ratio.max() < 2.0


def test_the_estimate_is_first_order():
    def largest(z):
        return np.abs(time_error(*decay(z, round(3/z))[:2])).max()
    assert largest(0.02)/largest(0.01) == pytest.approx(2.0, rel=0.05)


def test_bdf2_after_a_backward_euler_step():
    h, steps = 0.05, 20
    y = [1.0, 1/(1+h)]
    for _ in range(steps-1):
        y.append((4*y[-1]-y[-2])/(3+2*h))
    t = h*np.arange(steps+1)
    real = np.array(y)-np.exp(-t)
    assert np.abs(time_error(t, y, scheme="bdf2")).max()/np.abs(real).max() == pytest.approx(1.0, abs=0.1)


def test_one_step_gives_a_bound():
    for z in (0.1, 1.0, 1.2, 10.0):
        t, y, exact = decay(z, 1)
        assert time_error(t, y)[1] >= (y-exact)[1]*0.99


@pytest.mark.filterwarnings("error")
@pytest.mark.parametrize("unit", [2.0**-990, 2.0**990])
@pytest.mark.parametrize("scheme", ["backward_euler", "bdf2"])
def test_the_estimate_does_not_depend_on_the_unit_of_time(scheme, unit):
    """Squares and cubes of steps of 1e298 s are no numbers; those of 1e-298 s are 0."""
    time = np.array([0.0, 0.5, 1.0, 2.0, 3.5, 6.0])
    values = np.exp(-time)[:, None]
    error = time_error(time, values, scheme=scheme, memory=1.0)
    assert np.abs(error).max() > 0.01
    assert np.array_equal(time_error(unit * time, values, scheme=scheme, memory=unit), error)


def test_given_entries_have_no_error_and_shapes_are_kept():
    t, y, _exact = decay(0.2, 6)
    values = np.stack([[y, 2*y], [y, y**0]], axis=0).transpose(2, 0, 1)
    error = time_error(t, values, exact=[[False, False], [True, False]])
    assert error.shape == values.shape and not error[:, 1].any() and not error[0].any()
    assert error[:, 0, 1] == pytest.approx(2*error[:, 0, 0])


def test_a_known_memory_holds_down_a_long_driven_history():
    t = np.linspace(0, 200, 401)
    computed = [0.0]
    for a, b in zip(t, t[1:]):
        computed.append((computed[-1]+(b-a)*np.sin(0.1*b))/(1+b-a))
    exact = (np.sin(0.1*t)-0.1*np.cos(0.1*t)+0.1*np.exp(-t))/1.01
    real = np.abs(np.array(computed)-exact).max()
    assert np.abs(time_error(t, computed, memory=1.0)).max() < 2.5*real < np.abs(time_error(t, computed)).max()


@pytest.mark.parametrize("bad", [dict(scheme="other"), dict(time=[0, 1, 1]), dict(time=[0, 1])])
def test_bad_input_is_refused(bad):
    with pytest.raises(ValueError):
        time_error(**{"time": [0, 1, 2], "values": [1.0, 0.5, 0.2], **bad})


def test_the_advised_step_brings_the_error_under_the_limit():
    t, y, exact = decay(0.5, 8)
    note = time_step_note(t, y, span=1.0)
    step = float(note.message.split("Use steps of ")[1].split(" s")[0])
    t, y, exact = decay(step, int(4/step))
    assert np.abs(y-exact).max() < 0.015 and time_step_note(t, y, span=1.0) is None


def document(dimension, step, steps):
    """A 10 mm plate at 300 K warmed on one side by a 400 K ambient (h L / k = 1)."""
    side = "left" if dimension == 2 else "z0"
    physics = {"type": f"thermal.transient{dimension}d", "initial_temperature": "300 K", "prescribed_temperature": {},
               "convection": {side: {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "400 K"}}}
    out = {"openphysics": "0.3", "name": "plate", "materials": {}, "physics": {"heat": physics},
           "study": {"type": "transient", "time": {"unit": "s", "values": [step*i for i in range(steps+1)]}},
           "results": {"save_fields": False, "plots": False}}
    own = {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"}
    if dimension == 2:
        physics.update(own)
        out.update(geometry={"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}},
                   mesh={"subdivision_count": [10, 2]})
    else:
        out["materials"] = {"m": own}
        out.update(geometry={"version": 1, "components": {"c": {
            "dimension": "3d", "length_unit": "mm", "background": {"material": None},
            "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 10},
            "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                {"name": "l", "thickness": 10, "material": "m"}]}]}}}, mesh={"element_size": "2 mm"})
    return out


@pytest.mark.parametrize("dimension", [2, 3])
@pytest.mark.parametrize("step, steps, warned", [(100.0, 4, True), (0.5, 60, False)])
def test_the_documents_warn_about_long_steps_only(dimension, step, steps, warned):
    if dimension == 3:
        meshloom = pytest.importorskip("meshloom")
        if not meshloom.kernel_available():
            pytest.skip("meshloom's compiled kernel is not built in this environment")
    result = run(Document.from_dict(document(dimension, step, steps)), verbose=False)
    told = [d for d in result.summary()["diagnostics"] if d["code"] == CODE]
    assert [d["path"] for d in told] == (["study.time"] if warned else [])


def test_a_held_side_that_jumps_is_not_counted_itself():
    """Only the given nodes change here (one element row between two held sides): nothing solved is off."""
    data = document(2, 1000.0, 3)
    del data["physics"]["heat"]["convection"]
    data["physics"]["heat"]["prescribed_temperature"] = {
        side: {"unit": "K", "values": [300.0, 400.0, 400.0, 400.0]} for side in ("left", "right")}
    data["mesh"]["subdivision_count"] = [1, 1]
    result = run(Document.from_dict(data), verbose=False)
    assert not [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


def test_a_drive_that_changes_is_told():
    data = document(2, 50.0, 4)
    del data["physics"]["heat"]["convection"]
    def told(values):
        data["physics"]["heat"]["prescribed_temperature"] = {"left": {"unit": "K", "values": values}}
        return next(d["message"] for d in run(Document.from_dict(data), verbose=False).summary()["diagnostics"] if d["code"] == CODE)
    assert "usually too large" not in told([300.0, 400.0, 400.0, 400.0, 400.0])
    assert "usually too large where what drives the run changes" in told([300.0, 400.0, 300.0, 400.0, 300.0])


def switched(on, off, h=0.1, steps=30):
    """Backward Euler of y' = -y + s, s = 1 in the steps from ``on`` to ``off`` (indices): (times, computed, exact)."""
    t, y, exact = h*np.arange(steps+1), [0.0], [0.0]
    for i in range(steps):
        s = 1.0 if on <= i < off else 0.0
        y.append((y[-1]+h*s)/(1+h))
        exact.append(s+(exact[-1]-s)*np.exp(-h))
    return t, np.array(y), np.array(exact)


def test_the_sums_start_again_at_a_switch():
    t, y, exact = switched(15, 25)
    real = np.abs(y-exact).max()
    assert 0.5 < np.abs(time_error(t, y, switches=[t[15], t[25]], memory=1.0)).max()/real < 2
    assert np.abs(time_error(t, y)).max()/real > 2
    assert np.array_equal(time_error(t, y), time_error(t, y, switches=[0.0, t[-1], 99.0]))


def test_a_window_of_one_step_is_told():
    t, y, _exact = switched(15, 16)
    assert "usually too large for a single step" in time_step_note(t, y, span=float(y.max()), switches=[t[15], t[16]]).message
    t, y, _exact = switched(5, 25, h=0.5)
    assert "usually too large" not in time_step_note(t, y, span=float(y.max()), switches=[t[5], t[25]]).message


def test_a_switch_between_steps_and_one_under_bdf2_are_refused():
    t, y, _exact = switched(5, 25)
    with pytest.raises(ValueError, match="one of the times"):
        time_error(t, y, switches=[0.55])
    with pytest.raises(ValueError, match="BDF2"):
        time_error(t, y, switches=[t[5]], scheme="bdf2")


def electrothermal(kind, times, **entry):
    """A 1 mm x 1 mm x 4 mm bar, 300 K at z0, heated by its current; its slowest decay takes 4 L^2 rho c / (pi^2 k) = 6.5 s."""
    bar = {"electrical_conductivity": "1e5 S/m", "thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"}
    if kind == "joule":
        drive = {"prescribed_electric_potential": {"z0": "0 V", "z1": "30 mV"}}
    else:
        drive = {"prescribed_electric_potential": {"z0": "0 V"}, "inward_current": {"z1": "0.8 A"}}
        bar["seebeck_coefficient"] = "2e-4 V/K"
    return {"openphysics": "0.3", "name": "bar", "materials": {"m": bar}, "mesh": {"element_size": "0.5 mm"},
            "physics": {"p": {"type": f"{kind}.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
                              "iteration": {"temperature_tolerance": "1e-6 K"}, **drive, **entry}},
            "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None},
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 4},
                "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "l", "thickness": 4, "material": "m"}]}]}}}}


def told(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


@pytest.mark.parametrize("kind", ["joule", "thermoelectric"])
def test_the_electrothermal_documents_warn_about_long_steps_only(kind):
    """Joule and thermoelectric transients are heat histories too: 4 steps of 3 s against the same history in 8 times as many."""
    coarse, note = told(electrothermal(kind, np.linspace(0, 12, 5)))
    fine, _ = told(electrothermal(kind, np.linspace(0, 12, 33)))
    off = np.abs(coarse.temperature-fine.temperature[::8]).max()/np.ptp(coarse.temperature)
    assert off > 0.05 and [d["path"] for d in note] == ["study.time"]
    assert float(note[0]["message"].split(" % of its range")[0].split()[-1])/100 > off
    assert told(electrothermal(kind, np.geomspace(1, 13, 90)-1))[1] == []


@pytest.mark.parametrize("kind, entry", [
    ("joule", {"electric_potential_window": ["0 s", "6 s"]}),
    ("thermoelectric", {"inward_current": {"z1": {"times": {"unit": "s", "values": [0, 6]}, "values": {"unit": "A", "values": [0.8, 0]}}}})])
def test_the_sums_start_again_where_the_current_is_switched(kind, entry, monkeypatch):
    from simcase import time_step_error
    given, kept = [], time_step_error.time_step_note
    monkeypatch.setattr(time_step_error, "time_step_note", lambda *a, **k: given.append(k["switches"]) or kept(*a, **k))
    told(electrothermal(kind, [0, 2, 4, 6, 8, 10], **entry))
    assert [6.0 in list(s) for s in given] == [True]


def test_the_pulse_cooling_example_steps_finely_enough():
    """Its first steps were 5 % of the temperature range off after the pulse, without a word."""
    import json
    from pathlib import Path
    example = Path(__file__).resolve().parents[2]/"examples"/"simcase"/"thermoelectric_pulse_cooling.json"
    assert told(json.loads(example.read_text()))[1] == []


def test_the_advice_can_be_followed_within_the_study_times_of_a_document():
    """Even steps of the advised length would ask for more times than a document takes. Steps that grow by 5 % from it do not, and
    the warning goes within two runs: after steps as long as the first ones here the advice is still too long."""
    times, steps = np.linspace(0, 1000, 51), []
    for _ in range(3):
        note = told(electrothermal("joule", times))[1]
        if not note:
            break
        assert "let them grow" in note[0]["message"]
        steps.append(float(note[0]["message"].split("Use steps of ")[1].split(" s,")[0]))
        times = [0.0]
        while times[-1] < 1000:
            times.append(times[-1]+steps[-1]*1.05**(len(times)-1))
        assert len(times) <= 200 < 1000/steps[-1]                         # the most a joule.transient3d document takes
    assert note == [] and len(steps) == 2 and steps[1] < steps[0]


def test_only_isolated_bends_inside_the_run_are_held_back():
    from simcase.time_step_error import isolated_bends
    t = np.linspace(0.0, 1.0, 11)
    # the ends and the points outside do not count; 0.5 is 3 steps from 0.2 and from 0.8; 0.82 is too close to 0.8
    assert isolated_bends(t, [0.0, 0.2, 0.5, 1.0, 1.5]) == [0.2, 0.5]
    assert isolated_bends(t, [0.2, 0.5, 0.8, 0.82]) == [0.2, 0.5]


def test_bends_leave_a_history_without_them_alone_and_are_for_bdf2():
    t = np.linspace(0.0, 1.0, 9)
    y = np.minimum(t, 0.4)[:, None] * np.array([1.0, 2.0])
    plain = time_error(t, y, scheme="bdf2", memory=1.0)
    assert np.array_equal(plain, time_error(t, y, scheme="bdf2", memory=1.0, bends=()))
    held = time_error(t, y, scheme="bdf2", memory=1.0, bends=[0.0, 0.4, 1.0])
    # the ramp's end at 0.4 is the only change of the rate: held back, nothing is left of it
    assert np.abs(plain).max() > 0 and np.abs(held).max() == 0.0
    with pytest.raises(ValueError, match="bends are for bdf2"):
        time_error(t, y, bends=[0.4])
