# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""W-OPEN-REFERENCE of thermal.buoyant2d and thermal.transient_buoyant2d: open boundaries that span a height along
g while the fluid enters at a temperature other than reference_temperature.

A traction holds the reduced pressure (the hydrostatic rho g . x at T_ref left out), so it says that the outside
fluid is at T_ref. With outside fluid at T_in, rho beta (T_ref - T_in) |g| dh is missing across the openings.

Thresholds, set before the cases ran: the advised fix returns the flow at T_ref = T_in to 1e-10 relative; the
missing pressure is that of the document's numbers to 1e-9 relative; quiet means no W-OPEN-REFERENCE. The rule
warns when that pressure exceeds 1 % of rho beta (T_max - T_min) |g| dh of the solved temperature range.

The registered cases (the 10 x 200 mm channel on 2 mm and the others below) take minutes and run with the slow
tests; the channel's solves at 303.15 K and 293.15 K are shared through ``registered``. The tests named ``fast``
are added after the registered cases ran (post hoc, not registered cases): the same channel 50 mm tall on 2.5 mm,
and coarser versions of the horizontal channel, so that the default run covers the warning and the quiet cases in
seconds with the same criteria.
"""

import copy
import re

import pytest

import simcase
from simcase import Document, examples
from simcase import buoyant2d as kind
from simcase import transient_buoyant2d as transient

RHO, BETA, G = 1.2041, 0.003411, 9.80665
WALLS = ["0 m/s", "0 m/s"]
OPEN = ["0 Pa", "0 Pa"]


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def channel(t_ref, size="2 mm"):
    """A vertical air channel 10 x 200 mm, open at the bottom and the top (zero traction), 50 W/m^2 into both walls,
    air entering at the bottom at 293.15 K; properties as numbers."""
    return {"openphysics": "0.3", "name": "Vertical open air channel",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 200}, "background": {"material": "air"}}}},
            "materials": {"air": {"mass_density": f"{RHO} kg/m^3", "dynamic_viscosity": "1.813e-5 Pa s",
                                  "specific_heat_capacity": "1006 J/(kg K)", "thermal_conductivity": "0.0257 W/(m K)",
                                  kind.BETA_KEY: f"{BETA} 1/K"}},
            "physics": {"convection": {"type": kind.TYPE, "reference_temperature": f"{t_ref} K",
                                       "gravitational_acceleration": ["0 m/s^2", f"-{G} m/s^2"],
                                       "flow": {"prescribed_velocity": {"left": WALLS, "right": WALLS},
                                                "traction": {"bottom": OPEN, "top": OPEN}},
                                       "prescribed_temperature": {"bottom": "293.15 K"},
                                       "inward_heat_flux": {"left": "50 W/m^2", "right": "50 W/m^2"}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def horizontal(t_ref):
    """A horizontal air channel 60 x 10 mm: air in on the left at 20 mm/s and 293.15 K, the right side open (zero
    traction), the floor heated with 5 W/m^2, 1 mm cells."""
    tree = channel(t_ref, "1 mm")
    tree["geometry"]["components"]["channel"]["domain"] = {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 10}
    p = tree["physics"]["convection"]
    p["flow"] = {"prescribed_velocity": {"left": ["20 mm/s", "0 m/s"], "bottom": WALLS, "top": WALLS},
                 "traction": {"right": OPEN}}
    p["prescribed_temperature"] = {"left": "293.15 K"}
    p["inward_heat_flux"] = {"bottom": "5 W/m^2"}
    return tree


def two_top_openings(t_ref):
    """A 50 mm air box whose top is two openings at one height (each half), 293.15 K there, 20 W/m^2 into the left
    wall, the other walls closed."""
    tree = channel(t_ref, "6.25 mm")
    comp = tree["geometry"]["components"]["channel"]
    comp["domain"] = {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50}
    comp["features"] = [{"name": "a", "type": "rect", "x": 0, "y": 25, "w": 25, "h": 25, "material": "air"},
                        {"name": "b", "type": "rect", "x": 25, "y": 25, "w": 25, "h": 25, "material": "air"}]
    comp["selections"] = {"top_a": {"boundary": "a.top"}, "top_b": {"boundary": "b.top"}}
    p = tree["physics"]["convection"]
    p["flow"] = {"prescribed_velocity": {side: WALLS for side in ("left", "right", "bottom")},
                 "traction": {"top_a": OPEN, "top_b": OPEN}}
    p["prescribed_temperature"] = {"top_a": "293.15 K", "top_b": "293.15 K"}
    p["inward_heat_flux"] = {"left": "20 W/m^2"}
    return tree


@pytest.fixture(scope="module")
def registered():
    """The registered channel's solves, each once per module: ``registered(t_ref)``."""
    cache = {}

    def solved(t_ref):
        if t_ref not in cache:
            cache[t_ref] = run(channel(t_ref))
        return cache[t_ref]
    return solved


def short(t_ref, size="2.5 mm"):
    """The channel 50 mm tall (fast cases, post hoc)."""
    tree = channel(t_ref, size)
    tree["geometry"]["components"]["channel"]["domain"]["ymax"] = 50
    return tree


def codes(result):
    return [d.code for d in result.warnings]


def found(result):
    return [d for d in result.warnings if d.code == "W-OPEN-REFERENCE"]


def flow_out(result, tag="top"):
    return result.boundary_flows()[tag]["flow"]


def fixes(message):
    """The two document fixes the warning writes: (reference_temperature or None, {traction tag: [x, y] strings})."""
    t_ref = re.search(r'physics\.convection\.reference_temperature: "([^"]+)"', message)
    t_ref = t_ref and t_ref.group(1)
    tractions = {tag: re.findall(r'"([^"]+)"', value) for tag, value in
                 re.findall(r'physics\.convection\.flow\.traction\.(\w+): \[([^\]]*)\]', message)}
    return t_ref, tractions


def apply(tree, t_ref=None, tractions=None):
    out = copy.deepcopy(tree)
    p = out["physics"]["convection"]
    if t_ref is not None:
        p["reference_temperature"] = t_ref
    for tag, value in (tractions or {}).items():
        p["flow"]["traction"][tag] = value
    return out


# ---------------------------------------------------------------------------------------------- warns, and the fix

def test_fast_a_short_open_channel_warns_with_the_missing_pressure_and_both_fixes():
    # post hoc: the registered channel 50 mm tall on 2.5 mm, the warning only
    (warning,) = found(run(short(303.15)))
    assert (warning.code, warning.path) == ("W-OPEN-REFERENCE", "physics.convection.reference_temperature")
    text = warning.message
    assert "the fluid entering through 'bottom' is at 293.15 K" in text and "span 0.05 m along g" in text, text
    expected = RHO * BETA * 10.0 * G * 0.05
    stated = float(re.search(r"a column of ([0-9.e+-]+) Pa", text).group(1))
    assert stated == pytest.approx(expected, rel=1e-5)                  # the message's 6 digits
    t_ref, tractions = fixes(text)
    assert t_ref == "293.15 K" and list(tractions) == ["bottom"]
    assert float(tractions["bottom"][1].split()[0]) == pytest.approx(expected, rel=1e-9)


def test_fast_a_short_open_channel_at_the_entering_temperature_is_quiet():
    result = run(short(293.15))
    assert not found(result)
    (entry,) = result.summary()["open_boundary_reference"]
    assert entry["warned"] is False and entry["share_of_buoyancy"] < 1e-9


def test_the_open_channel_warns_and_either_fix_returns_the_flow_at_the_entering_temperature(registered):
    # the flow was 0.610e-3 m^2/s at 303.15 K against 1.186e-3 at 293.15 K, with no word
    wrong = registered(303.15)
    (warning,) = found(wrong)
    assert warning.path == "physics.convection.reference_temperature"
    text = warning.message
    assert "'bottom' is at 293.15 K" in text and "span 0.2 m along g" in text, text
    (entry,) = wrong.summary()["open_boundary_reference"]
    assert entry["warned"] is True and entry["entering_through"] == ["bottom"]
    expected = RHO * BETA * 10.0 * G * 0.2
    assert entry["missing_pressure_difference"]["value"] == pytest.approx(expected, rel=1e-9)
    t_ref, tractions = fixes(text)
    assert t_ref == "293.15 K" and list(tractions) == ["bottom"], (t_ref, tractions)
    right = registered(float(t_ref.split()[0]))
    pushed = run(apply(channel(303.15), tractions=tractions))
    reference = flow_out(right)
    assert abs(flow_out(wrong) - reference) > 0.3 * reference
    assert abs(flow_out(pushed) - reference) <= 1e-10 * abs(reference), (flow_out(pushed), reference)
    # each fix is quiet: fluid entering at T_ref, and the missing pressure given by the traction
    assert not found(right) and not found(pushed)
    assert pushed.summary()["open_boundary_reference"][0]["warned"] is False


def test_a_reversed_channel_is_judged_by_the_flow_that_enters():
    # gravity reversed: the air enters through 'top' (the lower opening along g), which has the temperature
    tree = channel(303.15)
    p = tree["physics"]["convection"]
    p["gravitational_acceleration"] = ["0 m/s^2", f"{G} m/s^2"]
    p["prescribed_temperature"] = {"top": "293.15 K"}
    wrong = run(tree)
    assert flow_out(wrong, "bottom") > 0 > flow_out(wrong, "top")
    (warning,) = found(wrong)
    t_ref, tractions = fixes(warning.message)
    assert "'top' is at 293.15 K" in warning.message and list(tractions) == ["top"], warning.message
    assert float(tractions["top"][1].split()[0]) < 0                  # -p n on the top, n = +y
    right, pushed = run(apply(tree, t_ref=t_ref)), run(apply(tree, tractions=tractions))
    reference = flow_out(right, "bottom")
    assert abs(flow_out(pushed, "bottom") - reference) <= 1e-10 * abs(reference)
    assert not found(right) and not found(pushed)


def test_openings_that_state_different_temperatures_get_no_single_reference_and_no_mean():
    # 293.15 K below and 300.15 K above: no reference temperature is right for both, so none is advised; the traction
    # takes the bottom's outside air at 293.15 K up to the top
    tree = channel(303.15, "2.5 mm")
    tree["physics"]["convection"]["prescribed_temperature"] = {"bottom": "293.15 K", "top": "300.15 K"}
    wrong = run(tree)
    (warning,) = found(wrong)
    text = warning.message
    assert "state different outside temperatures ('bottom' 293.15 K, 'top' 300.15 K)" in text, text
    assert "reference_temperature: " not in text and "mean is right for none" in text, text
    t_ref, tractions = fixes(text)
    assert t_ref is None and list(tractions) == ["bottom"]
    assert float(tractions["bottom"][1].split()[0]) == pytest.approx(RHO * BETA * 10.0 * G * 0.2, rel=1e-9)
    entry = wrong.summary()["open_boundary_reference"][0]
    assert entry["several_outside_temperatures"] is True and entry["warned"] is True


def fan_box(t_ref, fan=("60 mm/s", "350 K")):
    """The vertical channel with a fan in the middle of its left wall (y 90 to 110 mm) blowing air in (by default at
    60 mm/s and 350 K); the bottom and the top open with 293.15 K stated there, no wall heating, 2.5 mm cells. The air leaves
    through both openings."""
    tree = channel(t_ref, "2.5 mm")
    comp = tree["geometry"]["components"]["channel"]
    comp["features"] = [{"name": n, "type": "rect", "x": 0, "y": y, "w": 10, "h": h, "material": "air"}
                        for n, y, h in (("low", 0, 90), ("mid", 90, 20), ("up", 110, 90))]
    comp["selections"] = {"wall_low": {"boundary": "low.left"}, "fan": {"boundary": "mid.left"},
                          "wall_up": {"boundary": "up.left"}}
    p = tree["physics"]["convection"]
    p["flow"] = {"prescribed_velocity": {"wall_low": WALLS, "wall_up": WALLS, "right": WALLS,
                                         "fan": [fan[0], "0 m/s"]},
                 "traction": {"bottom": OPEN, "top": OPEN}}
    p["prescribed_temperature"] = {"fan": fan[1], "bottom": "293.15 K", "top": "293.15 K"}
    p.pop("inward_heat_flux")
    return tree


def cooled_with_a_fan(t_ref, p0):
    """The short channel cooled with 5 W/m^2 on both walls, 293.15 K stated at both ends, a fan's pressure p0 (Pa)
    as a traction on the bottom: the air falls."""
    tree = short(t_ref)
    p = tree["physics"]["convection"]
    p["inward_heat_flux"] = {"left": "-5 W/m^2", "right": "-5 W/m^2"}
    p["prescribed_temperature"] = {"bottom": "293.15 K", "top": "293.15 K"}
    p["flow"]["traction"]["bottom"] = ["0 Pa", f"{p0} Pa"]
    return tree


@pytest.mark.parametrize("p0", [0.002, -0.002])
def test_fast_with_a_fan_pressure_both_fixes_give_the_flow_and_the_column_is_stated_by_itself(p0):
    # the traction fix wrote the column in place of the fan's pressure (the flow without a fan, 187.3 mm^2/s, for
    # both signs), and the stated pressure counted the fan as part of the column
    wrong = run(cooled_with_a_fan(295.15, p0))
    (warning,) = found(wrong)
    text = warning.message
    column = RHO * BETA * 2.0 * G * 0.05
    entry = wrong.summary()["open_boundary_reference"][0]
    assert entry["missing_pressure_difference"]["value"] == pytest.approx(column, rel=1e-6)
    assert entry["document_pressure_difference"]["value"] == pytest.approx(p0, rel=1e-12)
    assert "can accept this warning; do not add it again" in text, text
    t_ref, tractions = fixes(text)
    assert t_ref == "293.15 K" and float(tractions["bottom"][1].split()[0]) == pytest.approx(p0 + column, rel=1e-6)
    right, pushed = run(apply(cooled_with_a_fan(295.15, p0), t_ref=t_ref)), run(apply(cooled_with_a_fan(295.15, p0),
                                                                                       tractions=tractions))
    reference = flow_out(right, "bottom")
    assert reference > 0 > flow_out(right, "top")                              # it falls
    assert abs(flow_out(pushed, "bottom") - reference) <= 1e-10 * abs(reference), (flow_out(pushed, "bottom"), reference)


def room(t_ref):
    """A room 60 x 100 mm with a low vent in its left side (y 0 to 20 mm) and a high one in its right side (80 to
    100 mm), both open at 293.15 K, the floor heated with 20 W/m^2, 5 mm cells."""
    tree = channel(t_ref, "5 mm")
    comp = tree["geometry"]["components"]["channel"]
    comp["domain"] = {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 100}
    comp["features"] = [{"name": n, "type": "rect", "x": 0, "y": y, "w": 60, "h": h, "material": "air"}
                        for n, y, h in (("low", 0, 20), ("mid", 20, 60), ("high", 80, 20))]
    comp["selections"] = {"vent_low": {"boundary": "low.left"}, "vent_high": {"boundary": "high.right"},
                          **{f"wall_{n}": {"boundary": b} for n, b in
                             (("a", "low.right"), ("b", "mid.left"), ("c", "mid.right"), ("d", "high.left"))}}
    p = tree["physics"]["convection"]
    p["flow"] = {"prescribed_velocity": {s: WALLS for s in ("wall_a", "wall_b", "wall_c", "wall_d", "bottom", "top")},
                 "traction": {"vent_low": OPEN, "vent_high": OPEN}}
    p["prescribed_temperature"] = {"vent_low": "293.15 K", "vent_high": "293.15 K"}
    p["inward_heat_flux"] = {"bottom": "20 W/m^2"}
    return tree


def test_fast_a_solve_stopped_by_a_wrong_reference_names_reference_temperature_first():
    # at 303.15 K it stopped with "largest fraction of g reached is 0" and no word about reference_temperature
    # (1 gravity step instead of 8, to stop sooner: with 8 it stops too, at 0 g)
    from simcase.diagnostics import DocumentError
    tree = room(303.15)
    tree["physics"]["convection"]["load_step_count"] = 1
    with pytest.raises(DocumentError) as stopped:
        run(tree)
    error = stopped.value
    assert (error.code, error.path) == ("E-CONTINUATION-STOPPED", "physics.convection.reference_temperature"), error
    text = str(error)
    column = RHO * BETA * 10.0 * G * 0.1
    assert "In the document: the open boundaries span 0.1 m along g and state the outside temperature" in text, text
    assert f"{column:.6g} Pa is missing" in text and 'reference_temperature: "293.15 K" first' in text, text
    # at the outside temperature it runs (on 10 mm here, to keep it short; on 5 mm too, in 20 s)
    right = room(293.15)
    right["mesh"]["element_size"] = "10 mm"
    assert not found(run(right))


def test_fast_in_time_a_stopped_step_names_reference_temperature_first(monkeypatch):
    # the short channel stating 293.15 K at both ends, T_ref 303.15 K; step 2 made to fail
    from galerkin import transient_buoyant_flow as engine
    from simcase.diagnostics import DocumentError
    original = engine._newton

    def newton(system, u, pressure, temperature, tolerance, step, tn, expected=1):
        if abs(tn - 0.5) < 1e-9:
            raise engine.TransientBuoyantFlowConvergenceError(
                f"time step {step} (t = {tn:.6g} s): Newton did not reach the normalized residual (injected)", step,
                time=tn, history=[1.0, 0.5])
        return original(system, u, pressure, temperature, tolerance, step, tn, expected)
    monkeypatch.setattr(engine, "_newton", newton)
    tree = in_time(short(303.15), steps=2, dt=0.25)
    tree["physics"]["convection"]["prescribed_temperature"]["top"] = "293.15 K"
    with pytest.raises(DocumentError) as stopped:
        run(tree)
    error = stopped.value
    assert (error.code, error.path) == ("E-STEP-STOPPED", "physics.convection.reference_temperature"), error
    assert "In the document: the open boundaries span 0.05 m along g" in str(error), str(error)


def test_fast_a_fan_inlet_in_a_side_is_no_backflow():
    # W-BACKFLOW-TEMPERATURE blamed the side tag 'left' for the air the fan blows in through its selection
    result = run(fan_box(293.15, ("30 mm/s", "300 K")))
    assert flow_out(result, "fan") < 0
    assert "W-BACKFLOW-TEMPERATURE" not in codes(result) and not found(result), codes(result)


def test_the_outside_temperature_an_opening_states_comes_before_a_hot_inlet():
    # the fan's 350 K is not the weight of the air outside the openings: 293.15 K is
    result = run(fan_box(350.0))
    assert flow_out(result, "bottom") > 0 and flow_out(result, "top") > 0
    (warning,) = found(result)
    t_ref, tractions = fixes(warning.message)
    assert t_ref == "293.15 K" and list(tractions) == ["bottom"], warning.message
    assert "enters through 'fan'" in warning.message, warning.message
    assert float(tractions["bottom"][1].split()[0]) == pytest.approx(RHO * BETA * (350.0 - 293.15) * G * 0.2, rel=1e-9)


def test_fast_a_horizontal_channel_on_2_mm_warns_and_only_the_reference_is_advised():
    # post hoc: the registered horizontal channel on 2 mm cells
    tree = horizontal(303.15)
    tree["mesh"]["element_size"] = "2 mm"
    result = run(tree)
    (warning,) = found(result)
    text = warning.message
    assert "the fluid entering through 'left' is at 293.15 K" in text and "spans 0.01 m along g" in text, text
    assert "flow.traction" not in text and fixes(text)[0] == "293.15 K", text
    # air comes back in through the open outlet, which has no temperature: a real backflow, still warned
    (back,) = [d for d in result.warnings if d.code == "W-BACKFLOW-TEMPERATURE"]
    assert "fluid enters through 'right'" in back.message, back.message


def test_a_horizontal_channel_with_its_outlet_in_a_vertical_face_warns_and_only_the_reference_is_advised():
    # largest speed 0.031 m/s at 293.15 K, 0.049 at 303.15 K, with backflow through the outlet blamed on its
    # missing temperature only
    wrong = run(horizontal(303.15))
    (warning,) = found(wrong)
    text = warning.message
    assert "the fluid entering through 'left' is at 293.15 K" in text and "spans 0.01 m along g" in text, text
    assert "flow.traction" not in text and "No traction can add it" in text, text
    assert fixes(text)[0] == "293.15 K"
    assert not found(run(horizontal(293.15)))


# ---------------------------------------------------------------------------------------------- quiet

def test_fast_openings_at_one_height_in_a_horizontal_face_are_quiet_and_their_side_tag_is_no_backflow():
    # post hoc: one solve of the case below, away from the openings' temperature. W-BACKFLOW-TEMPERATURE blamed the
    # side tag 'top' around the two openings, which both have a temperature
    result = run(two_top_openings(303.15))
    assert not found(result) and result.summary()["open_boundary_reference"] == []
    assert "W-BACKFLOW-TEMPERATURE" not in codes(result), codes(result)


def test_openings_at_one_height_in_a_horizontal_face_are_quiet_and_the_flow_does_not_move():
    # T_ref then shifts only the pressure: the flows agree to round-off
    low, high = run(two_top_openings(293.15)), run(two_top_openings(298.15))
    assert not found(low) and not found(high)
    assert high.summary()["open_boundary_reference"] == []
    a, b = flow_out(low, "top_a"), flow_out(high, "top_a")
    assert abs(a) > 0 and abs(a - b) <= 1e-10 * abs(a), (a, b)


def test_inflow_at_the_reference_temperature_is_quiet(registered):
    result = registered(293.15)
    assert not found(result)
    (entry,) = result.summary()["open_boundary_reference"]
    assert entry["warned"] is False and entry["share_of_buoyancy"] < 1e-9


def test_a_temperature_mismatch_below_one_percent_of_the_buoyancy_is_quiet_and_kept_in_the_summary():
    result = run(channel(293.2))                         # 0.05 K off, against about 18 K of heating
    (entry,) = result.summary()["open_boundary_reference"]
    assert not found(result) and entry["warned"] is False and 0 < entry["share_of_buoyancy"] < 1e-2, entry


@pytest.mark.parametrize("name", [n for n, tree in examples.EXAMPLES.items()
                                  if any("buoyant" in str(p.get("type")) for p in tree["physics"].values())])
# the steady cavity runs in seconds by default; the glazing and the transient ones are listed with the slow tests
def test_every_shipped_buoyant_example_is_quiet(name):
    # all closed: no traction, so the rule does not apply; as shipped
    result = run(examples.EXAMPLES[name])
    assert "W-OPEN-REFERENCE" not in [d.code for d in result.warnings]


# ---------------------------------------------------------------------------------------------- in time

def in_time(tree, steps=4, dt=0.25):
    out = copy.deepcopy(tree)
    p = out["physics"]["convection"]
    p["type"] = transient.TYPE
    p["initial_temperature"] = "293.15 K"
    times = [round(k * dt, 10) for k in range(steps + 1)]
    out["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    out["results"] = {"save_fields": False, "plots": False,
                      "output_times": {"unit": "s", "values": [times[0], times[steps // 2], times[-1]]}}
    return out


def last_flow(result, tag="top"):
    return result.instant(result.instants[-1]).boundary_flows()[tag]["flow"]


def test_fast_in_time_a_short_open_channel_warns():
    # post hoc: the short channel, 2 steps of 0.25 s
    result = run(in_time(short(303.15), steps=2, dt=0.25))
    (warning,) = found(result)
    assert warning.path == "physics.convection.reference_temperature"
    # the air falls in through the open top, which has no temperature: a real backflow, still warned
    (back,) = [d for d in result.warnings if d.code == "W-BACKFLOW-TEMPERATURE"]
    assert "fluid enters through 'top'" in back.message, back.message
    assert "at t = 0.25, 0.5 s" in warning.message and fixes(warning.message)[0] == "293.15 K", warning.message


def test_in_time_the_open_channel_warns_and_the_fix_returns_the_flow():
    # from rest at 303.15 K the air at 293.15 K falls and enters through the top, which has no temperature: the
    # outside air's temperature is then the one the bottom opening states (the solution's would be 313 K)
    wrong = run(in_time(channel(303.15, "2.5 mm")))
    assert last_flow(wrong) < 0
    (warning,) = found(wrong)
    assert warning.message.startswith("fluid part 0 (region 'background') at t = 0.5, 1 s"), warning.message
    assert "enters through 'top', and the outside fluid is at 293.15 K by the prescribed temperature of 'bottom'" \
        in warning.message, warning.message
    t_ref, tractions = fixes(warning.message)
    assert t_ref == "293.15 K" and list(tractions) == ["bottom"]
    entry = wrong.summary()["last_instant"]["open_boundary_reference"][0]
    assert entry["warned"] is True
    right = run(apply(in_time(channel(303.15, "2.5 mm")), t_ref=t_ref))
    pushed = run(apply(in_time(channel(303.15, "2.5 mm")), tractions=tractions))
    reference = last_flow(right)
    assert abs(last_flow(wrong) - reference) > 0.1 * abs(reference)
    assert abs(last_flow(pushed) - reference) <= 1e-10 * abs(reference), (last_flow(pushed), reference)
    assert not found(right) and not found(pushed)


def test_in_time_a_horizontal_channel_warns_and_at_the_entering_temperature_is_quiet():
    assert found(run(in_time(horizontal(303.15), steps=2, dt=0.1)))
    assert not found(run(in_time(horizontal(293.15), steps=2, dt=0.1)))
