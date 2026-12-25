# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""flow.compressible2d after its first document review: start-up misuse in a steady run, no possible inflow, the
steady-state measures and the per-boundary summary. The criteria and cases were registered before the code (A1-A4,
U1-U9, A3s, E1); the slow cases run outside the default suite."""

import math

import numpy as np
import pytest
from simcase import Document, run
from simcase import compressible_flow2d as kind
from simcase.diagnostics import DocumentError

AIR = {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)", "source": "calorically perfect air"}
G, R = 1.4, 287.05


def at_rest(p=1e5, t=300.0):
    return {"mass_density": f"{p / (R * t)!r} kg/m^3", "velocity": ["0 m/s", "0 m/s"], "pressure": f"{p!r} Pa"}


def document(entry, domain, features=(), element_size="40 mm", study=None):
    return {"openphysics": "0.3", "name": "case",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": domain[0], "ymin": 0, "ymax": domain[1]},
                "background": {"material": "air"}, "features": list(features)}}},
            "materials": {"air": dict(AIR)}, "physics": {"gas": {"type": "flow.compressible2d", **entry}},
            "mesh": {"element_size": element_size}, "study": study or {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def converging(p0=1.2e5, t0=290.0, p_out=1e5, transits=10.0, transient=False, outlet=None):
    """A 1 m duct from 0.3 m to 0.2 m high (a void wedge on top), slip walls; end time = transits x 1 m over the
    isentropic inlet speed (registration U1)."""
    m_out = math.sqrt(5 * ((p0 / p_out) ** (0.4 / 1.4) - 1)) if p0 > p_out else 0.0
    u_out = m_out * math.sqrt(G * R * t0 / (1 + 0.2 * m_out ** 2))
    end = transits / max(u_out * 0.2 / 0.3, 1.0)
    entry = {"initial": at_rest(p_out, t0),
             "subsonic_inflow": {"left": {"total_pressure": f"{p0!r} Pa", "total_temperature": f"{t0!r} K",
                                          "flow_direction": [1, 0]}},
             "subsonic_outflow": {"right": {"pressure": f"{p_out!r} Pa"}},
             "slip_wall": ["bottom", "top", "outer"], "end_time": f"{end!r} s"}
    if outlet is not None:
        entry.pop("subsonic_outflow")
        entry.update(outlet)
    study = None
    if transient:
        entry.pop("end_time")
        study = {"type": "transient", "time": {"unit": "s", "values": [end * k / 10 for k in range(11)]}}
    lid = {"name": "lid", "type": "polygon", "material": None,
           "points": [[0.0, 0.3], [1.0, 0.2], [1.0, 0.31], [0.0, 0.31]]}
    return document(entry, (1.0, 0.31), features=[lid], study=study)


def nozzle(exit_condition):
    entry = {"initial": at_rest(1e5, 300.0),
             "subsonic_inflow": {"left": {"total_pressure": "150000 Pa", "total_temperature": "300 K",
                                          "flow_direction": [1, 0]}},
             "slip_wall": ["bottom", "top", "outer"], "end_time": "20 ms", **exit_condition}
    lid = {"name": "lid", "type": "polygon", "material": None,
           "points": [[0.0, 0.3], [0.6, 0.2], [1.2, 0.3], [1.2, 0.31], [0.0, 0.31]]}
    return document(entry, (1.2, 0.31), features=[lid])


def closed_box(transits):
    """Registration amendment 1, V1/V2: a closed 1 m x 0.1 m box, slip walls, a weak pulse (1.1 bar left half)."""
    a = math.sqrt(G * R * 300.0)
    entry = {"initial_per_region": {"left_half": at_rest(1.1e5), "background": at_rest(1e5)},
             "slip_wall": ["left", "right", "bottom", "top"], "end_time": f"{transits / a!r} s"}
    return document(entry, (1.0, 0.1), element_size="20 mm",
                    features=[{"name": "left_half", "type": "rect", "x": 0, "y": 0, "w": 0.5, "h": 0.1,
                               "material": "air"}])


def codes(doc):
    return {(d.code, d.path) for d in doc.diagnostics}


def validated(data):
    doc = Document.from_dict(data)
    doc.validate()
    return doc


# ----------------------------------------------------------------------------- A2: no inflow is possible

def test_u6_no_inflow_is_refused_at_equality_and_not_just_above():
    with pytest.raises(DocumentError) as error:
        validated(converging(p0=1e5))
    found = error.value.diagnostics[0] if error.value.diagnostics else error.value
    assert (found.code, found.path) == ("E-DOMAIN", "physics.gas.subsonic_inflow.left.total_pressure")
    assert "no steady inflow is possible" in str(error.value)
    validated(converging(p0=1.0001e5))                      # injection (e): > not >=


def test_u7_a_transient_study_names_the_cause_instead():
    doc = validated(converging(p0=1e5, transient=True))
    words = [d.message for d in doc.diagnostics if d.code == "W-LOW-MACH"]
    assert len(words) == 1 and words[0].startswith("no steady inflow")


@pytest.mark.parametrize("exit_condition", [{"supersonic_outflow": ["right"]},
                                            {"subsonic_outflow": {"right": {"pressure": "20000 Pa"}}}])
def test_u9_a_critical_outflow_is_not_refused(exit_condition):
    validated(nozzle(exit_condition))


def test_no_inflow_rule():
    rest = {"background": (1.0, 0.0, 0.0, 1e5)}
    p = {"subsonic_inflow": {"a": {"total_pressure": 1e5}}, "subsonic_outflow": {"b": {"pressure": 1e5}}}
    assert kind.no_inflow(p, rest) == ("a", 1e5, 1e5)
    assert kind.no_inflow(p, {"background": (1.0, 5.0, 0.0, 1e5)}) is None          # not at rest
    assert kind.no_inflow({**p, "supersonic_inflow": {"c": {}}}, rest) is None
    assert kind.no_inflow({"subsonic_inflow": p["subsonic_inflow"]}, rest) is None   # no outlet pressure


# ----------------------------------------------------------------------------- A3: the measures

def records(end=1.0, steps=1000, flow=10.0, wobble=0.0, period=None, drift=0.0, tags=2):
    """Per-step records of a constant through-flow (in at tag 0, out at tag 1) with an optional sinusoid."""
    t = np.linspace(end / steps, end, steps)
    period = period or 0.05 * end
    q = flow * (1 + wobble / 2 * np.sin(2 * np.pi * t / period) + drift * t / end)
    mass = np.stack([-q, q] + [np.zeros_like(t)] * (tags - 2), axis=1)
    force = np.zeros((steps, tags, 2))
    force[:, 0, 0], force[:, 1, 0] = -3.0, 2.0
    return t, mass, force


def test_a3s_amplitude_alone():
    t, mass, force = records(wobble=3e-2)                    # peak to peak 3e-2 S; the period divides both windows
    m = kind.steady_measures(t, mass, force, 1.0)
    assert m["mass_flow_drift"] < 1e-3 and m["mass_imbalance"] < 1e-12
    assert m["mass_flow_amplitude"] == pytest.approx(3e-2, rel=1e-2)
    assert m["settled"] is False and m["reason"] == "mass_flow_amplitude"
    t, mass, force = records(wobble=1e-2)
    assert kind.steady_measures(t, mass, force, 1.0)["settled"] is True


def test_injection_f_without_the_amplitude_measure_the_oscillation_passes(monkeypatch):
    t, mass, force = records(wobble=3e-2)
    monkeypatch.setattr(kind, "STEADY_AMPLITUDE", math.inf)
    assert kind.steady_measures(t, mass, force, 1.0)["settled"] is True


def test_drift_and_imbalance():
    t, mass, force = records(drift=0.2)                      # +2% of the flow per tenth
    m = kind.steady_measures(t, mass, force, 1.0)
    assert m["mass_flow_drift"] == pytest.approx(0.02 / 1.19, rel=2e-2) and m["settled"] is False
    t, mass, force = records()
    mass[:, 1] *= 0.98                                        # the domain still stores 2% of the inflow
    m = kind.steady_measures(t, mass, force, 1.0)
    assert m["mass_imbalance"] == pytest.approx(0.02 / 1.0, rel=1e-6) and m["settled"] is False


def test_injection_c_a_flipped_sign_is_seen_as_imbalance():
    t, mass, force = records()
    mass[:, 0] *= -1
    assert kind.steady_measures(t, mass, force, 1.0)["mass_imbalance"] == pytest.approx(2.0)


def test_injection_b_the_windows_are_the_last_two_tenths():
    t, mass, force = records()
    mass[t <= 0.2] *= 5.0                                     # a start-up in the first fifth changes nothing
    assert kind.steady_measures(t, mass, force, 1.0)["settled"] is True
    mass[t > 0.9] *= 1.05                                     # a change inside the last fifth is judged
    assert kind.steady_measures(t, mass, force, 1.0)["settled"] is False


def test_y4_a_body_force_doubling_is_caught_with_its_own_scale():
    t, mass, force = records(tags=3)
    force[:, 0, 0], force[:, 1, 0] = -2e5, 2e5                 # long duct walls
    force[:, 2, 0] = 1.6e3                                     # a body
    pressure = np.zeros((len(t), 3))
    pressure[:, 0] = pressure[:, 1] = 2e5
    pressure[:, 2] = 4e4                                       # the body's own integral of p
    grow = t > 0.9
    force[grow, 2, 0] *= 1 + (t[grow] - 0.9) / 0.1              # doubles linearly over W2 only
    own = kind.steady_measures(t, mass, force, 1.0, pressure=pressure)
    assert own["settled"] is False and "force_drift" in own["reason"]
    # injection (h): the old largest-boundary scale misses it
    f1 = force[(t > 0.8) & (t <= 0.9)].mean(axis=0)
    f2 = force[t > 0.9].mean(axis=0)
    largest = np.linalg.norm(f2, axis=-1).max()
    assert np.linalg.norm(f2[2] - f1[2]) / largest < 1e-2                  # 4e-3 against the duct walls


def test_m2_the_range_is_per_component_and_injection_i():
    t, mass, force = records()
    force[:, 1, 0] = 100.0
    force[:, 1, 1] = 19.0 * np.sin(2 * np.pi * t / 0.05)       # lift +-19 on a drag of 100
    pressure = np.full((len(t), 2), 1e3)
    m = kind.steady_measures(t, mass, force, 1.0, pressure=pressure)
    assert m["force_amplitude"] == pytest.approx(38.0 / 1e3, rel=1e-2) and m["settled"] is False
    magnitude = np.ptp(np.linalg.norm(force[t > 0.9, 1], axis=-1)) / 1e3         # |F|: second order
    assert magnitude < 2e-2


def test_m3_the_mass_scale_has_a_floor_and_injection_j():
    t, mass, force = records(flow=0.0)
    mass[:, 0] = 8e-14 * np.sin(t * 50)                        # rounding at an open side of gas at rest
    mass[:, 1] = 0.0
    floored = kind.steady_measures(t, mass, force, 1.0, mass_floor=1e-6 * 1.16 * 347 * 0.3)
    assert floored["mass_flow_drift"] < 1e-6 and floored["settled"] is True
    bare = kind.steady_measures(t, mass, force, 1.0, mass_floor=0.0)
    assert bare["settled"] is False


def test_h2_nothing_to_measure_is_not_judged():
    t = np.linspace(0.001, 1.0, 1000)
    m = kind.steady_measures(t, np.zeros((1000, 0)), np.zeros((1000, 0, 2)), 1.0, pressure=np.zeros((1000, 0)))
    assert m["settled"] is None and m["reason"] == "nothing to measure"


def test_the_window_is_at_least_a_round_trip_and_not_over_half_the_run():
    t, mass, force = records()
    assert kind.steady_window(1.0, 0.01) == pytest.approx(0.1)
    assert kind.steady_window(1.0, 0.08) == pytest.approx(0.16)
    m = kind.steady_measures(t, mass, force, 1.0, t_a=0.13)       # 2 w = 0.52 > T/2
    assert m["settled"] is None and m["reason"] == "window"
    assert kind.steady_measures(t, mass, force, 1.0, t_a=0.12)["settled"] is True


def test_m4_a_supersonic_exit_lifts_the_no_inflow_rule():
    rest = {"background": (1.0, 0.0, 0.0, 1e5)}
    p = {"subsonic_inflow": {"a": {"total_pressure": 1e5}}, "subsonic_outflow": {"b": {"pressure": 1.2e5}},
         "supersonic_outflow": ["c"]}
    assert kind.no_inflow(p, rest) is None


def test_a_closed_domain_has_no_mass_measures_and_too_few_steps_none():
    t, mass, force = records()
    m = kind.steady_measures(t, mass, force, 1.0, open_tags=[False, False])
    assert m["mass_flow_drift"] is m["mass_imbalance"] is m["mass_flow_amplitude"] is None
    assert m["force_drift"] is not None
    few = kind.steady_measures(t[-3:], mass[-3:], force[-3:], 1.0)
    assert few["settled"] is None and "too few steps" in few["words"]


# ----------------------------------------------------------------------------- A1 and the engine records (runs)

@pytest.fixture(scope="module")
def short_duct():
    doc = Document.from_dict(converging(transits=1.0))
    return doc, run(doc, verbose=False)


def test_u2_one_transit_is_not_steady_and_its_start_up_is_information(short_duct):
    doc, result = short_duct
    found = codes(doc)
    assert ("W-NOT-STEADY", "physics.gas.end_time") in found
    assert ("I-STARTUP-MISUSE", "physics.gas.subsonic_outflow.right") in found
    assert not any(c == "W-OUTFLOW-BACKFLOW" for c, _p in found)
    info = [d.message for d in doc.diagnostics if d.code == "I-STARTUP-MISUSE"][0]
    assert "last at t = " in info and "not in the last tenth" in info
    summary = result.summary()
    # one inflow transit is about four acoustic transits: not judged (amendment 1), still warned
    assert summary["steady_state"]["settled"] is None and summary["misuse_in_last_interval"] == []
    assert summary["steady_state"]["line"] == "not judged: shorter than 10 acoustic transits"
    assert summary["steady_state"]["acoustic_transits"] < 10
    assert summary["misuse_judged_part"] == "the last tenth of the run"


def test_the_judged_windows_carry_their_unit_beside_the_number(short_duct):
    steady = short_duct[1].summary()["steady_state"]
    assert not [k for k in steady if k.endswith("_s")]                    # no unit in a name
    first, last = steady["windows"]
    assert first["to"] == last["from"] and {v["unit"] for w in (first, last) for v in w.values()} == {"s"}
    assert last["to"]["value"] - last["from"]["value"] == pytest.approx(steady["window_length"]["value"], rel=1e-12)


def test_e1_the_records_sum_to_the_impulse_and_the_mass_balance(short_duct):
    _doc, result = short_duct
    s = result.solved
    dt = np.diff(np.concatenate([[0.0], s.step_time]))
    assert len(s.step_time) == s.step_count and s.step_time[-1] == pytest.approx(float(s.time[-1]), rel=1e-12)
    impulse = np.tensordot(dt, s.boundary_force_per_depth, axes=(0, 0))
    assert np.abs(impulse - s.boundary_impulse_per_depth).max() <= 1e-12 * np.abs(s.boundary_impulse_per_depth).max()
    nodes, tri = np.asarray(result.mesh.nodes), np.asarray(result.mesh.triangles)
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    area = 0.5 * np.abs((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0])
    stored = area @ (np.asarray(s.density)[-1] - np.asarray(s.density)[0])
    left = np.tensordot(dt, s.boundary_mass_flow_per_depth, axes=(0, 0)).sum()
    assert abs(left + stored) <= 1e-12 * abs(stored)


def test_a4_the_boundary_summary(short_duct):
    _doc, result = short_duct
    summary = result.summary()
    flows = summary["boundary_mass_flow_per_depth"]
    assert flows["left"]["mean"]["value"] < 0 < flows["right"]["mean"]["value"]
    assert flows["left"]["mean"]["unit"] == "kg/(s m)"
    assert set(summary["boundary_mean_pressure"]) == {"left", "right"}             # open boundaries only
    assert summary["boundary_mean_pressure"]["right"]["unit"] == "Pa"
    assert 0 < summary["boundary_mean_mach_number"]["right"] < 1
    assert summary["boundary_force_per_depth"]["bottom"]["unit"] == "N/m"
    assert summary["boundary_window"]["part"] == "the judged window (max(T/10, 2 t_a))"


def test_v5_the_transit_rule_at_its_boundary():
    t_a = 2.88e-3
    assert not kind.transit_judged(kind.ACOUSTIC_TRANSITS * t_a * (1 - 1e-9), t_a)
    assert kind.transit_judged(kind.ACOUSTIC_TRANSITS * t_a * (1 + 1e-9), t_a)


def test_injection_g_the_transit_uses_the_longer_side():
    doc = validated(closed_box(5.0))
    g, r, _m = kind.gas(doc)
    _n, p, _path = kind.common.entry(doc)
    states = {"left_half": kind._state(p["initial_per_region"]["left_half"]),
              "background": kind._state(p["initial_per_region"]["background"])}
    t_a, speed, length = kind.acoustic_transit(doc, p, g, r, states)
    assert length == 1.0 and t_a == pytest.approx(1.0 / math.sqrt(G * R * 300.0), rel=1e-12)


def test_misuse_in_last_tenth_reads_the_last_growth():
    class Solved:
        time = np.array([0.0, 1.0])
        misuse_last_time_by_tag = {"clipped_inflow_edge_stages": {"a": 0.95},
                                   "outflow_backflow_edge_stages": {"b": 0.9}}
    assert kind.misuse_in_last_tenth(Solved) == ["clipped_inflow_edge_stages"]          # 0.9 is not after 0.9 T


# ----------------------------------------------------------------------------- slow: the registered long cases

@pytest.mark.slow
def test_u1_ten_transits_settle_and_warn_nothing():
    doc = Document.from_dict(converging())
    result = run(doc, verbose=False)
    found = {c for c, _p in codes(doc)}
    assert not found & {"W-INFLOW-CLIPPED", "W-OUTFLOW-BACKFLOW", "W-NOT-STEADY"}
    m = result.summary()["steady_state"]
    assert m["settled"] is True
    assert abs(result.summary()["boundary_mean_pressure"]["right"]["value"] - 1e5) <= 1e3


@pytest.mark.slow
def test_u4_a_persistent_misuse_is_still_warned():
    doc = Document.from_dict(converging(outlet={"subsonic_inflow": {
        "left": {"total_pressure": "120000 Pa", "total_temperature": "290 K", "flow_direction": [1, 0]},
        "right": {"total_pressure": "100000 Pa", "total_temperature": "290 K", "flow_direction": [-1, 0]}}}))
    run(doc, verbose=False)
    words = [d.message for d in doc.diagnostics if d.code == "W-INFLOW-CLIPPED"]
    assert len(words) == 1 and "in the judged last tenth" in words[0]


@pytest.mark.slow
def test_u5_injection_a_a_transient_study_keeps_the_interval_rule():
    doc = Document.from_dict(converging(transient=True))
    result = run(doc, verbose=False)
    assert ("W-OUTFLOW-BACKFLOW", "physics.gas.subsonic_outflow.right") in codes(doc)
    assert not any(c == "I-STARTUP-MISUSE" for c, _p in codes(doc))
    assert result.summary()["misuse_judged_part"] == "the last output interval"
    assert result.summary()["steady_state"] is None


@pytest.mark.slow
def test_v1_five_acoustic_transits_are_not_judged():
    doc = Document.from_dict(closed_box(5.0))
    result = run(doc, verbose=False)
    m = result.summary()["steady_state"]
    assert m["settled"] is None and m["acoustic_transits"] == pytest.approx(5.0)
    words = [d.message for d in doc.diagnostics if d.code == "W-NOT-STEADY"]
    assert len(words) == 1 and words[0].startswith("not judged")


def test_h1_strict_ends_with_3_on_a_run_that_is_not_steady_and_0_with_accept(tmp_path, capsys):
    import json
    from simcase.cli import main
    tree = converging(transits=1.5)
    codes_seen = []
    for name, accept in (("plain", None), ("accepted", {"W-NOT-STEADY": "a start-up run, read as such"})):
        if accept:
            tree["physics"]["gas"]["accept"] = accept
        folder = tmp_path / name
        folder.mkdir()
        path = folder / "model.json"
        path.write_text(json.dumps(tree), encoding="utf-8")
        codes_seen.append(main(["run", "--strict", "-q", str(path), "-o", str(folder / "out")]))
        capsys.readouterr()
    assert codes_seen == [3, 0]
