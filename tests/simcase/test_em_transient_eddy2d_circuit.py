# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_eddy2d`` with a ``circuit``: criteria registered before the code (2026-12-23).

D1 every array equals the engine's, called here with its own elements (a coil, two bars, a planar winding); C1 the RL
step (1e-4 of V/R); C2 the series RLC and C3 the discharge of a capacitor, on the engine tests' own mesh and steps
(their gates, seen before); C4 a source and a resistor against the coil's own voltage drive (1e-10); C5 the same
document in other units (1e-12); C6 the absorbed powers sum to zero (1e-10 of the largest); R1 the refusals. D2 (a
document without a circuit keeps every byte) was measured once, when the change was made.
"""

from __future__ import annotations

import copy
import hashlib
import json

import numpy as np
import pytest
from galerkin import circuit_eddy_current as engine
from galerkin.magnetostatics import solve_magnetostatics
from galerkin.mesh import Mesh, rectangle_mesh

from simcase import Document, run, solve_transient_eddy2d
from simcase.diagnostics import DocumentError
from test_em_transient_eddy2d import STEPS, example, in_air, magnetostatic, refusal, times


def f(doc):
    return doc["physics"]["field"]


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def _shortened(d, steps=60) -> dict:
    del d["study"]["time"]["values"][steps + 1:]
    return d


def discharge() -> dict:
    return _shortened(example("transient_eddy_capacitor_discharge"))


def bars() -> dict:
    """The two bars in series with a sine source and a resistor."""
    d = _shortened(example("transient_eddy_busbar_pair"))
    f(d)["conductors"] = {"a": {"region": "a", "nodes": ["y", "z"]}, "b": {"region": "b", "nodes": ["0", "z"]}}
    f(d)["circuit"] = {"elements": {
        "v": {"element": "voltage_source", "nodes": ["x", "0"],
              "electric_potential": {"waveform": "sine", "amplitude": "2 mV", "frequency": "2 kHz"}},
        "r": {"element": "resistor", "nodes": ["x", "y"], "resistance": "1 mOhm"}}}
    return d


# the half solenoid of galerkin's circuit tests: core, gap and winding strips, height 2 mm, 0.5 m long
TURNS, LENGTH, HEIGHT, FARAD = 100, 0.5, 2e-3, 1e-6
L_EXACT = LENGTH * TURNS ** 2 * 4e-7 * np.pi / HEIGHT * (0.012 + 0.004 / 3)
OMEGA0 = 1 / np.sqrt(L_EXACT * FARAD)


def solenoid_mesh(nx=64):
    base = rectangle_mesh(0.016, HEIGHT, nx, 1)
    x = base.nodes[base.triangles].mean(axis=1)[:, 0]
    return Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions=np.where(x < 0.012, 0, 1),
                region_names=["background", "winding"])


def solenoid(damping, volts, charge, steps=1600) -> dict:
    ohm = 2 * damping * np.sqrt(L_EXACT / FARAD)
    return {"openphysics": "0.3", "name": "A half solenoid in a series RLC circuit",
            "geometry": {"version": 1, "components": {"solenoid": {
                "dimension": "2d", "length_unit": "mm", "depth": "0.5 m",
                "domain": {"xmin": 0, "xmax": 16, "ymin": 0, "ymax": 2}, "background": {"material": "air"},
                "features": [{"name": "winding", "type": "rect", "x": 12, "y": 0, "w": 4, "h": 2,
                              "material": "air"}]}}},
            "materials": {"air": {"relative_permeability": 1}},
            "physics": {"field": {
                "type": "em.transient_eddy2d",
                "windings": {"w": {"sides": {"winding": {"turn_count": TURNS, "direction": "+z"}},
                                   "nodes": ["b", "c"]}},
                "prescribed_magnetic_vector_potential": {"left": "0 Wb/m"},
                "circuit": {"ground": "0", "elements": {
                    "source": {"element": "voltage_source", "nodes": ["a", "0"], "electric_potential": f"{volts} V"},
                    "r": {"element": "resistor", "nodes": ["a", "b"], "resistance": f"{float(ohm)!r} Ohm"},
                    "c": {"element": "capacitor", "nodes": ["c", "0"], "capacitance": "1 uF",
                          "electric_potential": f"{charge} V"}}}}},
            "mesh": {"element_size": "1 mm"},
            "study": {"type": "transient", "time": times(4 * np.pi / OMEGA0, steps)}}


def largest(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(b)))


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()


def impulses(r) -> list:
    return [d.path for d in r.doc.diagnostics if d.code == "W-CIRCUIT-IMPULSE"]


# ----------------------------------------------------------------------------- D1

def direct(case, r):
    """The engine called with this test's own elements on the run's mesh."""
    e, walls = engine, {t: 0.0 for t in f(r.doc.si)["prescribed_magnetic_vector_potential"]}
    base = {"time": np.asarray(r.doc.si["study"]["time"], dtype=float), "relative_permeability": 1.0,
            "prescribed_magnetic_vector_potential": walls}
    if case == "coil":
        return e.solve_circuit_axisymmetric_eddy_current(
            r.mesh, **base, coils={"coil": ("winding", 20.0)},
            electrical_conductivity={n: 5.8e7 if n == "plate" else 0.0 for n in r.mesh.region_names},
            circuit=e.Circuit([e.Capacitor("bank", "a", "0", capacitance=1e-5, electric_potential=100.0),
                               e.Resistor("wire", "a", "b", resistance=0.1), e.FieldBranch("coil", "b", "0")]))
    if case == "bars":
        w = 2.0 * np.pi * 2000.0
        return e.solve_circuit_eddy_current(
            r.mesh, **base, length=0.1, conductors={"a": "a", "b": "b"},
            electrical_conductivity={n: 5.8e7 if n in "ab" else 0.0 for n in r.mesh.region_names},
            circuit=e.Circuit([e.VoltageSource("v", "x", "0", electric_potential=lambda t: 0.002 * np.sin(w * t)),
                               e.Resistor("r", "x", "y", resistance=0.001), e.FieldBranch("a", "y", "z"),
                               e.FieldBranch("b", "0", "z")]))
    return e.solve_circuit_eddy_current(
        r.mesh, **base, length=LENGTH, windings={"w": {"winding": 100.0}},
        circuit=e.Circuit([e.VoltageSource("source", "a", "0", electric_potential=1.0),
                           e.Resistor("r", "a", "b", resistance=2 * np.sqrt(L_EXACT / FARAD)),
                           e.Capacitor("c", "c", "0", capacitance=FARAD, electric_potential=0.0),
                           e.FieldBranch("w", "b", "c")]))


@pytest.mark.parametrize("case", ["coil", "bars", "winding"])
def test_d1_the_document_is_the_engine_s_call(case, tmp_path):
    r = solve({"coil": discharge, "bars": bars, "winding": lambda: solenoid(1, 1, 0, 200)}[case]())
    own = direct(case, r)
    names = {"coil": ["coil"], "bars": ["a", "b"], "winding": ["w"]}[case]
    elements = {"coil": ["bank", "wire", "coil"], "bars": ["v", "r", "a", "b"],
                "winding": ["source", "r", "c", "w"]}[case]
    expected = {k: getattr(own, k) for k in ("time", "magnetic_vector_potential", "magnetic_flux_density",
                                             "current_density", "joule_power", "magnetic_energy",
                                             "numerical_dissipation")}
    expected |= {"current": np.column_stack([own.current[n] for n in names]),
                 "electric_potential": np.column_stack([own.electric_potential[n] for n in names]),
                 "element_current": np.column_stack([own.current[n] for n in elements]),
                 "element_electric_potential": np.column_stack([own.electric_potential[n] for n in elements]),
                 "element_electric_power": np.column_stack([own.electric_power[n] for n in elements]),
                 "node_electric_potential": np.column_stack(list(own.node_electric_potential.values()))}
    for key, field in (("flux_linkage", own.flux_linkage), ("stored_energy", own.stored_energy)):
        expected[key] = np.column_stack(list(field.values())) if field else np.zeros((len(own.time), 0))
    got = r.arrays()
    assert set(got) - set(expected) == {"node_coordinates", "triangles", "triangle_regions"}
    assert [k for k, v in expected.items() if sha(v) != sha(got[k])] == []
    r.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["field_layout"].endswith("circuit-p1-v1") and list(summary["circuit"]["elements"]) == elements
    assert {k: v.shape for k, v in got.items()} == {k: tuple(v) for k, v in summary["field_shapes"].items()}
    block, lost = summary["circuit"], own.numerical_dissipation
    assert block["total_numerical_dissipation"]["value"] == lost.sum()
    assert abs(block["largest_numerical_dissipation"]["value"]) == np.abs(lost).max()
    stored = own.magnetic_energy + sum(own.stored_energy.values(), np.zeros(len(lost)))
    assert block["largest_total_stored_energy"]["value"] == stored.max()
    assert impulses(r) == []


# ----------------------------------------------------------------------------- C1 to C6

def coil_step() -> dict:
    """The coil in air (not its plate) with 1 V through 0.1 Ohm."""
    d = in_air(example("transient_eddy_coil_over_plate"))
    f(d)["coils"]["coil"] = {"region": "winding", "turn_count": 20, "nodes": ["b", "0"]}
    f(d)["circuit"] = {"elements": {
        "v": {"element": "voltage_source", "nodes": ["a", "0"], "electric_potential": "1 V"},
        "r": {"element": "resistor", "nodes": ["a", "b"], "resistance": "0.1 Ohm"}}}
    return d


def test_c1_the_rl_step():
    air = in_air(example("transient_eddy_coil_over_plate"))
    inductance = 2 * solve(magnetostatic(air, {"coil": 20})).magnetic_energy
    tau = inductance / 0.1
    d = coil_step()
    d["study"]["time"] = times(5 * tau, 5 * STEPS)
    r = solve(d)
    exact = 10.0 * (1 - np.exp(-r.time / tau))
    errors = [float(abs(r.current[k * STEPS, 0] - exact[k * STEPS]) / 10.0) for k in (1, 2, 5)]
    print("C1:", errors)
    assert max(errors) <= 1e-4


def rlc_exact(t, volts, r, inductance, c, v0):
    a, w2, u = r / (2 * inductance), 1 / (inductance * c), volts - v0
    w = np.sqrt(complex(a * a - w2))
    if abs(w) ** 2 <= 1e-9 * w2:
        return u / inductance * t * np.exp(-a * t), volts - u * np.exp(-a * t) * (1 + a * t)
    p, m = -a + w, -a - w
    i = u / (2 * inductance * w) * (np.exp(p * t) - np.exp(m * t))
    return i.real, volts - u * ((p * np.exp(m * t) - m * np.exp(p * t)) / (p - m)).real


@pytest.mark.parametrize("damping, volts, charge, gate", [(0.1, 1, 0, 2e-4), (1, 1, 0, 5e-4), (3, 1, 0, 3e-3),
                                                         (0.1, 0, 1, 2e-4)])
def test_c2_c3_series_rlc_and_a_discharge(damping, volts, charge, gate):
    mesh = solenoid_mesh()
    field = solve_magnetostatics(mesh, relative_permeability=1.0, conductors={"w": ("winding", 100.0)},
                                 prescribed_magnetic_vector_potential={"left": 0.0})
    r = solve_transient_eddy2d(Document.from_dict(solenoid(damping, volts, charge)),
                               (mesh, {"background": "air", "winding": "air"}))
    current, voltage = rlc_exact(r.time, volts, 2 * damping * np.sqrt(L_EXACT / FARAD),
                                 2 * LENGTH * field.magnetic_energy_per_depth, FARAD, charge)
    errors = largest(r.current[:, 0], current), float(np.max(np.abs(r.solved.electric_potential["c"] - voltage)))
    print("C2/C3:", damping, errors)
    assert errors[0] <= gate and errors[1] <= 2e-4


def test_c4_a_source_and_a_resistor_are_the_coil_s_voltage_drive():
    old = _shortened(example("transient_eddy_coil_over_plate"))
    f(old)["coils"]["coil"] = {"region": "winding", "turn_count": 20, "electric_potential": "1 V",
                               "resistance": "0.1 Ohm"}
    new = _shortened(example("transient_eddy_coil_over_plate"))
    f(new).update({k: f(coil_step())[k] for k in ("coils", "circuit")})
    a, b = solve(old), solve(new)
    error = largest(b.current, a.current)
    print("C4:", error)
    assert error <= 1e-10


def test_c5_other_units():
    d = discharge()
    f(d)["circuit"]["elements"]["choke"] = {"element": "inductor", "nodes": ["a", "c"], "inductance": "0.002 mH"}
    f(d)["circuit"]["elements"]["wire"]["nodes"] = ["c", "b"]
    other = copy.deepcopy(d)
    e = f(other)["circuit"]["elements"]
    e["bank"].update(capacitance="0.00001 F", electric_potential="0.1 kV")
    e["wire"]["resistance"], e["choke"]["inductance"] = "0.0001 kOhm", "2000 nH"
    values = other["study"]["time"]["values"]
    other["study"]["time"] = {"unit": "ms", "values": [round(v * 1e-3, 9) for v in values]}
    a, b = solve(d), solve(other)
    error = max(largest(b.arrays()[k], a.arrays()[k]) for k in ("element_current", "node_electric_potential",
                                                                "stored_energy", "magnetic_vector_potential"))
    print("C5:", error)
    assert error <= 1e-12


@pytest.mark.parametrize("make", [discharge, bars, lambda: solenoid(0.1, 1, 0, 200)])
def test_c6_the_absorbed_powers_sum_to_zero(make):
    power = solve(make()).arrays()["element_electric_power"][1:]
    error = float(np.abs(power.sum(axis=1)).max() / np.abs(power).max())
    print("C6:", error)
    assert error <= 1e-10


# ----------------------------------------------------------------------------- after the reviews

def on_coil(elements, dt, steps=20) -> dict:
    """The coil in air, open, beside a circuit of its own."""
    d = in_air(example("transient_eddy_coil_over_plate"))
    f(d)["coils"]["coil"] = {"region": "winding", "turn_count": 20, "nodes": ["open", "0"]}
    f(d)["circuit"] = {"elements": elements}
    d["study"]["time"], d["mesh"]["element_size"] = times(steps * dt, steps), "4 mm"
    return d


def charged(ohm, dt) -> dict:
    volt = {"element": "voltage_source", "nodes": ["a", "0"], "electric_potential": "7 V"}
    load = {"element": "capacitor", "capacitance": "1 uF"}
    if ohm is None:
        return on_coil({"v": volt, "c": {**load, "nodes": ["a", "0"]}}, dt)
    return on_coil({"v": volt, "r": {"element": "resistor", "nodes": ["a", "b"], "resistance": f"{ohm} Ohm"},
                    "c": {**load, "nodes": ["b", "0"]}}, dt)


@pytest.mark.parametrize("ohm", [None, 0.001])
def test_f1_f3_a_capacitor_on_a_stepped_source_follows_the_time_step(ohm):
    peaks = []
    for dt in (1e-5, 1e-6):
        r = solve(charged(ohm, dt))
        assert impulses(r) == ["physics.field.circuit.elements.c"]
        peaks.append(r.summary()["circuit"]["elements"]["c"]["largest_current"]["value"])
        # what any real resistance would lose; BDF2's next step takes it back, so that the sum is about 0
        lost = r.summary()["circuit"]["largest_numerical_dissipation"]["value"]
        assert lost == pytest.approx(0.5 * 1e-6 * 7.0 ** 2, rel=2e-3, abs=0)
    assert peaks[1] / peaks[0] == pytest.approx(10.0, rel=1e-2, abs=0)


def test_f1_a_current_step_into_a_coil_and_an_inductor():
    d = on_coil({"i": {"element": "current_source", "nodes": ["0", "a"], "current": "1 A"},
                 "choke": {"element": "inductor", "nodes": ["a", "b"], "inductance": "1 mH"}}, 1e-5)
    f(d)["coils"]["coil"]["nodes"] = ["b", "0"]
    r = solve(d)
    assert sorted(impulses(r)) == ["physics.field.circuit.elements.choke", "physics.field.coils.coil"]
    ramp = {"waveform": "table", "time": {"unit": "us", "values": [0, 100]}, "values": {"unit": "A", "values": [0, 1]}}
    f(d)["circuit"]["elements"]["i"]["current"] = ramp
    assert impulses(solve(d)) == []


def test_f1_two_capacitors_joined_by_a_switch():
    cap = {"element": "capacitor", "capacitance": "1 uF"}
    r = solve(on_coil({
        "c1": {**cap, "nodes": ["a", "0"], "electric_potential": "7 V"}, "c2": {**cap, "nodes": ["b", "0"]},
        "q": {"element": "switch", "nodes": ["a", "b"], "resistance": "1 mOhm", "blocking_resistance": "1e4 kOhm",
              "time": {"unit": "us", "values": [100]}}}, 1e-5))
    assert impulses(r) == ["physics.field.circuit.elements.c1", "physics.field.circuit.elements.c2"]


def test_f2_a_charge_that_the_step_resolves_is_silent():
    assert impulses(solve(charged(1, 0.5e-6))) == []


def test_f6_half_of_a_symmetric_pair_with_twice_the_depth():
    """The plane between the bars is a flux wall; the bars are in series."""
    whole = bars()
    half = copy.deepcopy(whole)
    component = half["geometry"]["components"]["bars"]
    component["domain"]["xmin"], component["depth"] = 0, "200 mm"
    component["features"] = [x for x in component["features"] if x["name"] == "b"]
    f(half)["conductors"] = {"b": {"region": "b", "nodes": ["y", "0"]}}
    a, b = solve(whole), solve(half)
    error = largest(b.current[:, 0], a.current[:, 0])
    power = largest(b.joule_power, a.joule_power)
    print("F6:", error, power)
    assert error <= 1e-2 and power <= 1e-2


# ----------------------------------------------------------------------------- R1

C, E = "physics.field.circuit", "physics.field.circuit.elements"


def _set(entry, **values):
    return lambda d: f(d)["circuit"]["elements"][entry].update(values)


def _add(name, **spec):
    return lambda d: f(d)["circuit"]["elements"].update({name: spec})


def _drop(entry, key):
    return lambda d: f(d)["circuit"]["elements"][entry].pop(key)


V, OHM = {"element": "voltage_source", "electric_potential": "1 V"}, {"element": "resistor", "resistance": "1 Ohm"}
AMPERE = {"element": "current_source", "current": "1 A"}
REFUSALS = {
    "a floating node": (discharge, _add("x", nodes=["p", "q"], **OHM), "E-CONTRACT", C),
    "a loop of voltage sources": (discharge, lambda d: (_add("x", nodes=["p", "0"], **V)(d),
                                                       _add("y", nodes=["p", "0"], **V)(d)), "E-CONTRACT", C),
    "a cut set of current sources": (discharge, lambda d: (_add("x", nodes=["p", "0"], **AMPERE)(d),
                                                          _add("y", nodes=["p", "q"], **OHM)(d)), "E-CONTRACT", C),
    "both ends on one node": (discharge, _set("wire", nodes=["a", "a"]), "E-CONTRACT", f"{E}.wire.nodes"),
    "three nodes": (discharge, _set("wire", nodes=["a", "b", "c"]), "E-VALUE-FORM", f"{E}.wire.nodes"),
    "an unknown element": (discharge, _set("wire", element="memristor"), "E-VALUE-FORM", f"{E}.wire.element"),
    "another element's key": (discharge, _set("wire", capacitance="1 uF"), "E-KEY-UNKNOWN", f"{E}.wire.capacitance"),
    "a missing value": (discharge, _drop("wire", "resistance"), "E-KEY-MISSING", f"{E}.wire.resistance"),
    "a resistance of zero": (discharge, _set("wire", resistance="0 Ohm"), "E-DOMAIN", f"{E}.wire.resistance"),
    "a negative inductance": (discharge, _add("x", element="inductor", nodes=["a", "b"], inductance="-1 mH"),
                              "E-DOMAIN", f"{E}.x.inductance"),
    "a negative capacitance": (discharge, _set("bank", capacitance="-1 uF"), "E-DOMAIN", f"{E}.bank.capacitance"),
    "a waveform on a capacitor": (discharge, _set("bank", electric_potential={
        "waveform": "sine", "amplitude": "1 V", "frequency": "1 Hz"}), "E-VALUE-FORM", f"{E}.bank.electric_potential"),
    "a name used twice": (discharge, _add("coil", nodes=["a", "b"], **OHM), "E-CONTRACT", f"{E}.coil"),
    "a ground nothing joins": (discharge, lambda d: f(d)["circuit"].update(ground="earth"), "E-CONTRACT",
                               f"{C}.ground"),
    "a coil without nodes": (discharge, lambda d: f(d)["coils"]["coil"].pop("nodes"), "E-KEY-MISSING",
                             "physics.field.coils.coil.nodes"),
    "a coil with its own drive": (discharge, lambda d: f(d)["coils"]["coil"].update(current="1 A"), "E-CONTRACT",
                                  "physics.field.coils.coil.current"),
    "a coil with its own resistance": (discharge, lambda d: f(d)["coils"]["coil"].update(resistance="1 Ohm"),
                                       "E-CONTRACT", "physics.field.coils.coil.resistance"),
    "nodes without a circuit": (discharge, lambda d: f(d).pop("circuit"), "E-CONTRACT",
                                "physics.field.coils.coil.nodes"),
    "windings without a circuit": (lambda: solenoid(1, 1, 0, 4), lambda d: f(d).pop("circuit"), "E-CONTRACT",
                                   "physics.field.windings"),
    "windings on an axisymmetric component": (discharge, lambda d: f(d).update(windings={"w": {
        "sides": {"winding": {"turn_count": 1, "direction": "+z"}}, "nodes": ["a", "0"]}}), "E-CONTRACT",
        "physics.field.windings"),
    "a planar component without its depth": (bars, lambda d: d["geometry"]["components"]["bars"].update(depth=None),
                                             "E-KEY-MISSING", "geometry.components.bars.depth"),
    "a winding on a conductor": (bars, lambda d: f(d).update(windings={"w": {
        "sides": {"a": {"turn_count": 1, "direction": "+z"}}, "nodes": ["x", "0"]}}), "E-CONTRACT",
        "physics.field.windings.w.sides.a"),
    "a core loss beside a circuit": (discharge, lambda d: f(d).update(core_loss={
        "period": "0.02 ms", "regions": {"winding": {"law": "steinmetz", "reference_core_loss_density": "1 W/m^3",
                                                    "reference_frequency": "1 kHz", "reference_magnetic_flux_density": "1 T",
                                                    "frequency_exponent": 1.4, "flux_density_exponent": 2}}}),
        "E-CONTRACT", "physics.field.core_loss"),
    "a conducting region that is no conductor": (bars, lambda d: f(d)["conductors"].pop("a"), "E-KEY-MISSING",
                                                "physics.field.conductors"),
    "a circuit without a field source": (discharge, lambda d: f(d).update(coils={}), "E-KEY-MISSING",
                                         "physics.field.coils"),
}


@pytest.mark.parametrize("case", REFUSALS)
def test_r1_refusals(case, monkeypatch):
    make, change, code, path = REFUSALS[case]
    d = make()
    change(d)
    monkeypatch.setattr("simcase.em_axisymmetric.mesh", lambda doc: pytest.fail("refused after meshing"))
    got = refusal(d)
    assert got[:2] == (code, path), got


def test_the_document_summary_names_the_circuit():
    assert "circuit bank (capacitor), wire (resistor)" in Document.from_dict(discharge()).summary()
    text = Document.from_dict(solenoid(1, 1, 0, 4)).summary()
    assert "windings w" in text and "over the depth" in text
    with pytest.raises(DocumentError):
        solve(discharge() | {"study": {"type": "single"}})


def test_a_side_along_minus_z_reverses_the_field():
    plus, minus = solenoid(1, 1, 0, 20), solenoid(1, 1, 0, 20)
    f(minus)["windings"]["w"]["sides"]["winding"]["direction"] = "-z"
    a, b = solve(plus), solve(minus)
    assert np.array_equal(a.current, b.current) and np.any(a.current)
    assert np.array_equal(a.magnetic_vector_potential, -b.magnetic_vector_potential)


def test_the_largest_numerical_dissipation_of_an_equal_loss_and_give_back_is_the_first():
    """BDF2 loses 0.5 C V^2 at the capacitor's first step and gives it back at the next: two magnitudes equal to
    rounding. The summary named whichever rounded larger, so macOS (Accelerate) reported -2.45e-5 J at the second step
    and Linux +2.45e-5 J at the first. Made one ulp larger at the give-back here, the report stays at the first step
    (before the change it took the give-back's sign and time)."""
    import dataclasses
    from simcase import em_circuit
    r = solve(charged(None, 1e-5))
    solved = r.solved
    lost = np.array(solved.numerical_dissipation, dtype=float)
    k = int(np.argmax(np.abs(lost)))
    lost[k + 1] = -np.nextafter(abs(lost[k]), np.inf)
    tilted = dataclasses.replace(solved, numerical_dissipation=lost)
    out = em_circuit.summary(tilted, r.solver_arguments["circuit"].ground, lambda v, q: {"value": v})
    assert out["largest_numerical_dissipation"]["value"] == lost[k] > 0
    assert out["largest_numerical_dissipation"]["time"]["value"] == solved.time[k]


def test_a_numerical_dissipation_that_is_not_finite_is_reported_where_it_is():
    """With a NaN in the series the tie rule found no step and raised IndexError (review of the rule above); the
    summary reports the first value that is not finite at its step, as before the rule."""
    import dataclasses
    from simcase import em_circuit
    r = solve(charged(None, 1e-5))
    lost = np.array(r.solved.numerical_dissipation, dtype=float)
    lost[3] = np.nan
    out = em_circuit.summary(dataclasses.replace(r.solved, numerical_dissipation=lost),
                             r.solver_arguments["circuit"].ground, lambda v, q: {"value": v})
    assert np.isnan(out["largest_numerical_dissipation"]["value"])
    assert out["largest_numerical_dissipation"]["time"]["value"] == r.solved.time[3]
