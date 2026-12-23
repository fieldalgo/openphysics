# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Diodes and switches in the ``circuit`` of ``em.transient_eddy2d``: criteria registered before the code (2026-12-23).

D3 every array equals the engine's, called here with its own elements; K1 a half-wave rectifier (1e-4 of the largest
current), K2 a full bridge (1e-6 of 10 V) and K3 the start of a buck converter (1e-3) against exact solutions, on the
engine tests' own mesh and steps (their gates, seen before); X1 an interrupted current is refused at its switch; X2 an
alternating diode warns once; R2 the refusals. D4 (a circuit without diodes and switches keeps every byte) was measured
once, when the change was made.
"""

from __future__ import annotations

import copy
import json

import numpy as np
import pytest
from galerkin import circuit_eddy_current as engine
from galerkin.magnetostatics import solve_magnetostatics
from scipy.linalg import expm
from scipy.optimize import brentq

from simcase import Document, run, solve_transient_eddy2d
from test_em_transient_eddy2d import refusal
from test_em_transient_eddy2d_circuit import LENGTH, f, sha, solenoid, solenoid_mesh

VOLTS, HERTZ, ON, OFF = 10.0, 50.0, 0.01, 1e7
OMEGA, PERIOD = 2 * np.pi * HERTZ, 1 / HERTZ
SINE = {"waveform": "sine", "amplitude": "10 V", "frequency": "50 Hz"}


def document(elements, time, winding=("e", "0"), turns=100) -> dict:
    d = solenoid(1, 1, 0, 4)
    f(d)["circuit"] = {"elements": elements}
    f(d)["windings"]["w"] = {"sides": {"winding": {"turn_count": turns, "direction": "+z"}}, "nodes": list(winding)}
    d["study"]["time"] = {"unit": "s", "values": [float(t) for t in time]}
    return d


def solve(doc, nx=64):
    """The document on the engine tests' mesh; returns (result, its document)."""
    read = Document.from_dict(copy.deepcopy(doc))
    before = list(read.diagnostics)
    r = solve_transient_eddy2d(read, (solenoid_mesh(nx), {"background": "air", "winding": "air"}))
    assert list(read.diagnostics) == before                                    # a run's findings are its result's
    return r, r.doc


def diode(positive, negative, threshold=None, on=ON) -> dict:
    out = {"element": "diode", "nodes": [positive, negative], "resistance": f"{on} Ohm", "blocking_resistance": "1e4 kOhm"}
    return out if threshold is None else {**out, "electric_potential": f"{threshold} V"}


def switch(positive, negative, instants, closed, on=ON) -> dict:
    return {"element": "switch", "nodes": [positive, negative], "resistance": f"{on} Ohm",
            "blocking_resistance": "1e4 kOhm", "time": {"unit": "s", "values": [float(t) for t in instants]},
            "closed": closed}


def resistor(positive, negative, ohm) -> dict:
    return {"element": "resistor", "nodes": [positive, negative], "resistance": f"{ohm} Ohm"}


def source(positive, negative, volts) -> dict:
    return {"element": "voltage_source", "nodes": [positive, negative], "electric_potential": volts}


def half_wave(steps=1200, threshold=0.7, periods=3) -> dict:
    return document({"source": source("a", "0", SINE), "d": diode("a", "b", threshold), "r": resistor("b", "e", 10)},
                    np.linspace(0.0, periods * PERIOD, periods * steps + 1))


BUCK = dict(volts=24.0, duty=0.4, period=1e-5, capacitance=1e-5, load=5.0, on=0.05)


def buck(steps=40, periods=10) -> dict:
    """The winding is the choke; the switch is closed for the first 0.4 of every period."""
    b, time = BUCK, np.arange(periods * steps + 1) * (BUCK["period"] / steps)
    edge = round(b["duty"] * steps)
    instants = [time[k * steps + s] for k in range(periods) for s in ((edge,) if k == 0 else (0, edge))]
    return document({"source": source("a", "0", "24 V"), "q": switch("a", "b", instants, True, b["on"]),
                     "d": diode("0", "b", on=b["on"]), "r": resistor("o", "0", 5),
                     "c": {"element": "capacitor", "nodes": ["o", "0"], "capacitance": "10 uF",
                           "electric_potential": "5 V"}}, time, winding=("b", "o"), turns=5)


def cut(freewheel, steps=220) -> dict:
    """10 V through a switch and 1 Ohm into the winding; the switch opens 20 steps before the end."""
    time = np.arange(steps + 1) * 1e-4
    elements = {"source": source("a", "0", "10 V"), "q": switch("a", "b", [time[steps - 20]], True),
                "r": resistor("b", "e", 1)}
    return document({**elements, **({"d": diode("0", "b")} if freewheel else {})}, time)


@pytest.fixture(scope="module")
def inductance():
    """Of 100 turns, from galerkin.magnetostatics."""
    field = solve_magnetostatics(solenoid_mesh(), relative_permeability=1.0, conductors={"w": ("winding", 100.0)},
                                 prescribed_magnetic_vector_potential={"left": 0.0})
    return 2 * LENGTH * field.magnetic_energy_per_depth


# ----------------------------------------------------------------------------- D3

def own_elements(case, time):
    e = engine
    if case == "half wave":
        return [e.VoltageSource("source", "a", "0", electric_potential=lambda t: 10.0 * np.sin(OMEGA * t)),
                e.Diode("d", "a", "b", resistance=ON, blocking_resistance=OFF, electric_potential=0.7),
                e.Resistor("r", "b", "e", resistance=10.0), e.FieldBranch("w", "e", "0")]
    if case == "buck":
        instants = [time[40 * k + s] for k in range(3) for s in ((16,) if k == 0 else (0, 16))]
        return [e.VoltageSource("source", "a", "0", electric_potential=24.0),
                e.Switch("q", "a", "b", resistance=0.05, blocking_resistance=OFF, time=instants, closed=True),
                e.Diode("d", "0", "b", resistance=0.05, blocking_resistance=OFF),
                e.Resistor("r", "o", "0", resistance=5.0),
                e.Capacitor("c", "o", "0", capacitance=1e-5, electric_potential=5.0), e.FieldBranch("w", "b", "o")]
    return [e.VoltageSource("source", "a", "0", electric_potential=10.0),
            e.Switch("q", "a", "b", resistance=ON, blocking_resistance=OFF, time=[time[40]], closed=True),
            e.Resistor("r", "b", "e", resistance=1.0), e.Diode("d", "0", "b", resistance=ON, blocking_resistance=OFF),
            e.FieldBranch("w", "e", "0")]


@pytest.mark.parametrize("case", ["half wave", "buck", "cut"])
def test_d3_the_document_is_the_engine_s_call(case, tmp_path):
    doc = {"half wave": lambda: half_wave(300, periods=1), "buck": lambda: buck(periods=3), "cut": lambda: cut(True, 60)}
    r, read = solve(doc[case]())
    time = np.asarray(read.si["study"]["time"], dtype=float)
    elements = own_elements(case, time)
    own = engine.solve_circuit_eddy_current(
        r.mesh, time=time, length=LENGTH, relative_permeability=1.0, circuit=engine.Circuit(elements),
        windings={"w": {"winding": 5.0 if case == "buck" else 100.0}}, prescribed_magnetic_vector_potential={"left": 0.0})
    names, got = [e.name for e in elements], r.arrays()
    for key, field in (("element_current", own.current), ("element_electric_potential", own.electric_potential),
                       ("element_electric_power", own.electric_power)):
        assert sha(got[key]) == sha(np.column_stack([field[n] for n in names])), key
    for key in ("magnetic_vector_potential", "magnetic_flux_density", "current_density", "joule_power",
                "magnetic_energy", "numerical_dissipation"):
        assert sha(got[key]) == sha(getattr(own, key)), key
    states = [n for n in names if n in own.conducting]
    assert np.array_equal(got["element_conducting"], np.column_stack([own.conducting[n] for n in states]))
    r.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["field_components"]["element_conducting"] == states
    assert {k: v.shape for k, v in got.items()} == {k: tuple(v) for k, v in summary["field_shapes"].items()}
    for n in states:
        assert summary["circuit"]["elements"][n]["state_change_count"] == own.state_change_count[n] > 0
    lost = summary["circuit"]["largest_numerical_dissipation"]
    assert abs(lost["value"]) == np.abs(own.numerical_dissipation).max()


# ----------------------------------------------------------------------------- K1 to K3

def codes(doc):
    return [d.code for d in doc.diagnostics if d.code in ("W-DIODE-CHATTER", "W-CIRCUIT-IMPULSE")]


@pytest.mark.parametrize("threshold", [0, 0.7])
def test_k1_half_wave_rectifier(threshold, inductance):
    r, read = solve(half_wave(threshold=threshold))
    total = 10.0 + ON
    z, phi, tau = np.hypot(total, OMEGA * inductance), np.arctan2(OMEGA * inductance, total), inductance / total
    start = np.arcsin(threshold / VOLTS)

    def current(angle):
        return (VOLTS / z * np.sin(angle - phi) - threshold / total
                - (VOLTS / z * np.sin(start - phi) - threshold / total) * np.exp(-(angle - start) / (OMEGA * tau)))
    end = brentq(current, np.pi - start + 1e-9, 2 * np.pi + start - 1e-12, xtol=1e-14)
    angle = np.mod(OMEGA * r.time, 2 * np.pi)
    exact = np.where((angle > start) & (angle < end), current(angle), 0.0)
    error = float(np.abs(r.current[:, 0] - exact).max() / exact.max())
    print("K1:", threshold, error)
    assert error <= 1e-4 and codes(read) == []


def test_k2_full_bridge():
    """The winding is idle: its other node is used by nothing else."""
    steps = 1000
    r, read = solve(document(
        {"source": source("a", "b", SINE), "d1": diode("a", "p", 0.7), "d2": diode("b", "p", 0.7),
         "d3": diode("0", "a", 0.7), "d4": diode("0", "b", 0.7), "r": resistor("p", "0", 10)},
        np.linspace(0.0, PERIOD, steps + 1), winding=("y", "0")), nx=8)
    exact = np.maximum(np.abs(VOLTS * np.sin(OMEGA * r.time)) - 1.4, 0.0) * 10.0 / (10.0 + 2 * ON)
    error = float(np.abs(r.solved.node_electric_potential["p"] - exact).max() / VOLTS)
    print("K2:", error)
    assert error <= 1e-6 and codes(read) == []


def test_k3_the_start_of_a_buck_converter(inductance):
    r, read = solve(buck())
    b, choke, edge = BUCK, inductance * (5 / 100) ** 2, 16
    matrix = np.array([[-b["on"] / choke, -1 / choke], [1 / b["capacitance"], -1 / (b["load"] * b["capacitance"])]])

    def affine(drive, time):
        m = expm(np.block([[matrix, np.array([[drive], [0.0]])], [np.zeros((1, 3))]]) * time)
        return lambda x: m[:2, :2] @ x + m[:2, 2]
    on, off = affine(b["volts"] / choke, b["duty"] * b["period"]), affine(0.0, (1 - b["duty"]) * b["period"])
    x, exact, at = np.array([0.0, 5.0]), [], []
    for k in range(10):
        x = on(x)
        exact.append(x)
        x = off(x)
        exact.append(x)
        at += [40 * k + edge, 40 * k + 40]
    exact = np.array(exact)
    assert exact[:, 0].min() > 0                                          # the diode carries the current all the time
    found = np.column_stack([r.current[at, 0], r.solved.electric_potential["c"][at]])
    error = np.abs(found - exact).max(axis=0) / np.abs(exact).max(axis=0)
    print("K3:", error, "smallest current", exact[:, 0].min())
    assert error.max() <= 1e-3 and codes(read) == []


# ----------------------------------------------------------------------------- X1, X2, R2

E = "physics.field.circuit.elements"


def test_x1_an_interrupted_current_is_refused_at_its_switch():
    from simcase.diagnostics import DocumentError
    with pytest.raises(DocumentError) as err:
        solve(cut(False), nx=8)
    assert (err.value.code, err.value.path) == ("E-INTERRUPTED-CURRENT", f"{E}.q")
    assert "freewheeling diode" in str(err.value)
    r, _ = solve(cut(True), nx=8)
    assert r.current[-1, 0] > 0 and codes(r.doc) == []


def test_x2_an_alternating_diode_warns_once():
    time = np.linspace(0.0, 1.0, 21)
    drive = {"waveform": "table", "time": {"unit": "s", "values": time.tolist()},
             "values": {"unit": "V", "values": [(-1.0) ** k for k in range(21)]}}
    doc = document({"v": source("a", "0", drive), "d": diode("a", "b"), "r": resistor("b", "0", 1)}, time,
                   winding=("y", "0"))
    r, read = solve(doc, nx=8)
    found = [(d.code, d.path) for d in read.diagnostics if d.code.startswith("W-")]
    assert found == [("W-DIODE-CHATTER", f"{E}.d")]
    assert [d["code"] for d in r.summary()["diagnostics"] if d["code"].startswith("W-")] == ["W-DIODE-CHATTER"]


def _set(entry, **values):
    return lambda d: f(d)["circuit"]["elements"][entry].update(values)


def _drop(entry, key):
    return lambda d: f(d)["circuit"]["elements"][entry].pop(key)


def _instants(*values):
    return _set("q", time={"unit": "ms", "values": list(values)})


REFUSALS = {
    "an instant between two steps": (_instants(4.05), "E-DOMAIN", "q.time"),
    "an instant after the last": (_instants(100), "E-DOMAIN", "q.time"),
    "instants that do not increase": (_instants(4, 4), "E-DOMAIN", "q.time"),
    "no instant": (_instants(), "E-VALUE-FORM", "q.time"),
    "a switch that conducts better open": (_set("q", blocking_resistance="0.001 Ohm"), "E-DOMAIN", "q.blocking_resistance"),
    "a diode of equal resistances": (_set("d", blocking_resistance="0.01 Ohm"), "E-DOMAIN", "d.blocking_resistance"),
    "a resistance of zero": (_set("d", resistance="0 Ohm"), "E-DOMAIN", "d.resistance"),
    "a negative threshold": (_set("d", electric_potential="-0.7 V"), "E-DOMAIN", "d.electric_potential"),
    "a waveform as a threshold": (_set("d", electric_potential=SINE), "E-VALUE-FORM", "d.electric_potential"),
    "a switch without instants": (_drop("q", "time"), "E-KEY-MISSING", "q.time"),
    "a diode without its blocking resistance": (_drop("d", "blocking_resistance"), "E-KEY-MISSING",
                                                "d.blocking_resistance"),
    "a diode with instants": (_set("d", time={"unit": "ms", "values": [4]}), "E-KEY-UNKNOWN", "d.time"),
    "a resistor that is closed": (_set("r", closed=True), "E-KEY-UNKNOWN", "r.closed"),
}


@pytest.mark.parametrize("case", REFUSALS)
def test_r2_refusals(case, monkeypatch):
    change, code, path = REFUSALS[case]
    d = cut(True, 60)
    change(d)
    monkeypatch.setattr("simcase.em_axisymmetric.mesh", lambda doc: pytest.fail("refused after meshing"))
    got = refusal(d)
    assert got[:2] == (code, f"{E}.{path}"), got


def test_a_run_from_its_own_mesh():
    r = run(Document.from_dict(cut(True, 60)), verbose=False)
    assert r.arrays()["element_conducting"][:, 0].tolist() == [1] * 41 + [0] * 20
