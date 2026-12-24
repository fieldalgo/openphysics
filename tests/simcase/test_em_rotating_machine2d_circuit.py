# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.rotating_machine2d`` with a ``circuit``: criteria registered before the code (2026-12-23).

D6 every array equals the engine's, called here with its own meshes, magnet and elements (a generator on a load, a
six-pulse rectifier, two rotor bars joined by an end ring); P3 a source and a resistor against the winding's own
voltage drive, magnet and rotation included (1e-10 in current and torque); P4 the current of a generator on a
resistance against the closed-form phasor (5e-3 at N = 192, not blind: the engine's own test measured the like); P5 the
absorbed powers sum to zero (1e-10 of the largest); X3 an interrupted current and an alternating diode at their
elements; R3 the refusals, before meshing. D7 (documents without a circuit keep every byte) and D8 (the 2D circuit
documents too) were measured once, when the change was made.
"""

from __future__ import annotations

import copy
import json
import math

import numpy as np
import pytest

from galerkin import circuit_eddy_current as engine
from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
from galerkin.mesh import disk_mesh, layered_annulus_mesh
from simcase import Document, DocumentError, run
from test_em_rotating_machine2d import (BAND, SL_MU, WALLS, WINDING, c, entry, example, mm, own_meshes, scaled, sha,
                                        sl_remanence, static)

SPEED = 50 * math.pi
PHASES = "abc"
ORDER = (("a", 1), ("c", -1), ("b", 1), ("a", -1), ("c", 1), ("b", -1))
OFF = "1000 kOhm"
E = "physics.machine.circuit.elements"


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def source(positive, negative, volts) -> dict:
    return {"element": "voltage_source", "nodes": [positive, negative], "electric_potential": volts}


def resistor(positive, negative, ohm) -> dict:
    return {"element": "resistor", "nodes": [positive, negative], "resistance": ohm}


def diode(positive, negative, threshold=None) -> dict:
    return {"element": "diode", "nodes": [positive, negative], "resistance": "10 mOhm", "blocking_resistance": OFF,
            **({} if threshold is None else {"electric_potential": threshold})}


def turning(steps, n=96) -> dict:
    """One pitch per step at 50 pi rad/s."""
    return {"unit": "s", "values": (2 * math.pi / n / SPEED * np.arange(steps + 1)).tolist()}


def on_winding(elements, steps=48, nodes=("x", "0"), n=96) -> dict:
    """The slotless four-pole machine with a circuit on its winding, from the magnetostatic state."""
    d = scaled(example("machine_slotless_4pole"), n)
    d["study"]["time"] = turning(steps, n)
    p = entry(d)
    p["windings"]["a"]["nodes"] = list(nodes)
    p.update(circuit={"elements": elements}, initial_state="magnetostatic")
    return d


def generator() -> dict:
    return on_winding({"r": resistor("x", "y", "1 Ohm"),
                       "l": {"element": "inductor", "nodes": ["y", "0"], "inductance": "1 mH"}})


def rectifier() -> dict:
    """Three phases on twelve sides, in star on a diode bridge with a resistor and a capacitor."""
    bridge = {**{f"u{p}": diode(p, "p", "0.7 V") for p in PHASES}, **{f"d{p}": diode("q", p, "0.7 V") for p in PHASES}}
    d = on_winding({**bridge, "load": resistor("p", "q", "10 Ohm"),
                    "bank": {"element": "capacitor", "nodes": ["p", "q"], "capacitance": "200 uF"},
                    "bias": resistor("q", "0", "1 Ohm")})
    band = d["geometry"]["machine"]["stator"]["layers"][1]
    band["sectors"][0]["repeat"] = {"count": 11, "step": "30 deg"}
    band["remainder"] = "side11"                                     # the twelve sides fill the ring
    entry(d)["windings"] = {w: {"sides": {side: {"turn_count": int(abs(turns)), "direction": "+z" if turns > 0 else "-z"}
                                          for side, turns in sides.items()}, "nodes": [w, "n"]}
                            for w, sides in three_phase().items()}
    return d


def three_phase() -> dict:
    return {p: {f"side{k}": 10.0 * ORDER[k % 6][1] for k in range(12) if ORDER[k % 6][0] == p} for p in PHASES}


def cage() -> dict:
    """Two copper bars in the rotor, joined by an end ring, turning in the field of a winding with 100 A."""
    d = on_winding({"i": {"element": "current_source", "nodes": ["0", "x"], "current": "100 A"},
                    "ring": resistor("e", "h", "0.1 mOhm"),
                    "leakage": {"element": "inductor", "nodes": ["h", "g"], "inductance": "0.1 uH"}})
    d["materials"]["copper"] = {"electrical_conductivity": "5.8e7 S/m"}
    g, p = d["geometry"]["machine"], entry(d)
    g["rotor"]["layers"] = [
        {"name": "core", "outer_radius": 10, "radial_divisions": 5, "material": "air"},
        {"name": "ring", "outer_radius": 20, "radial_divisions": 5, "material": "air", "sectors": [
            {"name": "bar", "centre": "0 deg", "width": "60 deg", "material": "copper",
             "repeat": {"count": 2, "step": "180 deg"}}]},
        {"name": "rotor_gap", "outer_radius": 23, "radial_divisions": 3, "material": "air"}]
    g["stator"]["inner_radius"] = 23
    g["stator"]["layers"][0]["radial_divisions"] = 3
    del p["permanent_magnets"], p["initial_state"]
    p["torque_band"] = ["20 mm", "26 mm"]
    p["conductors"] = {"bar0": {"nodes": ["e", "0"]}, "bar1": {"nodes": ["g", "0"]}}
    return d


def findings(r) -> list:
    return [(d.code, d.path) for d in r.doc.diagnostics if d.code in ("W-DIODE-CHATTER", "W-CIRCUIT-IMPULSE")]


# ----------------------------------------------------------------------------- D6, P5

def direct(case, doc):
    """The engine called with meshes, magnet and elements built here, from the same numbers."""
    e = engine
    t = np.asarray(doc["study"]["time"]["values"])
    kw = dict(relative_permeability=SL_MU, windings=WINDING, permanent_magnet={"magnet": (sl_remanence, 1.05)},
              integration_annulus_radii=BAND, initial_state="magnetostatic")
    if case == "generator":
        meshes = own_meshes("m1", 96)
        elements = [e.Resistor("r", "x", "y", resistance=1.0), e.Inductor("l", "y", "0", inductance=1e-3),
                    e.FieldBranch("a", "x", "0")]
    elif case == "rectifier":
        rotor, _ = own_meshes("m1", 96)
        base = layered_annulus_mesh(mm(25), [mm(26), mm(30), mm(40)], [2, 4, 5], 96, ["stator_gap", "band", "yoke"], diagonals="alternating")

        def side(old, r, th):
            return next((f"side{k}" for k in range(12) if c._sector(th, math.radians(30 * k), math.radians(30))),
                        old) if old == "band" else old
        meshes = rotor, c.regioned(base, side)
        kw.update(windings=three_phase(), relative_permeability={
            **{k: v for k, v in SL_MU.items() if k != "band"}, **{f"side{k}": 1.0 for k in range(12)}})
        values = dict(resistance=0.01, blocking_resistance=1e6, electric_potential=0.7)
        elements = [*(e.Diode(f"u{p}", p, "p", **values) for p in PHASES),
                    *(e.Diode(f"d{p}", "q", p, **values) for p in PHASES),
                    e.Resistor("load", "p", "q", resistance=10.0), e.Capacitor("bank", "p", "q", capacitance=2e-4),
                    e.Resistor("bias", "q", "0", resistance=1.0), *(e.FieldBranch(p, p, "n") for p in PHASES)]
    else:
        rotor = disk_mesh([mm(10), mm(20), mm(23)], [5, 5, 3], 96, ["core", "ring", "rotor_gap"], diagonals="alternating")
        base = layered_annulus_mesh(mm(23), [mm(26), mm(30), mm(40)], [3, 4, 5], 96, ["stator_gap", "band", "yoke"], diagonals="alternating")

        def bar(old, r, th):
            return next((f"bar{k}" for k in range(2) if c._sector(th, math.radians(180 * k), math.radians(60))),
                        old) if old == "ring" else old

        def side(old, r, th):
            return next((f"side{k}" for k in range(4) if c._sector(th, math.radians(90 * k), math.radians(30))),
                        old) if old == "band" else old
        meshes = c.regioned(rotor, bar), c.regioned(base, side)
        mu = {k: v for k, v in SL_MU.items() if k not in ("rotor_iron", "magnet")}
        kw.update(relative_permeability={**mu, "core": 1.0, "ring": 1.0, "bar0": 1.0, "bar1": 1.0},
                  permanent_magnet=None, electrical_conductivity={"bar0": 5.8e7, "bar1": 5.8e7},
                  integration_annulus_radii=(mm(20), mm(26)), initial_state="rest")
        elements = [e.CurrentSource("i", "0", "x", current=100.0), e.Resistor("ring", "e", "h", resistance=1e-4),
                    e.Inductor("leakage", "h", "g", inductance=1e-7), e.FieldBranch("a", "x", "0"),
                    e.FieldBranch("bar0", "e", "0"), e.FieldBranch("bar1", "g", "0")]
    pitch = 2 * np.pi / 96
    return solve_circuit_rotating_machine(
        *meshes, time=t, rotor_angle=np.rint(SPEED * (t - t[0]) / pitch) * pitch, length=0.05,
        circuit=e.Circuit(elements), prescribed_magnetic_vector_potential=WALLS, **kw), [x.name for x in elements]


@pytest.mark.parametrize("case", ["generator", "rectifier", "cage"])
def test_d6_the_document_is_the_engine_s_call(case, tmp_path):
    doc = {"generator": generator, "rectifier": rectifier, "cage": cage}[case]()
    r = solve(doc)
    own, names = direct(case, doc)
    got = r.arrays()
    windings = list(own.flux_linkage)
    assert windings == (list(PHASES) if case == "rectifier" else ["a"])
    expected = {k: getattr(own, k) for k in ("time", "rotor_angle", "torque", "joule_power", "magnetic_energy",
                                             "numerical_dissipation")}
    expected["magnetic_vector_potential"] = np.hstack([own.rotor_magnetic_vector_potential,
                                                       own.stator_magnetic_vector_potential])
    expected["magnetic_flux_density"] = np.concatenate([own.rotor_magnetic_flux_density,
                                                        own.stator_magnetic_flux_density], axis=1)
    for key, field, columns in (("current", own.current, windings),
                                ("electric_potential", own.electric_potential, windings),
                                ("flux_linkage", own.flux_linkage, windings),
                                ("element_current", own.current, names),
                                ("element_electric_potential", own.electric_potential, names),
                                ("element_electric_power", own.electric_power, names),
                                ("node_electric_potential", own.node_electric_potential, own.node_electric_potential),
                                ("stored_energy", own.stored_energy, own.stored_energy)):
        expected[key] = np.column_stack([field[n] for n in columns])
    if case == "rectifier":
        expected["element_conducting"] = np.column_stack([own.conducting[n] for n in names[:6]]).astype(np.int64)
        assert expected["element_conducting"].any() and not expected["element_conducting"].all()
    assert [k for k, v in expected.items() if sha(v) != sha(got[k])] == []
    assert set(got) == set(r.field_specs()) and not {"induced_voltage", "coupling_work"} & set(got)
    # the empty capacitor takes most of its voltage in the first step; so does the winding on 100 A from rest
    jump = {"rectifier": [f"{E}.bank"], "cage": ["physics.machine.windings.a"]}.get(case, [])
    assert findings(r) == [("W-CIRCUIT-IMPULSE", path) for path in jump]
    r.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["field_layout"] == "em-rotating-machine2d-circuit-p1-rotor-stator-v1"
    assert list(summary["circuit"]["elements"]) == names
    power = got["element_electric_power"][1:]
    error = float(np.abs(power.sum(axis=1)).max() / np.abs(power).max())
    print("P5:", case, error)
    assert error <= 1e-10


# ----------------------------------------------------------------------------- P3, P4

@pytest.mark.parametrize("start, phase", [("rest", "30 deg"), ("magnetostatic", "0 deg")])
def test_p3_a_source_and_a_resistor_are_the_winding_s_voltage_drive(start, phase):
    """From one start: with a circuit the magnetostatic state has no currents, with a drive it has V(t0)/R."""
    wave = {"waveform": "sine", "amplitude": "2 V", "frequency": "50 Hz", "phase": phase}
    b = on_winding({"v": source("s", "0", wave), "r": resistor("s", "x", "0.1 Ohm")})
    entry(b)["initial_state"] = start
    a = copy.deepcopy(b)
    del entry(a)["circuit"], entry(a)["windings"]["a"]["nodes"]
    entry(a)["windings"]["a"].update(electric_potential=wave, resistance="0.1 Ohm")
    a, b = solve(a).arrays(), solve(b).arrays()
    errors = {k: float(np.abs(a[k] - b[k]).max() / np.abs(a[k]).max()) for k in ("current", "torque")}
    errors["induced voltage"] = float(np.abs(a["induced_voltage"][1:] - b["electric_potential"][1:]).max()
                                      / np.abs(a["induced_voltage"]).max())
    print("P3:", start, errors)
    assert max(errors.values()) <= 1e-10


def test_p4_the_current_of_a_generator_on_a_resistance():
    r = solve(on_winding({"r": resistor("x", "0", "1 Ohm")}, steps=192, n=192))

    def linkage(**state):
        return c.flux_linkage(c.sl_field(n_max=401, **state), c.SL_SIDES, 26e-3, 30e-3)
    quarter = linkage(rotor_angle=np.pi / 4)
    psi, own = np.hypot(linkage(), quarter), linkage(rotor_angle=np.pi / 4, current=1.0) - quarter
    omega = 2 * SPEED
    exact = omega * psi / abs(1.0 + 1j * omega * own)
    last = r.arrays()["current"][-96:, 0]
    error = float(abs(2 * abs(np.mean(last * np.exp(-2j * np.pi * np.arange(96) / 96))) / exact - 1))
    print("P4:", error, "of", exact, "A")
    assert error <= 5e-3


# ----------------------------------------------------------------------------- X3, R3

def test_x3_an_interrupted_current_and_an_alternating_diode():
    t = turning(20)
    cut = on_winding({"q": {"element": "switch", "nodes": ["x", "y"], "resistance": "10 mOhm",
                            "blocking_resistance": OFF, "closed": True,
                            "time": {"unit": "s", "values": [t["values"][14]]}}, "r": resistor("y", "0", "0.1 Ohm")}, 20)
    with pytest.raises(DocumentError) as err:
        solve(cut)
    assert (err.value.code, err.value.path) == ("E-INTERRUPTED-CURRENT", f"{E}.q")
    drive = {"waveform": "table", "time": t, "values": {"unit": "V", "values": [(-1.0) ** k for k in range(21)]}}
    r = solve(on_winding({"v": source("a", "0", drive), "d": diode("a", "b"), "r": resistor("b", "0", "1 Ohm")}, 20,
                         ("open", "0")))
    assert findings(r) == [("W-DIODE-CHATTER", f"{E}.d")]


F = "physics.machine"


def _winding(**values):
    return lambda d: entry(d)["windings"]["a"].update(values)


def _elements(**values):
    return lambda d: entry(d)["circuit"]["elements"].update(values)


def _static(d):
    circuit = entry(d)["circuit"]
    changed = static(d, [0.0])
    entry(changed)["windings"]["a"].pop("nodes")
    d.clear()
    d.update(changed)
    entry(d)["circuit"] = circuit


REFUSALS = {
    "a static sweep": (generator, _static, "E-CONTRACT", f"{F}.circuit"),
    "a winding with its own drive": (generator, _winding(current="1 A"), "E-CONTRACT", f"{F}.windings.a.current"),
    "a winding with its own resistance": (generator, _winding(resistance="1 Ohm"), "E-CONTRACT",
                                          f"{F}.windings.a.resistance"),
    "a winding without nodes": (generator, lambda d: entry(d)["windings"]["a"].pop("nodes"), "E-KEY-MISSING",
                                f"{F}.windings.a.nodes"),
    "nodes without a circuit": (generator, lambda d: entry(d).pop("circuit"), "E-CONTRACT", f"{F}.windings.a.nodes"),
    "a conductor's nodes without a circuit": (cage, lambda d: (entry(d).pop("circuit"),
                                                               entry(d)["windings"]["a"].pop("nodes")),
                                              "E-CONTRACT", f"{F}.conductors.bar0.nodes"),
    "a conductor with its own field": (cage, lambda d: entry(d)["conductors"]["bar0"].update(electric_field="1 V/m"),
                                       "E-CONTRACT", f"{F}.conductors.bar0.electric_field"),
    "a name used twice": (generator, _elements(a=resistor("x", "y", "1 Ohm")), "E-CONTRACT", f"{E}.a"),
    "an instant between two steps": (generator, _elements(q={
        "element": "switch", "nodes": ["x", "y"], "resistance": "1 mOhm", "blocking_resistance": OFF,
        "time": {"unit": "s", "values": [6e-4]}}), "E-DOMAIN", f"{E}.q.time"),
}


@pytest.mark.parametrize("case", REFUSALS)
def test_r3_refusals(case, monkeypatch):
    base, change, code, path = REFUSALS[case]
    d = base()
    change(d)
    monkeypatch.setattr("simcase.em_rotating_machine2d.machine_meshes", lambda doc: pytest.fail("refused after meshing"))
    with pytest.raises(DocumentError) as err:
        solve(d)
    e = err.value
    errors = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    got = (errors[0].code, errors[0].path) if len(errors) == 1 else (e.code, e.path)
    assert got == (code, path), str(e)


def test_the_document_summary_names_the_circuit():
    assert "circuit r (resistor), l (inductor)" in Document.from_dict(generator()).summary()
