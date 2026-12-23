# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_eddy3d`` with a ``circuit``: criteria registered before the code (2026-12-23).

D5 every array equals the engine's, called here with its own elements, walls, terminals and winding field (a discharge
into a coil, a wire and a coil in series, a cut with a freewheeling diode); P1 the RL step (1e-4 of V/R); P2 a source
and a resistor against the coil's own voltage drive (1e-10); P5 the absorbed powers sum to zero (1e-10 of the
largest); X3 an interrupted current and an alternating diode at their elements; R3 the refusals, before meshing. D7
(documents without a circuit keep every byte) was measured once, when the change was made. The geometry is that of
test_em_transient_eddy3d.py.
"""

from __future__ import annotations

import copy
import json
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import circuit_eddy_current as engine
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D
from simcase import Document, DocumentError, run
from test_em_transient_eddy3d import A, COAX, FREQUENCY, ROD, SIGMA, _load, _sha, rl_inductance, rod_of, times, winding

COIL = {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.5 mm", "outer_radius": "2 mm",
        "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1}
OFF = "1e4 kOhm"


def entry(doc):
    return next(iter(doc["physics"].values()))


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def source(positive, negative, volts) -> dict:
    return {"element": "voltage_source", "nodes": [positive, negative], "electric_potential": volts}


def resistor(positive, negative, ohm) -> dict:
    return {"element": "resistor", "nodes": [positive, negative], "resistance": ohm}


def on_coil(elements, time, nodes=("b", "0"), copper=True) -> dict:
    """The rod in the solenoid, or the solenoid alone, with a circuit."""
    d = _load(ROD)
    if not copper:
        d["materials"]["copper"] = {}
    entry(d)["coils"]["solenoid"] = {**COIL, "nodes": list(nodes)}
    entry(d)["circuit"] = {"elements": elements}
    d["study"]["time"] = time
    return d


def discharge() -> dict:
    return on_coil({"bank": {"element": "capacitor", "nodes": ["a", "0"], "capacitance": "100 uF",
                             "electric_potential": "10 V"}, "wire": resistor("a", "b", "1 mOhm")}, times(60, 1e-7))


def in_series() -> dict:
    """The rod as a wire between two flux walls, and the solenoid around it, on one sine source."""
    d = _load(COAX)
    p = entry(d)
    del p["conductors"]["inner"]["current"]
    p["conductors"]["inner"]["nodes"] = ["b", "c"]
    p["coils"] = {"solenoid": {**COIL, "nodes": ["c", "0"]}}
    p["circuit"] = {"elements": {
        "v": source("a", "0", {"waveform": "sine", "amplitude": "10 mV", "frequency": f"{FREQUENCY!r} Hz"}),
        "r": resistor("a", "b", "1 mOhm")}}
    d["study"]["time"] = times(40, 1 / FREQUENCY / 40)
    return d


def cut(freewheel=True, steps=40) -> dict:
    """A volt through a switch and 1 mOhm into the solenoid in air; the switch opens half way."""
    step = 2e-6
    elements = {"v": source("a", "0", "1 V"),
                "q": {"element": "switch", "nodes": ["a", "b"], "resistance": "0.1 mOhm", "blocking_resistance": OFF,
                      "closed": True, "time": {"unit": "s", "values": [steps // 2 * step]}},
                "r": resistor("b", "e", "1 mOhm")}
    if freewheel:
        elements["d"] = {"element": "diode", "nodes": ["0", "b"], "resistance": "0.1 mOhm", "blocking_resistance": OFF}
    return on_coil(elements, times(steps, step), ("e", "0"), copper=False)


def findings(r) -> list:
    return [(d.code, d.path) for d in r.doc.diagnostics if d.code in ("W-DIODE-CHATTER", "W-CIRCUIT-IMPULSE",
                                                                      "W-CURRENT-STEP")]


# ----------------------------------------------------------------------------- D5

def direct(case, doc):
    """The engine called with this test's own elements, walls, terminals and winding field, on the document's mesh."""
    from simcase import build_thermal3d_mesh
    built = build_thermal3d_mesh(doc)
    mesh = getattr(built, "mesh", built)
    e, extra = engine, {}
    coil = {"solenoid": StrandedCoil(curl_current_density(mesh, winding()), 0.0)}
    sigma = np.where(rod_of(mesh), SIGMA, 0.0)
    t = np.asarray(doc["study"]["time"]["values"], dtype=float)
    if case == "discharge":
        elements = [e.Capacitor("bank", "a", "0", capacitance=1e-4, electric_potential=10.0),
                    e.Resistor("wire", "a", "b", resistance=1e-3), e.FieldBranch("solenoid", "b", "0")]
    elif case == "in series":
        nodes = np.asarray(mesh.nodes)
        faces = {k: np.asarray(v) for k, v in mesh.tagged_faces.items()}
        mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                      tagged_faces={"z0": faces["z0"], "z1": faces["z1"], "shell.side": faces["void"]})

        def on_rod(f):
            return f[np.all(np.hypot(nodes[f][:, :, 0], nodes[f][:, :, 1]) <= A * (1 + 1e-9), axis=1)
                     & np.all(np.isin(f, np.asarray(mesh.tets)[rod_of(mesh)]), axis=1)]
        extra = {"flux_walls": ["z0", "z1", "shell.side"],
                 "conductors": {"inner": Conductor("rod", (on_rod(faces["z0"]), on_rod(faces["z1"])))}}
        elements = [e.VoltageSource("v", "a", "0", electric_potential=lambda s: 0.01 * math.sin(
                        2.0 * math.pi * FREQUENCY * s + 0.0)),
                    e.Resistor("r", "a", "b", resistance=1e-3), e.FieldBranch("inner", "b", "c"),
                    e.FieldBranch("solenoid", "c", "0")]
    else:
        sigma = np.zeros(mesh.num_tets)
        elements = [e.VoltageSource("v", "a", "0", electric_potential=1.0),
                    e.Switch("q", "a", "b", resistance=1e-4, blocking_resistance=1e7, time=[t[20]], closed=True),
                    e.Resistor("r", "b", "e", resistance=1e-3),
                    e.Diode("d", "0", "b", resistance=1e-4, blocking_resistance=1e7),
                    e.FieldBranch("solenoid", "e", "0")]
    return solve_circuit_eddy_current_3d(mesh, time=t, circuit=e.Circuit(elements), coils=coil,
                                         electrical_conductivity=sigma, relative_permeability=np.ones(mesh.num_tets),
                                         **extra), [x.name for x in elements]


@pytest.mark.parametrize("case", ["discharge", "in series", "cut"])
def test_d5_the_document_is_the_engine_s_call(case, tmp_path):
    doc = {"discharge": discharge, "in series": in_series, "cut": cut}[case]()
    r = solve(doc)
    own, names = direct(case, doc)
    got = r.arrays()
    ports = [n for n in ("inner", "solenoid") if n in names]
    expected = {k: getattr(own, k) for k in ("time", "magnetic_flux_density", "joule_power", "magnetic_energy",
                                             "numerical_dissipation")}
    for key, field, columns in (("current", own.current, ports), ("electric_potential", own.electric_potential, ports),
                                ("element_current", own.current, names),
                                ("element_electric_potential", own.electric_potential, names),
                                ("element_electric_power", own.electric_power, names),
                                ("node_electric_potential", own.node_electric_potential, own.node_electric_potential),
                                ("flux_linkage", own.flux_linkage, own.flux_linkage)):
        expected[key] = np.column_stack([field[n] for n in columns])
    if case == "cut":
        expected["element_conducting"] = np.column_stack([own.conducting[n] for n in ("q", "d")]).astype(np.int64)
    assert [k for k, v in expected.items() if _sha(v) != _sha(got[k])] == []
    assert _sha(own.electric_field) == _sha(r.solved.electric_field)                       # of the current density
    assert findings(r) == []
    r.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["field_layout"] == "em-transient-eddy3d-circuit-p1-tet-v1"
    assert list(summary["circuit"]["elements"]) == names
    assert {k: v.shape for k, v in got.items()} == {k: tuple(v) for k, v in summary["field_shapes"].items()}
    power = got["element_electric_power"][1:]
    error = float(np.abs(power.sum(axis=1)).max() / np.abs(power).max())
    print("P5:", case, error)
    assert error <= 1e-10


# ----------------------------------------------------------------------------- P1, P2

def test_p1_the_rl_step():
    ohm, inductance = 1e-3, rl_inductance()
    tau = inductance / ohm
    r = solve(on_coil({"v": source("a", "0", "1 V"), "r": resistor("a", "b", "1 mOhm")}, times(1000, tau / 200),
                      copper=False))
    errors = [float(abs(r.current[k, 0] * ohm - (1 - math.exp(-r.time[k] / tau)))) for k in (200, 400, 1000)]
    print("P1:", errors)
    assert max(errors) <= 1e-4


def test_p2_a_source_and_a_resistor_are_the_coil_s_voltage_drive():
    old = _load(ROD)
    entry(old)["coils"]["solenoid"] = {**COIL, "voltage": "1 V", "resistance": "1 mOhm"}
    old["study"]["time"] = times(60, 1e-6)
    a = solve(old)
    b = solve(on_coil({"v": source("a", "0", "1 V"), "r": resistor("a", "b", "1 mOhm")}, times(60, 1e-6)))
    error = float(np.abs(a.current - b.current).max() / np.abs(a.current).max())
    print("P2:", error)
    assert error <= 1e-10


# ----------------------------------------------------------------------------- X3, R3

E = "physics.field.circuit.elements"


def test_x3_an_interrupted_current_and_an_alternating_diode():
    with pytest.raises(DocumentError) as err:
        solve(cut(freewheel=False))
    assert (err.value.code, err.value.path) == ("E-INTERRUPTED-CURRENT", f"{E}.q")
    t = times(20, 1e-6)
    drive = {"waveform": "table", "time": t, "values": {"unit": "V", "values": [(-1.0) ** k for k in range(21)]}}
    r = solve(on_coil({"v": source("a", "0", drive), "d": {
        "element": "diode", "nodes": ["a", "b"], "resistance": "10 mOhm", "blocking_resistance": OFF},
        "r": resistor("b", "0", "1 Ohm")}, t, ("open", "0")))
    assert findings(r) == [("W-DIODE-CHATTER", f"{E}.d")]


F = "physics.field"
BH = {"type": "frohlich", "initial_relative_permeability": 1000, "saturation_flux_density": "1.5 T"}


def _coil(**values):
    return lambda d: entry(d)["coils"]["solenoid"].update(values)


REFUSALS = {
    "a bh_model": (lambda d: d["materials"]["copper"].update(bh_model=BH), "E-CONTRACT", "materials.copper.bh_model"),
    "backward_euler_steps": (lambda d: entry(d).update(backward_euler_steps=2), "E-CONTRACT",
                             f"{F}.backward_euler_steps"),
    "a coil with its own drive": (_coil(current="1 A"), "E-CONTRACT", f"{F}.coils.solenoid.current"),
    "a coil with its own resistance": (_coil(resistance="1 Ohm"), "E-CONTRACT", f"{F}.coils.solenoid.resistance"),
    "a coil without nodes": (lambda d: entry(d)["coils"]["solenoid"].pop("nodes"), "E-KEY-MISSING",
                             f"{F}.coils.solenoid.nodes"),
    "nodes without a circuit": (lambda d: entry(d).pop("circuit"), "E-CONTRACT", f"{F}.coils.solenoid.nodes"),
    "a name used twice": (lambda d: entry(d)["circuit"]["elements"].update(solenoid=resistor("a", "b", "1 Ohm")),
                          "E-CONTRACT", f"{E}.solenoid"),
    "an instant between two steps": (lambda d: entry(d)["circuit"]["elements"].update(q={
        "element": "switch", "nodes": ["a", "b"], "resistance": "1 mOhm", "blocking_resistance": OFF,
        "time": {"unit": "s", "values": [1.5e-7]}}), "E-DOMAIN", f"{E}.q.time"),
}


@pytest.mark.parametrize("case", REFUSALS)
def test_r3_refusals(case, monkeypatch):
    change, code, path = REFUSALS[case]
    d = discharge()
    change(d)
    monkeypatch.setattr("simcase.thermal3d.build", lambda doc: pytest.fail("refused after meshing"))
    with pytest.raises(DocumentError) as err:
        solve(d)
    e = err.value
    errors = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    got = (errors[0].code, errors[0].path) if len(errors) == 1 else (e.code, e.path)
    assert got == (code, path), str(e)


def test_the_document_summary_names_the_circuit():
    text = Document.from_dict(discharge()).summary()
    assert "circuit bank (capacitor), wire (resistor)" in text and "nodes b to 0" in text
