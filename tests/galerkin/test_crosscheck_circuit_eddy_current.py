# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.circuit_eddy_current against stored GetDP and ngspice values (registered criteria E11 and E12).

E11: GetDP on the same mesh with the same backward-Euler steps, so the two must agree to roundoff (gate 1e-9 of the
largest value). E12: ngspice on the two-winding equivalent circuit of the coils, from 0.1 tau_p on; a comparison of two
discretizations, so it is reported here and its gate (5e-5) was judged once, in the validation table.
"""
from pathlib import Path

import numpy as np

import circuit_eddy_cases as c
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference
from galerkin.circuit_eddy_current import (Capacitor, Circuit, FieldBranch, Resistor, VoltageSource,
                                           solve_circuit_eddy_current)
from galerkin.mesh import Mesh
from reference_loader import load_reference

VALUES = Path(__file__).parent/"reference_values"
MATCHED = ["geometry, materials, circuit values and the source step"]


def _half_solenoid(case):
    nodes, triangles = np.array(case["nodes_m"]), np.array(case["triangles"])
    left = np.flatnonzero(nodes[:, 0] == 0.0)
    mesh = Mesh(nodes, triangles, {"left": left}, {"left": left[None, :]}, regions=np.array(case["region"]),
                region_names=["core", "gap", "winding"])
    windings = {"w": {"winding": case["turns"]}}
    elements = [VoltageSource("v", "a", "0", electric_potential=case["source_V"]),
                Resistor("r", "a", "b", resistance=case["resistance_ohm"]), FieldBranch("w", "b", "c"),
                Capacitor("c", "c", "0", capacitance=case["capacitance_F"]), FieldBranch("core", "0", "0")]
    if case["second_winding_turns"]:
        windings["w2"] = {"gap": case["second_winding_turns"]}
        elements += [FieldBranch("w2", "e", "0"), Resistor("r3", "e", "0", resistance=case["second_load_ohm"])]
    return solve_circuit_eddy_current(
        mesh, time=np.linspace(0.0, case["end_time_s"], case["steps"] + 1), length=case["length_m"], windings=windings,
        conductors={"core": "core"}, electrical_conductivity=case["conductivity_S_m"], circuit=Circuit(elements),
        prescribed_magnetic_vector_potential={"left": 0.0}, time_integration="backward_euler")


def _compare(pairs, gate, clock, ref, tool, api, discretization, not_matched):
    found = {name: relative_difference(ours, theirs) for name, (ours, theirs, _) in pairs.items()}
    rows = [observable(name, pairs[name][2], "max |difference| / max |reference| over the run", value, gate)
            for name, value in found.items()]
    emit(make_record(case=ref.record["case"], physics=ref.record["physics"], api=api, discretization=discretization,
                     tool=tool, tool_discretization=ref.record["references"][0]["discretization"], matched=MATCHED,
                     not_matched=not_matched, observables=rows, analytical_acceptance="test_circuit_eddy_current.py",
                     stopwatch=clock, stored=ref))
    return found


def test_e11_getdp_on_the_same_mesh(record_property):
    ref = load_reference(VALUES/"getdp"/"circuit_half_solenoid.json")
    clock, pairs = Stopwatch(), {}
    for name in ("one_winding", "two_windings"):
        with clock("openphysics"):
            r = _half_solenoid(ref.inputs[name])
        pairs[f"{name} current"] = (r.current["w"], ref.arrays[f"{name}_current"], "A")
        pairs[f"{name} capacitor"] = (r.electric_potential["c"], ref.arrays[f"{name}_capacitor_voltage"], "V")
    pairs["second current"] = (r.current["w2"], ref.arrays["two_windings_second_current"], "A")
    found = _compare(pairs, 1e-9, clock, ref, "getdp", "galerkin.circuit_eddy_current.solve_circuit_eddy_current",
                     {"kind": "P1 triangles, backward Euler"}, ["linear solver", "circuit equations"])
    record_property("e11", found)
    assert max(found.values()) <= 1e-9, found


def test_e12_ngspice_on_the_equivalent_circuit(record_property):
    ref = load_reference(VALUES/"ngspice"/"circuit_transformer.json")
    setup = c.transformer_setup()
    assert np.max(np.abs(setup[3]/np.array(ref.inputs["inductance_H"]) - 1)) <= 1e-12
    clock = Stopwatch()
    with clock("openphysics"):
        tau, r = c.transformer("r", 2000, setup)
    late = ref.arrays["time"] >= 0.1*tau
    t = ref.arrays["time"][late]
    # the 300 output intervals and the 2,000 steps meet at every third output; compare there
    k = np.rint(t/r.time[1])
    same = np.abs(t/r.time[1] - k) < 1e-6
    k = k[same].astype(int)
    assert len(k) >= 90
    pairs = {f"{side} current": (r.current[side[0]][k], ref.arrays[f"{side}_current"][late][same], "A")
             for side in ("primary", "secondary")}
    found = _compare(pairs, None, clock, ref, "ngspice",
                     "galerkin.circuit_eddy_current.solve_circuit_axisymmetric_eddy_current",
                     {"kind": "P1 triangles, BDF2, 2,000 steps"}, ["ngspice has no field: two coupled inductors"])
    record_property("e12", found)                  # report-only here: another discretization (the gate was judged once)
