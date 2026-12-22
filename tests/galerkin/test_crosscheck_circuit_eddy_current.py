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


def _half_solenoid(case, second_turns=0.0, second_load=None):
    nx = case["cells_x"]
    x = np.linspace(0, case["core_m"] + case["gap_m"] + case["winding_m"], nx + 1)
    nodes = np.array([[a, b] for b in (0.0, case["height_m"]) for a in x])
    i = np.arange(nx)
    lower, upper = np.stack([i, i + 1, nx + 2 + i], axis=1), np.stack([i, nx + 2 + i, nx + 1 + i], axis=1)
    triangles = np.stack([lower, upper], axis=1).reshape(-1, 3)
    middle = nodes[triangles].mean(axis=1)[:, 0]
    regions = np.where(middle < case["core_m"], 0, np.where(middle < case["core_m"] + case["gap_m"], 1, 2))
    left = np.array([0, nx + 1])
    mesh = Mesh(nodes, triangles, {"left": left}, {"left": left[None, :]}, regions=regions,
                region_names=["core", "gap", "winding"])
    windings = {"w": {"winding": case["turns"]}}
    elements = [VoltageSource("v", "a", "0", electric_potential=case["source_V"]),
                Resistor("r", "a", "b", resistance=case["resistance_ohm"]), FieldBranch("w", "b", "c"),
                Capacitor("c", "c", "0", capacitance=case["capacitance_F"]), FieldBranch("core", "0", "0")]
    if second_turns:
        windings["w2"] = {"gap": second_turns}
        elements += [FieldBranch("w2", "e", "0"), Resistor("r3", "e", "0", resistance=second_load)]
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
    every = ref.inputs["stored_every"]
    second = (ref.inputs["second_winding_turns"], ref.inputs["second_load_ohm"])
    for name, extra in (("one_winding", ()), ("two_windings", second)):
        with clock("openphysics"):
            r = _half_solenoid(ref.inputs["common"], *extra)
        pairs[f"{name} current"] = (r.current["w"][::every], ref.arrays[f"{name}_current"], "A")
        pairs[f"{name} capacitor"] = (r.electric_potential["c"][::every], ref.arrays[f"{name}_capacitor_voltage"], "V")
    pairs["second current"] = (r.current["w2"][::every], ref.arrays["two_windings_second_current"], "A")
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
    # every 15th of the 300 output intervals is every 100th of the 2,000 steps
    k = np.rint(t/r.time[1]).astype(int)
    assert len(k) >= 18 and np.max(np.abs(t/r.time[1] - k)) < 1e-6
    pairs = {f"{side} current": (r.current[side[0]][k], ref.arrays[f"{side}_current"][late], "A")
             for side in ("primary", "secondary")}
    found = _compare(pairs, None, clock, ref, "ngspice",
                     "galerkin.circuit_eddy_current.solve_circuit_axisymmetric_eddy_current",
                     {"kind": "P1 triangles, BDF2, 2,000 steps"}, ["ngspice has no field: two coupled inductors"])
    record_property("e12", found)                  # report-only here: another discretization (the gate was judged once)
