# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.circuit_eddy_current3d against stored GetDP values (registered criterion V9): the same mesh and the same
backward-Euler steps, so the two must agree to roundoff (gate 1e-8 of the largest current)."""
from pathlib import Path

import circuit_eddy3d_cases as d3
import transient_eddy_current3d_cases as t3
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference
from reference_loader import load_reference

VALUES = Path(__file__).parent/"reference_values"


def test_v9_getdp_on_the_same_mesh(record_property):
    ref = load_reference(VALUES/"getdp"/"circuit_wire_3d.json")
    case, clock = ref.inputs, Stopwatch()
    _, _, length = d3.wire(5)                    # the record's mesh; its hash is not asserted, other platforms round it
    resistance, capacitance = d3.wire_values(length)
    assert abs(resistance/case["resistance_ohm"] - 1) < 1e-14 and abs(capacitance/case["capacitance_F"] - 1) < 1e-14 \
        and abs(2*t3.wire_tau()/case["end_time_s"] - 1) < 1e-14
    with clock("openphysics"):
        r, _ = d3.wire_run(5, case["steps"], time_integration="backward_euler")
    found = relative_difference(r.current["w"], ref.arrays["wire_current"])
    emit(make_record(case=ref.record["case"], physics=ref.record["physics"],
                     api="galerkin.circuit_eddy_current3d.solve_circuit_eddy_current_3d",
                     discretization={"kind": "lowest-order Nedelec tetrahedra, backward Euler"}, tool="getdp",
                     tool_discretization=ref.record["references"][0]["discretization"], matched=ref.record["matched"],
                     not_matched=ref.record["not_matched"],
                     observables=[observable("wire current", "A", "max |difference| / max |reference| over the run",
                                             found, 1e-8)],
                     analytical_acceptance="test_circuit_eddy_current3d.py", stopwatch=clock, stored=ref))
    record_property("v9", found)
    assert found <= 1e-8, found
