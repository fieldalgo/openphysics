# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.reduced_heat3d's error bound against stored pyMOR values (same operators, same basis).

The record holds pyMOR's coercive reduced-basis bound (residual dual norm over sqrt(min-theta), relative to
the reduced energy norm) at 64 test parameters and fixed basis sizes, computed blind from handed operators,
reference parameter, test parameters and basis. Here the basis and test parameters are rebuilt with
product code and checked first against the recorded SHA-256 (<f8 bytes): R1 and R3 by the public build
(defaults), R2 by reduced_heat3d_cases.greedy_steps (outside the public API, whose build is refused at
max_basis 60). Thresholds per level, fixed before the comparison from the engine's rounding floors
(node renumbering, tetrahedron reversal, Riesz column order): relative difference <= max(1e-8, 10 x floor).
R1 at N = 2 is rounding only (the basis is exact for the slab) and is checked absolutely instead: both
bounds <= 1e-10.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
import reduced_heat3d_cases as cases
import test_reduced_heat3d as heat
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "pymor"
FLOORS = {"R1": {1: 2.871e-12},
          "R2": {1: 1.776e-15, 2: 2.665e-15, 4: 9.326e-15, 8: 2.032e-14, 16: 4.374e-14},
          "R3": {1: 1.821e-14, 2: 1.976e-14, 4: 4.108e-14, 8: 3.436e-13, 16: 6.172e-12, 32: 1.300e-9}}
ABSOLUTE = {("R1", 2): 1e-10}


def _sha(array):
    return hashlib.sha256(np.ascontiguousarray(array, "<f8").tobytes()).hexdigest()


def _rebuild(case):
    if case == "R1":
        model = heat.slab_model(heat.slab())
        return model._affine, model.basis, model.reference_parameter, heat.sample_set(model.parameter_bounds)
    if case == "R3":
        model = heat.r3_build(heat.halves())
        return model._affine, model.basis, model.reference_parameter, heat.sample_set(model.parameter_bounds)
    mesh = cases.checkerboard()
    affine, basis, mu_bar = cases.greedy_steps(
        mesh, 16, parameter_range=cases.R2_RANGE, prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
        heat_source_density=cases.R2_SOURCE, ambient_temperature={"z1": 290.0})
    bounds = np.array([cases.R2_RANGE["thermal_conductivity"][n] for n in cases.R2_NAMES]
                      + [cases.R2_RANGE["heat_transfer_coefficient"]["z1"]])
    return affine, basis, mu_bar, heat.sample_set(bounds)


@pytest.mark.parametrize("case", ["R1", "R2", "R3"])
def test_stored_pymor_bounds(case, record_property):
    ref = load_reference(HERE / "reduced_heat3d_bounds.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_pymor_reduced_heat3d.py"]
    inputs = record["inputs"]["cases"][case]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        affine, basis, mu_bar, tests = _rebuild(case)
    assert list(basis.shape) == inputs["basis_shape"]
    assert _sha(basis) == inputs["basis_sha256"]
    assert _sha(tests) == inputs["test_parameters_sha256"]
    assert np.array_equal(np.asarray(ref.arrays[f"{case}_mu_bar"]), mu_bar)
    levels = [int(n) for n in np.asarray(ref.arrays[f"{case}_levels"])]
    stored = np.asarray(ref.arrays[f"{case}_relative_bound"])
    observables = []
    for row, n in enumerate(levels):
        ours = np.array([cases.bound_at(affine, mu, mu_bar, n) for mu in tests])
        if (case, n) in ABSOLUTE:
            limit = ABSOLUTE[(case, n)]
            observables.append(crosscheck.observable(f"N{n}_engine", "1", "max bound (absolute)", ours.max(), limit))
            observables.append(crosscheck.observable(f"N{n}_stored", "1", "max bound (absolute)", stored[row].max(), limit))
        else:
            observables.append(crosscheck.observable(f"N{n}", "1", "max |ours / stored - 1|",
                                                     np.max(np.abs(ours/stored[row] - 1)),
                                                     max(1e-8, 10*FLOORS[case][n])))
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.reduced_heat3d (relative_error_bound)",
        discretization=f"{case}: P1 tetrahedra, the product greedy basis", tool="pymor",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_reduced_heat3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"pymor_{case}", {o["name"]: (o["value"], o["gate"]) for o in observables})
    for observable in observables:
        assert observable["passed"], observable
