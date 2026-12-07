# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.reduced_transient_heat3d's space-time bound against stored pyMOR values (same operators and basis).

The record holds pyMOR's parabolic reduced-basis bound (backward Euler reduced trajectory, relative to the reduced
space-time energy norm) at 64 test parameters and fixed basis sizes, computed blind from handed operators,
capacity matrix, reference parameter, test parameters and basis. Here the basis and the test parameters are
rebuilt with the public build (defaults) and checked first against the recorded SHA-256 (<f8 bytes); the bound
of the first N basis vectors is compared per level with the record's threshold (1e-8 relative, fixed before the
values from both sides' rounding floors).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
import test_reduced_transient_heat3d as cases
from galerkin import reduced_transient_heat3d as rt
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "pymor"


def _sha(array):
    return hashlib.sha256(np.ascontiguousarray(array, "<f8").tobytes()).hexdigest()


def bound_prefix(affine, mu, mu_bar, n):
    """relative_error_bound with the first n basis vectors (w^0 = 0 in both cases)."""
    q = len(mu)
    sub = rt._Transient.__new__(rt._Transient)
    sub.__dict__.update(affine.__dict__)
    sub.reduced_ops = [a[:n, :n] for a in affine.reduced_ops]
    sub.reduced_mass = affine.reduced_mass[:n, :n]
    sub.reduced_rhs0 = affine.reduced_rhs0[:n]
    sub.reduced_rhs = [b[:n] for b in affine.reduced_rhs]
    sub.residual_terms = affine.residual_terms[:, :1 + q + (q + 1)*n]
    return sub.online_trajectory(mu, mu_bar, np.zeros(n), 0.0)[1]


@pytest.mark.parametrize("case", ["T1", "T2"])
def test_stored_pymor_transient_bounds(case, record_property):
    ref = load_reference(HERE / "reduced_transient_heat3d_bounds.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_pymor_reduced_transient_heat3d.py"]
    inputs = record["inputs"]["cases"][case]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        _, model = cases.build(case)
    tests = cases.sample_set(model.parameter_bounds)
    assert list(model.basis.shape) == inputs["basis_shape"]
    assert _sha(model.basis) == inputs["basis_sha256"]
    assert _sha(tests) == inputs["test_parameters_sha256"]
    mu_bar = model.reference_parameter
    assert np.array_equal(np.asarray(ref.arrays[f"{case}_mu_bar"]), mu_bar)
    stored = np.asarray(ref.arrays[f"{case}_relative_bound"])
    levels = [int(n) for n in np.asarray(ref.arrays[f"{case}_levels"])]
    observables = []
    for row, n in enumerate(levels):
        ours = np.array([bound_prefix(model._affine, mu, mu_bar, n) for mu in tests])
        observables.append(crosscheck.observable(f"N{n}", "1", "max |ours / stored - 1|",
                                                 np.max(np.abs(ours/stored[row] - 1)),
                                                 float(inputs["threshold_relative_per_level"][str(n)])))
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.reduced_transient_heat3d (relative_error_bound)",
        discretization=f"{case}: P1 tetrahedra, backward Euler, the product POD-greedy basis", tool="pymor",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_reduced_transient_heat3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"pymor_{case}", {o["name"]: (o["value"], o["gate"]) for o in observables})
    for observable in observables:
        assert observable["passed"], observable
