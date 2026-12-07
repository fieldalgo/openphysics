# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.linear_buckling3d against stored scikit-fem load factors (same mesh, same discretization; B4).

The records are an independent scikit-fem 12.0.2 solve of the written B1(a) cantilever and B2 plate cases of
test_linear_buckling3d: the same galerkin.mesh3d.box_mesh nodes and tetrahedra (checked first through the
SHA-256 of the (N, 3) <f8 node and (T, 4) <i8 tetrahedron arrays), P2 mid-edge nodes, supports, consistent
tractions, prestress and geometric stiffness. Only the two smallest load factors are compared, so the DOF
numbering and the eigensolver may differ. Each record stores, before its values, a rounding floor per level
(the largest change of either load factor over solver route, tetrahedron reversal and node renumbering).
Threshold per level, fixed before the comparison: relative difference of each of lambda_1 and lambda_2
<= max(1e-8, 10 x that floor), P2 only; P1 (B1(a)) is reported, not gated.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
import test_linear_buckling3d as cases
from reference_loader import load_reference
from galerkin.mesh3d import box_mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_buckling3d.py"
PLATES = {0.002: "buckling3d_b2.json", 0.001: "buckling3d_b2_bt100.json"}


def _check_mesh(inputs, dims):
    mesh = box_mesh(*dims)
    stored = inputs["mesh_sha256"][f"{dims[3]}x{dims[4]}x{dims[5]}"]
    nodes = np.ascontiguousarray(mesh.nodes, dtype="<f8")
    tets = np.ascontiguousarray(mesh.tets, dtype="<i8")
    assert hashlib.sha256(nodes.tobytes()).hexdigest() == stored["nodes_<f8"]
    assert hashlib.sha256(tets.tobytes()).hexdigest() == stored["tetrahedra_<i8"]


def _compare(ref, name, order, n, factors, stopwatch, gated, record_property):
    stored = np.asarray(ref.arrays[f"load_factor_p{order}_n{n}"])
    floor = float(np.asarray(ref.arrays[f"rounding_floor_p{order}_n{n}"])[0])
    gate = max(1e-8, 10*floor) if gated else None
    observables = [crosscheck.observable(f"lambda_{k + 1}", "1", "|ours / stored - 1|",
                                         abs(factors[k]/stored[k] - 1), gate) for k in range(2)]
    record = ref.record
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.linear_buckling3d.solve_linear_buckling_3d",
        discretization=f"P{order} tetrahedra, the same box_mesh, n = {n}", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_linear_buckling3d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_{name}_p{order}_n{n}", {o["name"]: o["value"] for o in observables} | {"gate": gate})
    if gated:
        for observable in observables:
            assert observable["passed"], observable


def _record(file):
    ref = load_reference(HERE / file)
    assert ref.record["comparison"] == "same-discretization"
    assert ref.record["consumers"] == [CONSUMER]
    return ref


@pytest.mark.parametrize("n", [1, 2, 4, pytest.param(8, marks=pytest.mark.slow)])
def test_cantilever_p2_against_stored_skfem(n, record_property):
    # n = 8 has 1.4e5 unknowns and takes 5 to 7 minutes here, like the slow B1 convergence test.
    ref = _record("buckling3d_b1a.json")
    inputs = ref.inputs
    assert (inputs["width_m"], inputs["length_m"], inputs["poisson_ratio"]) == (cases.B, cases.L, cases.NU)
    assert inputs["youngs_modulus_pa"] == cases.E
    _check_mesh(inputs, (cases.B, cases.B, cases.L, n, n, 10*n))
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result, *_ = cases.column("a", n)
    _compare(ref, "b1a", 2, n, result.buckling_load_factor, stopwatch, True, record_property)


@pytest.mark.parametrize("n", [1, 2, 4, 8])
def test_cantilever_p1_reported(n, record_property):
    ref = _record("buckling3d_b1a.json")
    _check_mesh(ref.inputs, (cases.B, cases.B, cases.L, n, n, 10*n))
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result, *_ = cases.column("a", n, order=1)
    _compare(ref, "b1a", 1, n, result.buckling_load_factor, stopwatch, False, record_property)


@pytest.mark.parametrize("thickness", sorted(PLATES, reverse=True))
@pytest.mark.parametrize("n", [4, 8, 16, 32])
def test_plate_p2_against_stored_skfem(thickness, n, record_property):
    ref = _record(PLATES[thickness])
    inputs = ref.inputs
    assert (inputs["width_m"], inputs["thickness_m"], inputs["poisson_ratio"]) == (0.1, thickness, cases.NU)
    assert inputs["youngs_modulus_pa"] == cases.E
    _check_mesh(inputs, (0.1, 0.1, thickness, n, n, 1))
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result, _ = cases.plate(n, thickness, mode_count=2)
    _compare(ref, "b2" if thickness == 0.002 else "b2_bt100", 2, n, result.buckling_load_factor, stopwatch, True,
             record_property)
