# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin nonlinear magnetostatics against stored scikit-fem values (C2 (ii), Froehlich plate; report only).

The record is an independent scikit-fem solve (its own energy-functional Newton, P1 and P2 on its own
structured meshes, five nested levels, Richardson values). Pre-registered criterion 7 (extrapolated
values agree to 5e-4) was judged in the lab from both tools' converged sequences; the comparison is a
different discretization, so it is reported here, never gated. galerkin solves the case once on a
structured mesh with every conductor and plate edge on mesh lines (``_two_wires_over_a_plate``, level
3) and emits the relative difference of the single-excitation secant matrix, the operating-point
secant flux linkage and the incremental matrix to the stored references. The record structure (keys,
shapes, units, symmetry of the stored incremental matrix, the reference being the P2 extrapolation)
is asserted.
"""
import json
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin.magnetostatics import incremental_inductance_matrix, solve_magnetostatics
from test_magnetostatics_nonlinear_solver import _two_wires_over_a_plate

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
LEVEL = 3


def test_stored_skfem_nonlinear_plate_report(record_property):
    ref = load_reference(HERE / "magnetostatics_nonlinear_c2_plate_froehlich.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "different-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_magnetostatics_nonlinear.py"]
    units = {v["name"]: v["unit"] for v in record["values"]}
    single = np.asarray(ref.arrays["L_secant_single_reference"])
    operating = np.asarray(ref.arrays["L_secant_operating_reference"])
    incremental = np.asarray(ref.arrays["L_incremental_reference"])
    assert single.shape == (2, 2) and operating.shape == (2,) and incremental.shape == (2, 2)
    assert {units[n] for n in ("L_secant_single_reference", "L_secant_operating_reference",
                               "L_incremental_reference")} == {"H/m"}
    assert np.max(np.abs(incremental - incremental.T)) <= 1e-12*np.max(np.abs(incremental))
    for name in ("L_secant_single", "L_secant_operating", "L_incremental"):
        assert np.array_equal(np.asarray(ref.arrays[f"{name}_reference"]),
                              np.asarray(ref.arrays[f"{name}_extrapolated_P2"]))
    current = float(inputs["current_A"])
    assert current == 5500.0 and inputs["material"]["mu_i"] == 1000.0 and inputs["material"]["B_s_T"] == 1.6

    mesh, kwargs = _two_wires_over_a_plate(LEVEL)
    names = ("left", "right")
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        L_single = np.zeros((2, 2))
        for j, nj in enumerate(names):
            result = solve_magnetostatics(mesh, conductors={n: (n, current if n == nj else 0.0) for n in names}, **kwargs)
            L_single[:, j] = [result.flux_linkage_per_depth[n]/current for n in names]
        both = {n: (n, current) for n in names}
        result = solve_magnetostatics(mesh, conductors=both, **kwargs)
        L_operating = np.array([result.flux_linkage_per_depth[n]/current for n in names])
        L_incremental = incremental_inductance_matrix(mesh, conductors=both, **kwargs)
    differences = dict(
        secant_single=float(np.max(np.abs(L_single - single)/np.abs(np.diag(single))[:, None])),
        secant_operating=float(np.max(np.abs(L_operating - operating)/np.abs(operating))),
        incremental=float(np.max(np.abs(L_incremental - incremental)/np.abs(np.diag(incremental))[:, None])))
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"],
        api="galerkin.magnetostatics.solve_magnetostatics, incremental_inductance_matrix",
        discretization=dict(kind=f"P1 on one structured mesh, level {LEVEL} (no extrapolation)",
                            triangles=int(len(mesh.triangles))),
        tool="scikit-fem", tool_discretization=record["references"][0]["discretization"],
        matched=record["matched"], not_matched=record["not_matched"],
        observables=[crosscheck.observable(f"{name} inductance", "H/m",
                                           "largest |galerkin - stored P2 extrapolation| / |self term of the row|",
                                           value) for name, value in differences.items()],
        analytical_acceptance="tests/galerkin/test_magnetostatics_nonlinear_solver.py and "
                              "test_magnetostatics_nonlinear_refsol.py; criterion 7 judged in the lab",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property("stored_magnetostatics_nonlinear_c2_plate", json.dumps(
        dict(secant_single=L_single.tolist(), secant_operating=L_operating.tolist(),
             incremental=L_incremental.tolist(), relative_difference=differences,
             content_sha256=record["content_sha256"]), sort_keys=True))
