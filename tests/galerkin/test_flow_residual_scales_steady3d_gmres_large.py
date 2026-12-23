# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, steady 3D Navier-Stokes, gmres: the lid cavity (6^3, Re 100) at each
unit scaling is not refused, is within 1e-9 of the gmres reference and within the existing promise 1e-7 of the
direct solve at the same scaling (the direct solve's own gate: test_flow_residual_scales_steady3d.py). The scalings (1e-3, 1e-2, 1e3) and (1e3, 1, 1e-4); the other two
are in test_flow_residual_scales_steady3d_gmres.py (the per-file time limit).

Before the change: at mu / L = 1e-6 both stopped one step early, u 3.5e-6 from the reference; at 1e-9 after three
steps, u 1.1e-2. The bound 1e-9 was set after a prototype was seen.
Amendment 3 (R3): the GMRES iterations of every linear solve equal the reference's within one (measured: equal).
"""
import pytest

import flow_scaling_cases as fc

pytest.importorskip("pyamg")

# Each test or its module reference takes more than 30 s alone (single thread): slow list.
pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def reference():
    result = fc.steady3d(fc.REFERENCE, "gmres")
    return result, fc.gmres_counts()


@pytest.mark.parametrize("scaling", fc.SCALINGS[3:], ids=str)
def test_s1_steady3d_gmres_large_scalings_do_not_change_the_result(reference, scaling, record_property):
    reference, reference_counts = reference
    gmres = fc.steady3d(scaling, "gmres")
    counts = fc.gmres_counts()
    direct = fc.steady3d(scaling, "direct")
    d_gmres = fc.differences(gmres, reference, scaling)
    d_promise = fc.differences(gmres, direct, scaling, scaling)
    record_property("iterations", [reference.iteration_count, gmres.iteration_count])
    record_property("gmres_iterations", {"reference": reference_counts, "scaled": counts})
    record_property("differences", {"gmres": d_gmres, "gmres_vs_direct": d_promise})
    print(scaling, gmres.iteration_count, d_gmres, d_promise)
    assert max(d_gmres) <= fc.GMRES and max(d_promise) <= fc.PROMISE["steady"]
    assert fc.final_residual(gmres) <= 1e-10
    assert fc.same_counts(counts, reference_counts), (counts, reference_counts)       # amendment 3, R3
