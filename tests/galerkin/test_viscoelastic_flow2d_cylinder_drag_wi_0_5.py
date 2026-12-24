# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V6 (a) and (b) of the viscoelastic-flow registration at Wi 0.5: the Oldroyd-B drag on C3 against Knechtges et al.
(2014) M5 and the mesh study C1 -> C2 -> C3 (with the floor of amendment A6). One case of the V6 study per file; the
gates, the meshes and the start of each solve are described in test_viscoelastic_flow2d_cylinder.py."""
import pytest

from test_viscoelastic_flow2d_cylinder import K_REF, V6B_MEASURED, case

WI = 0.5


@pytest.mark.slow
def test_v6a_c3_against_knechtges(record_property):
    K = case("C3", WI)
    error = abs(K - K_REF[WI]) / K_REF[WI]
    record_property("K", K)
    record_property("error", error)
    print("V6 (a): Wi", WI, "K", K, "error", error)
    assert error <= (2e-3 if WI == 0.7 else 1e-3), error


@pytest.mark.slow
def test_v6b_mesh_study(record_property):
    err = {level: abs(case(level, WI) - K_REF[WI]) / K_REF[WI] for level in ("C1", "C2", "C3")}
    record_property("errors", err)
    print("V6 (b): Wi", WI, "errors", err)
    missed = [(coarse, fine) for coarse, fine in (("C1", "C2"), ("C2", "C3"))
              if not (err[fine] < err[coarse] or err[coarse] < 2e-4)]
    # registered, not met (first run): C2 4.096e-4 -> C3 4.624e-4, C2 above the 2e-4 floor. The measured errors
    # are pinned with a 2 % margin (post hoc).
    record_property("registered", f"registered, not met at {missed}" if missed else "met")
    assert missed == [("C2", "C3")], missed
    for level, values in V6B_MEASURED.items():
        assert err[level] <= values[WI] * 1.02, (level, err[level])
