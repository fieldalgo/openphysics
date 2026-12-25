# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Held-out set H2 of the resolution registration (S1 v2.1, section 5): the 4:1 contraction of V8, Oldroyd-B at
Wi 0.5 and 1.0, on the mesh with every edge doubled (viscoelastic_flow2d_cases.contraction_arrays(1.0, 2.0)).

H2 is reported and not judged: outside the corner disc (radius 0.25 about the re-entrant corner) the two references,
the V8 mesh and the 1.5-length V8 mesh, differ by e_tau 0.545 (Wi 0.5) and 0.617 (Wi 1.0), above the registered
0.02. The V8 solves take about 21 and 25 minutes each, so that comparison and the coarse mesh's e_tau against V8
(0.201 and 0.239) are recorded in the study, not repeated here. This file pins what the coarse mesh gives on its own:
the largest B_w with the corner rule (w from the largest |tau_p| outside the disc, the disc left out of the
maximum), the largest B_w without it, and the warning. Slow (about 4 minutes)."""
import numpy as np
import pytest

import viscoelastic_flow2d_cases as vc
import viscoelastic_resolution_cases as rc

pytestmark = pytest.mark.slow

COARSE_SHA256 = "0721cef2b3ee1b38029ab4e2dfbb9152b9f3343df2624077f9e901e10342688a"
ETA_S, ETA_P = 1.0 / 9.0, 8.0 / 9.0
# Wi: (largest B_w with the corner rule, largest B_w over all vertices); first run 2026-12-25
PINNED = {0.5: (0.8427, 2.269), 1.0: (1.296, 1.881)}


def test_h2_contraction_coarse_mesh(record_property):
    import galerkin.viscoelastic_flow2d as ve
    nodes, triangles = vc.contraction_arrays(1.0, 2.0)
    assert vc.array_sha(nodes, triangles) == COARSE_SHA256 and len(triangles) == 5311
    mesh = vc.contraction_mesh(nodes, triangles)
    keep = rc.outside_corner(mesh.nodes)
    previous = None
    for Wi, (with_rule, without_rule) in PINNED.items():
        model = ve.OldroydB(polymer_viscosity=ETA_P, relaxation_time=Wi)
        walls, inflow = vc.contraction_conditions(model, ETA_S)
        result, _held, found = rc.solve(mesh, model, ETA_S, walls, None, inflow, symmetry=("symmetry",),
                                        initial=previous)
        previous = result
        indicator = np.asarray(result.resolution_indicator)
        size = rc.spectral_norm(np.asarray(result.polymer_stress))
        largest = float(np.max(np.where(keep, indicator * np.max(size) / np.max(size[keep]), 0.0)))
        overall = float(np.max(indicator))
        record_property(f"Wi_{Wi:g}_largest_B_w_corner_rule", largest)
        record_property(f"Wi_{Wi:g}_largest_B_w", overall)
        print("H2 coarse Wi", Wi, "B_w corner rule", largest, "B_w", overall, "warned", bool(found), flush=True)
        assert abs(largest - with_rule) <= 0.02 * with_rule, largest
        assert abs(overall - without_rule) <= 0.02 * without_rule, overall
        assert len(found) == 1 and overall >= ve.RESOLUTION_THRESHOLD
