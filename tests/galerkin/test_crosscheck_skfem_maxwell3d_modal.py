# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stored scikit-fem values for a coax driven through caller-supplied TEM port modes.

The record is an independent scikit-fem ElementTetN1 assembly of the registered coax (inner radius
0.25 mm, outer 1 mm, length 6 mm, nr 2, nt 16, nz 6) with eps_r = 4, optionally a lossy slab
(2.2 + 0.05i for centroid z in (2, 4) mm), driven through first-order TEM port conditions at 1 and 3 GHz.
This file checks the record against the test's own mesh recipe and the coax's analytic transmission.
"""
from pathlib import Path

import numpy as np

from coax_meshes3d import coax
from reference_loader import load_reference
from test_maxwell3d import canonical_sha256

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
A, B, LENGTH = .25e-3, 1e-3, 6e-3
C0 = 299792458.0


def test_stored_modal_coax_record_matches_the_mesh_recipe_and_the_analytic_line():
    ref = load_reference(HERE / "maxwell3d_modal_tem_coax.json")
    mesh, _, _ = coax(A, B, LENGTH, 2, 16, 6)
    assert canonical_sha256(mesh) == ref.inputs["mesh"].rsplit(" ", 1)[-1]
    assert len(ref.arrays["edge_integral"]) == ref.inputs["mesh_size"]["edges"]
    for f in ref.inputs["frequency_hz"]:
        s = np.asarray(ref.arrays[f"S_uniform_{f / 1e9:g}GHz"])
        assert np.max(np.abs(s - s.T)) <= 1e-12
        exact = np.exp(1j * 2 * np.pi * f / C0 * 2.0 * LENGTH)       # exp(-i omega t): +i beta L
        assert abs(s[1, 0] - exact) < .02 and abs(s[0, 0]) < .02
