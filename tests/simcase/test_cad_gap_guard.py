# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two bodies that face each other closely without touching are refused before meshing (stage 8
prototype, ``cad_mesh.near_contact_gap``).

A cube in the cavity of an air box, smaller than the cavity by ``d`` on each side, has no contact with
it; meshed, the gap is an empty cavity that heat does not cross and that costs ever more tetrahedra as
it narrows. At h 2 mm the limit is GAP_FRACTION x 2 = 0.2 mm: gaps of 0.2 mm and less are refused with
``CAD_MESH_UNSUPPORTED`` ``gap``, naming the two bodies, the gap and the limit, and wider ones and the
touching constructions of cad_enclosure_docs are not.

Tests need OPENPHYSICS_CAD_WORKER and the compiled meshloom kernel; without them they are skipped,
and a skip is not a pass.
"""
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_enclosure_docs as D

H_MM = 2.0


@pytest.fixture
def native():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.mark.parametrize("gap", [0.2, 0.1, 0.05, 0.02])
def test_a_gap_below_the_limit_is_refused(native, gap):
    from simcase.studio import cad_mesh
    prepared, refusal = cad_mesh.prepare(D.part_smaller(d=gap), H_MM, None)
    assert prepared is None
    params = refusal["params"]
    assert refusal["code"] == "CAD_MESH_UNSUPPORTED" and params["reason"] == "gap", refusal
    assert sorted(params["bodies"]) == ["body3", "body8"]
    assert params["limit_mm"] == pytest.approx(cad_mesh.GAP_FRACTION * H_MM)
    assert params["gap_mm"] == pytest.approx(gap, rel=1e-9)
    assert params["area_mm2"] > 0


@pytest.mark.parametrize("gap", [1.0, 0.5])
def test_a_wider_gap_is_meshed_as_before(native, gap):
    from simcase.studio import cad_mesh
    _, refusal = cad_mesh.prepare(D.part_smaller(d=gap), H_MM, None)
    assert refusal is None, refusal


@pytest.mark.parametrize("case", ["box_in_box", "box_in_box_boolean", "box_in_sphere", "two_parts_in_box",
                                  "part_on_floor", "cylinder_in_box", "pipe_with_core", "sphere_in_sphere"])
def test_touching_bodies_are_not_a_gap(native, case):
    from simcase.studio import cad_mesh
    _, refusal = cad_mesh.prepare(D.CASES[case](), H_MM, None)
    assert refusal is None, refusal
