# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Covered face strips refused before meshloom when they alone cost more than the limit.

Where a feature's face ends inside a coplanar face of a later feature, the provenance contract keeps
the covered part a separate face (it lists the earlier feature too), a strip as wide as the offset,
and meshloom has to mesh it at that width. Two boxes sharing a face with b overlapping a by 1e-3 mm
meshed for 254 s and were then refused for 1,093,944 tetrahedra (E-MESH-COUNT; 2026-12-02). The
strips cost about ``COVERED_STRIP_TETRAHEDRA`` = 60 tetrahedra per (area / width^2) (measured 60.6 to
77.9 on 13 face-overlap documents); when their sum is over ``mesh.element_count_limit`` the document is
refused before meshing with ``E-MESH-ESTIMATE``, naming the features. Under the limit nothing changes.
"""
import time

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import build_mesh3d  # noqa: E402
from simcase import geometry_engine3d as E  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402


def overlap(d, limit=None):
    """Two boxes (mm, air background, 0.8 mm elements) sharing a face; the later box b overlaps a by d."""
    def box(name, mat, x0, x1):
        return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": 2, "ymax": 8, "zmin": 0.5, "zmax": 2,
                "material": mat}
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": "air"}, "features": [box("a", "Cu", 2, 5), box("b", "Al", 5 - d, 8)]}
    doc = {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
           "mesh": {"element_size": "0.8 mm"}}
    if limit is not None:
        doc["mesh"]["element_count_limit"] = limit
    return doc


def strips(doc):
    cx, _, _, _ = E._prepare(doc)
    return E._covered_strips(cx)


def test_the_strips_of_a_face_overlap_and_none_without_one():
    assert E.COVERED_STRIP_TETRAHEDRA == 60
    found = strips(overlap(0.02))
    assert len(found) == 4                                  # b's bottom, top and two sides
    assert sorted(sorted(s.provenance) for s, _, _ in found) == [
        ["a.y0", "b.y0"], ["a.y1", "b.y1"], ["a.z0", "b.z0"], ["a.z1", "b.z1"]]
    assert strips(overlap(0)) == []                         # touching boxes: one face each, no strip


@pytest.mark.parametrize("d", [1e-3, 1e-4])
def test_a_thin_face_overlap_is_refused_before_meshing(d):
    t = time.perf_counter()
    with pytest.raises(GeometryError) as info:
        build_mesh3d(overlap(d))
    seconds = time.perf_counter() - t
    err = info.value
    assert (err.code, err.path) == ("E-MESH-ESTIMATE", "geometry.components.c.features[1]")
    text = str(err)
    assert text.startswith(f"component 'c': 4 face strips about {d:.2g} mm wide, 15 mm long in all, where feature "
                           "'a' ends inside a face of feature 'b' (a.y0, a.y1, a.z0, a.z1, b.y0, b.y1, b.z0, b.z1); "
                           "meshing them takes about "), text
    assert text.endswith(" tetrahedra (60 per length / width), over the limit of 600000 "
                         "(mesh.element_count_limit). Let the faces meet without a strip: align them, or overlap by "
                         "more"), text
    assert seconds < 60, seconds          # under a second here; meshing the 1e-3 mm overlap took 254 s
    assert (err.tetrahedra, err.lower_bound, err.covered_strips) == (int(text.split("takes about ")[1].split()[0]),
                                                                    False, 4)


def test_studio_gives_the_engine_words_and_no_size_advice():
    """No element size makes the strips cheaper: the builder's check keeps the engine's words and adds no
    suggested size (a plain E-MESH-ESTIMATE gets one)."""
    from simcase.studio.model3d_api import check_view
    mesh = check_view(overlap(1e-3))["mesh"]
    assert (mesh["ok"], mesh["code"], mesh["feature_index"]) == (False, "E-MESH-ESTIMATE", 1)
    assert mesh["refused"].startswith("component 'c': 4 face strips about 0.001 mm wide")
    assert "suggested_size" not in mesh and "tetrahedra" not in mesh
    assert mesh["covered_strips"] == 4          # the tree's Mesh 1 note reads "refused", not "too fine"


def test_strips_under_the_limit_are_meshed():
    """The same 1e-3 mm overlap with a limit above the strips' cost is not refused by this check (it is
    then the mesh count that decides); a 0.02 mm overlap at the default limit meshes."""
    E._prepare(overlap(1e-3, limit=10 ** 7))          # 4 strips of about 900,000 tetrahedra: under 10^7
    result = build_mesh3d(overlap(0.02))
    assert 0 < len(result.mesh.tets) < 600000
