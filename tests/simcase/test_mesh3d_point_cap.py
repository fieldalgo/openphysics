# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshloom's point cap derived from ``mesh.element_count_limit`` (``geometry_engine3d.point_cap``).

The limit counts tetrahedra; meshloom's ``max_points`` counts the points it inserts. simcase used
to pass the limit itself, so a thin part needing up to 600,000 points (several million tetrahedra)
passed meshloom's checks, meshed for minutes and was then refused for its count (``E-MESH-COUNT``).
Two boxes overlapping by 1e-4 mm at a corner (1.05 million tetrahedra, 278 s) and with one sunk
1e-4 mm into the other (3.19 million, 789 s) did so (2026-12-01). meshloom now gets the limit / 3,
rounded up, on every route (prisms, builder shapes, general cylinders and spheres): those inputs are
refused by its thin gap check before refinement, and the message says where the cap comes from. The
limit itself is still checked after meshing.
"""
import time

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import build_mesh3d  # noqa: E402
from simcase import geometry_engine3d  # noqa: E402
from simcase.geometry_engine3d import Mesh3DError, point_cap, point_cap_note  # noqa: E402

import test_geometry_curved3d_count as curved  # noqa: E402
from test_mesh3d_count_limit import CARD1, CARD2, card  # noqa: E402


def overlap(tag, d=1e-4):
    """Two boxes (mm, air background, 0.8 mm elements); the later box b wins the overlap of depth d."""
    def box(name, mat, x0, x1, y0, y1, z0, z1):
        return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0,
                "zmax": z1, "material": mat}
    a = box("a", "Cu", 2, 5, 2, 8, 0.5, 2)
    b = {"corner": box("b", "Al", 5 - d, 8, 8 - d, 9, 0.5, 2),     # a d x d prism of b inside a
         "sunk": box("b", "Al", 3, 4, 3, 4, 2 - d, 2.4)}[tag]       # a 1 x 1 mm slab of b, d thick, in a
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": "air"}, "features": [a, b]}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
            "mesh": {"element_size": "0.8 mm"}}


def test_the_cap_is_the_limit_over_three_rounded_up():
    assert geometry_engine3d.TETRAHEDRA_PER_POINT_FLOOR == 3
    assert [point_cap(n) for n in (1, 3, 4, 6774, 600000)] == [1, 1, 2, 2258, 200000]


def test_the_note_is_added_only_to_a_message_about_the_cap():
    assert point_cap_note("thin gap: ... more than the cap of 200000 (max_points); merge", 600000) == (
        "; the cap is mesh.element_count_limit (600000 tetrahedra) / 3 = 200000 points, as a mesh of more "
        "than 1,000 tetrahedra has 3 or more tetrahedra per point")
    assert point_cap_note("facets 1 and 2 overlap", 600000) == ""


def blind_cylinder(limit):
    """A box with a blind cylinder: the general curved route."""
    return curved._doc([curved._box("blk", 1, 5, 1, 5, 0, 2, "m1"), curved._cyl("via", 3, 3, 1, 0, 1.5, "cu")],
                       limit=limit)


@pytest.mark.parametrize("route", ["prisms", "builder", "curved"])
def test_every_route_passes_the_cap_and_keeps_the_limit(monkeypatch, route):
    seen = []
    real = meshloom.generate3d

    def spy(*args, **kwargs):
        seen.append(kwargs["max_points"])
        return real(*args, **kwargs)
    monkeypatch.setattr(meshloom, "generate3d", spy)
    doc = {"prisms": lambda: card(CARD1, element_count_limit=90000),
           "builder": lambda: card(CARD2, element_count_limit=90000),
           "curved": lambda: blind_cylinder(90000)}[route]()
    result = build_mesh3d(doc)
    assert seen == [30000], (route, seen)
    assert 0 < len(result.mesh.tets) <= 90000      # the limit itself is still the limit


@pytest.mark.parametrize("tag", ["corner", "sunk"])
def test_overlapping_boxes_are_refused_before_refinement(tag):
    t = time.perf_counter()
    with pytest.raises(Mesh3DError) as info:
        build_mesh3d(overlap(tag))
    seconds = time.perf_counter() - t
    message = str(info.value)
    assert "meshloom RefineError: thin gap:" in message and "more than the cap of 200000 (max_points)" in message
    assert message.endswith("; the cap is mesh.element_count_limit (600000 tetrahedra) / 3 = 200000 points, "
                            "as a mesh of more than 1,000 tetrahedra has 3 or more tetrahedra per point"), message
    # refused by the check before refinement (under a second here); meshing them took 278 s and 789 s
    assert seconds < 60, seconds
