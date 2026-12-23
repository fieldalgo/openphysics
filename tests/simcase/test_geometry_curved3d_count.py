# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The element-count limit and I-THIN-LAYER on the general curved route (review of #487, finding 2).

``build_mesh3d``'s prism route checks the built mesh against ``mesh.element_count_limit``
(``E-MESH-COUNT``) and names each region with fewer than two elements through its thickness
(``I-THIN-LAYER``); the general curved route returned before both. The reviewer's documents (6 x 6 x 3
mm, h 0.4 mm, element_count_limit 11000):

- a prism alone: E-MESH-COUNT (11492 > 11000), unchanged (test_mesh3d_count_limit.py);
- a box with a blind cylinder: meshed with 11946 tetrahedra against an estimate of 10631, and no
  E-MESH-COUNT. It now gives E-MESH-COUNT with the prism route's words;
- a thin layer with a blind cylinder: no I-THIN-LAYER. It now names the layer, with the prism route's
  rule and words (the region's smallest bounding-box extent over the median tetrahedron extent along
  that axis, below 2).
"""

import functools

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

import test_geometry_engine3d as s1  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

DOMAIN = (0, 6, 0, 6, 0, 3)


def _box(name, x0, x1, y0, y1, z0, z1, material):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": material}


def _cyl(name, cx, cy, r, z0, z1, material):
    return {"name": name, "type": "cylinder", "cx": cx, "cy": cy, "r": r, "zmin": z0, "zmax": z1, "material": material}


def _doc(features, limit=None, size="0.4 mm"):
    return s1.doc(features, domain=DOMAIN, background="bg", size=size,
                  mesh=None if limit is None else {"element_count_limit": limit})


def _count_refusal(doc):
    with pytest.raises(GeometryError) as err:
        build_mesh3d(doc)
    return err.value


def test_the_element_count_limit_is_checked_on_the_curved_route():
    """The prism route's own check is test_mesh3d_count_limit.py's; this is the general curved route."""
    features = [_box("blk", 1, 5, 1, 5, 0, 2, "m1"), _cyl("via", 3, 3, 1, 0, 1.5, "cu")]
    free = build_mesh3d(_doc(features))
    count = len(free.mesh.tets)
    limit = int(free.estimate) + 1          # above the estimate (so E-MESH-ESTIMATE does not refuse first)
    assert limit < count, (free.estimate, count)
    err = _count_refusal(_doc(features, limit=limit))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_count_limit")
    assert str(err).startswith(f"component 'c': the mesh has {count} tetrahedra, over the limit of {limit} "
                               "(mesh.element_count_limit); the estimate was about ")
    taken = build_mesh3d(_doc(features, limit=count))          # a count equal to the limit is taken
    assert len(taken.mesh.tets) == count


@functools.lru_cache(maxsize=None)
def skin_beside_a_cylinder():
    """The mesh of a thin layer beside a cylinder, made once for its diagnostic and for its words."""
    return build_mesh3d(_doc([_box("skin", 0, 6, 0, 6, 0, 0.1, "m1"), _box("core", 0, 6, 0, 6, 0.1, 3, "m2"),
                              _cyl("via", 3, 3, 1, 0.1, 2, "cu")]))


def test_a_thin_layer_beside_a_cylinder_is_named():
    result = skin_beside_a_cylinder()
    thin = [d for d in result.diagnostics if d.code == "I-THIN-LAYER"]
    assert [d.path for d in thin] == ["geometry.components.c"]
    assert thin[0].message.startswith("region 'skin' is 0.1 mm thick"), thin[0].message
    assert not any("'via'" in d.message or "'core'" in d.message for d in thin)


def test_the_diagnostic_matches_the_prism_route_for_the_same_layer():
    """The same thin layer without the cylinder takes the prism route: the same words."""
    prisms = build_mesh3d(_doc([_box("skin", 0, 6, 0, 6, 0, 0.1, "m1"), _box("core", 0, 6, 0, 6, 0.1, 3, "m2")]))
    curved = skin_beside_a_cylinder()
    words = lambda r: [d.message.split(";")[0] for d in r.diagnostics if d.code == "I-THIN-LAYER"]  # noqa: E731
    assert words(prisms) == words(curved) != []
