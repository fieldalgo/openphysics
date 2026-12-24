# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D component of one ``layers`` feature with footprint layers: the extrude route would mesh the whole domain rectangle."""
import pytest

from simcase.geometry_document import GeometryError
from simcase.thermal3d import build_thermal3d_mesh

FOOTPRINT = {"name": "l0", "thickness": 4, "footprint": "fp"}
SLAB = {"name": "l1", "thickness": 4, "material": "a"}


def document(features, name="plate", height=4):
    """A part of 6 x 4 mm in a domain of 10 x 8 mm."""
    plan = {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 8},
            "background": {"material": None}, "features": [{"name": name, "type": "rect", "x": 2, "y": 2, "w": 6, "h": 4, "material": "a"}]}
    part = {"dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features,
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": height}}
    return {"openphysics": "0.3", "name": "t", "geometry": {"version": 1, "components": {"fp": plan, "c": part}},
            "materials": {"a": {"thermal_conductivity": "1 W/(m K)"}}, "mesh": {"element_size": "2 mm"}}


@pytest.mark.parametrize("name", ["plate", "pad"])                           # "plate" was meshed: 320 mm3 for 96
@pytest.mark.parametrize("layers", [[FOOTPRINT], [SLAB, FOOTPRINT]])
def test_a_lone_stack_with_a_footprint_layer_is_refused_whatever_its_region_is_called(name, layers):
    with pytest.raises(GeometryError) as err:
        build_thermal3d_mesh(document([{"name": "s", "type": "layers", "z0": 0, "layers": layers}], name, 4 * len(layers)), "c")
    assert err.value.path == f"geometry.components.c.features[0].layers[{len(layers) - 1}].footprint"
    assert "whole domain" in str(err.value) and "'extrude' feature" in str(err.value)


def test_the_advised_extrude_feature_meshes_the_part_as_drawn():
    pytest.importorskip("meshloom")
    part = {"name": "p", "type": "extrude", "profile": {"type": "rect", "x": 2, "y": 2, "w": 6, "h": 4}, "zmin": 0, "zmax": 4, "material": "a"}
    mesh = build_thermal3d_mesh(document([part]), "c").mesh
    assert mesh.volumes().sum() == pytest.approx(96e-9, rel=1e-12)


def test_a_lone_slab_stack_still_meshes():
    mesh = build_thermal3d_mesh(document([{"name": "s", "type": "layers", "z0": 0, "layers": [SLAB]}]), "c")
    assert mesh.volumes().sum() == pytest.approx(320e-9, rel=1e-12)
