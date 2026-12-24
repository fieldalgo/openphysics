# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What homogenization documents say when their elements are too few across a gap or a wall."""
import numpy as np
import pytest

from simcase import Document, homogenization, run

SOFT, STIFF = {"youngs_modulus": "3 GPa", "poisson_ratio": 0.35}, {"youngs_modulus": "3000 GPa", "poisson_ratio": 0.3}


def walls(size, thickness=6.7, **entry):
    """A quarter cell of 100 um whose thin walls along both sides are 1000 times as stiff as the filling."""
    box = lambda name, x, y: {"name": name, "type": "polygon", "points": [[0, 0], [x, 0], [x, y], [0, y]], "material": "wall"}      # noqa: E731
    return {"openphysics": "0.3", "name": "walls", "materials": {"filling": SOFT, "wall": STIFF},
            "geometry": {"version": 1, "components": {"cell": {
                "dimension": "2d", "length_unit": "um", "depth": None, "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100},
                "background": {"material": "filling"}, "features": [box("w1", 100, thickness), box("w2", thickness, 100)]}}},
            "physics": {"cell": {"type": "mechanics.homogenization2d", "cell": "mirrored_quarter", "plane": "strain", **entry}},
            "mesh": {"element_size": f"{size} um"}, "study": {"type": "single"}}


def cylinder(size):
    box = {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 100}
    return {"openphysics": "0.3", "name": "holes", "materials": {"solid": {"thermal_conductivity": "1 W/(m*K)"}, "air": {"thermal_conductivity": "0.02 W/(m*K)"}},
            "geometry": {"version": 1, "components": {"cell": {
                "dimension": "3d", "length_unit": "um", "domain": box, "background": {"material": None},
                "features": [{"name": "m", "type": "box", **box, "material": "solid"},
                             {"name": "i", "type": "cylinder", "axis": "z", "cx": 50, "cy": 50, "r": 44, "zmin": 0, "zmax": 100, "material": "air"}]}}},
            "physics": {"cell": {"type": "thermal.homogenization3d", "cell": "mirrored_octant"}},
            "mesh": {"element_size": f"{size} um"}, "study": {"type": "single"}}


def said(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CELL-RESOLUTION"]


def test_thin_walls_on_few_elements():
    coarse, [found] = said(walls(16))
    fine, none = said(walls(2))
    assert not none and coarse.tensor[2, 2] > 1.1*fine.tensor[2, 2]
    assert found.path == "mesh.element_size" and "(xy, xy)" in found.message or "shear modulus xy" in found.message
    _, [found] = said(walls(16, accept={"W-CELL-RESOLUTION": "a first look"}))
    assert found.acknowledged == "a first look"


def test_a_gap_beside_a_cylinder():
    _, [found] = said(cylinder(22))
    assert "thermal_conductivity along" in found.message and "heat flux" in found.message
    assert not said(cylinder(9))[1]


@pytest.mark.parametrize("data", [walls(16), cylinder(22)])
def test_the_warning_changes_no_array(monkeypatch, data):
    after, _ = said(data)
    monkeypatch.setattr(homogenization, "flag_cell", lambda *args: None)
    before, none = said(data)
    assert not none and before.arrays().keys() == after.arrays().keys()
    for name, value in before.arrays().items():
        assert np.array_equal(value, after.arrays()[name]), name
