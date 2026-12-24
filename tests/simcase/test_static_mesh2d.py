# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-FIELD-RESOLUTION`` of ``em.electrostatics2d`` and ``em.magnetostatics2d``: the error of a coarse mesh in charges and flux linkages."""
import copy

import numpy as np
import pytest

from simcase import run
from simcase.schema import Document

CODE = "W-FIELD-RESOLUTION"


def bar(size, axisymmetric=False, volts="1 V", **entry):
    """A square electrode at 1 V in the middle of a box, its top and right sides at 0 V."""
    part = {"dimension": "axisymmetric" if axisymmetric else "2d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10},
            "background": {"material": "air"}, "boundary_tags": [{"tag": "electrode", "select": {"boundary": {"feature": "bar"}}}],
            "features": [{"name": "bar", "type": "rect", "x": 3, "y": 4, "w": 2, "h": 2, "material": None}]}
    if not axisymmetric:
        part["depth"] = "10 mm"
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": part}},
            "materials": {"air": {"relative_permittivity": 1}}, "mesh": {"element_size": f"{size} mm"},
            "physics": {"p": {"type": "em.electrostatics2d", "prescribed_electric_potential": {"electrode": volts, "top": "0 V", "right": "0 V"}, **entry}}}


def coils(size, axisymmetric=False):
    """Two thin conductors, one beside a block of iron; the one far from the field of the other links little flux."""
    part = {"dimension": "axisymmetric" if axisymmetric else "2d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10},
            "background": {"material": "air"}, "features": [
                {"name": "iron", "type": "rect", "x": 2, "y": 2, "w": 2, "h": 5, "material": "iron"},
                {"name": "go", "type": "rect", "x": 4.5, "y": 3, "w": 0.6, "h": 0.6, "material": "air"},
                {"name": "back", "type": "rect", "x": 8, "y": 7, "w": 0.6, "h": 0.6, "material": "air"}]}
    if not axisymmetric:
        part["depth"] = "10 mm"
    return {"openphysics": "0.3", "name": "coils", "geometry": {"version": 1, "components": {"c": part}},
            "materials": {"air": {"relative_permeability": 1}, "iron": {"relative_permeability": 20}}, "mesh": {"element_size": f"{size} mm"},
            "physics": {"p": {"type": "em.magnetostatics2d", "conductors": {"go": {"region": "go", "current": "1 A"}, "back": {"region": "back", "current": "-0.6 A"}},
                              "prescribed_magnetic_vector_potential": {"right": "0 Wb/m", "top": "0 Wb/m"}}}}


def solved(document):
    r = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return r, [d for d in r.doc.diagnostics if d.code == CODE]


@pytest.mark.parametrize("axisymmetric", [False, True])
@pytest.mark.parametrize("document, values", [(bar, "charge"), (coils, "flux_linkage")])
def test_the_estimate_is_the_error_and_a_coarse_mesh_is_told(document, values, axisymmetric):
    size = 1.6
    coarse, said = solved(document(size, axisymmetric))
    fine, (finest, quiet) = solved(document(size/6, axisymmetric))[0], solved(document(size/12, axisymmetric))
    a, b = getattr(fine, values), getattr(finest, values)
    error = max(abs(coarse_value/(b[n] + (b[n] - a[n])/2) - 1) for n, coarse_value in getattr(coarse, values).items())
    print(values, axisymmetric, error, coarse.field_error, coarse.field_error_of)
    assert error > 0.03 and 0.5*error < coarse.field_error < 2*error
    assert len(said) == 1 and said[0].path == "mesh.element_size" and "An element_size of about" in said[0].message
    out = coarse.summary()
    assert out["estimated_mesh_error"] == coarse.field_error and out["estimated_mesh_error_of"] == coarse.field_error_of
    assert not quiet and finest.field_error < 0.02


def test_the_check_takes_a_reason_and_changes_no_value(monkeypatch):
    told, said = solved(bar(1.6, accept={CODE: "a first look"}))
    assert [d.acknowledged for d in said] == ["a first look"]
    from simcase import static_mesh2d
    monkeypatch.setattr(static_mesh2d, "electrostatic", lambda result: {})
    plain, none = solved(bar(1.6))
    assert not none and all(np.array_equal(a, b) for a, b in zip(told.arrays().values(), plain.arrays().values()))
    assert told.charge == plain.charge


def test_without_a_field_or_without_conductors_there_is_no_estimate_of_them():
    r, said = solved(bar(1.6, volts="0 V"))
    assert not said and r.field_error == 0.0 and r.field_error_of is None
    d = coils(1.6)
    d["physics"]["p"].pop("conductors")
    d["physics"]["p"]["prescribed_magnetic_vector_potential"]["right"] = "1e-3 Wb/m"
    d["physics"]["p"]["prescribed_magnetic_vector_potential"]["left"] = "0 Wb/m"
    r, _said = solved(d)
    assert r.field_error_of == "the magnetic energy"
