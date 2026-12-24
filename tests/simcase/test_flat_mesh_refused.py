# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two cylinders close to each other: no document is solved on a tetrahedron without volume (``E-MESH-FLAT``)."""
import copy

import numpy as np
import pytest

pytest.importorskip("meshloom")
import meshloom

from simcase import Document, run
from simcase.geometry_document import GeometryError
from simcase.geometry_engine3d import build_mesh3d, check_flat

if not meshloom.kernel_available():
    pytest.skip("needs meshloom's compiled kernel", allow_module_level=True)

R, A, B = 22.041964, 33.774294, 65.654677
DOCUMENT = {
    "openphysics": "0.3", "name": "close cylinders",
    "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "um", "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 100},
        "background": {"material": "m"}, "features": [
            {"name": n, "type": "cylinder", "cx": c, "cy": c, "zmin": 0, "zmax": 100, "r": R, "material": "i"} for n, c in (("a", A), ("b", B))]}}},
    "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}, "i": {"thermal_conductivity": "9 W/(m K)"}},
    "mesh": {"element_size": "21.27 um"},
    "physics": {"p": {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "310 K"}}}}


def without_the_repair(monkeypatch):
    real = meshloom.generate3d
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, remove_flats=False, **k: real(*a, **k))


def test_the_mesh_has_no_flat_tetrahedron_and_solves(monkeypatch):
    result = run(Document.from_dict(copy.deepcopy(DOCUMENT)), verbose=False)
    p = np.asarray(result.mesh.nodes)[result.mesh.tets]
    six = np.abs(np.linalg.det(p[:, 1:] - p[:, :1]))
    assert (six / np.linalg.norm(p[:, 1] - p[:, 0], axis=1)**3).min() > 1e-4
    rates = result.heat_rates_by_boundary()
    assert rates["x0"] == pytest.approx(-rates["x1"], rel=1e-9)


def test_a_mesh_with_one_is_refused_with_its_place(monkeypatch):
    without_the_repair(monkeypatch)
    with pytest.raises(GeometryError) as caught:
        build_mesh3d(copy.deepcopy(DOCUMENT))
    assert caught.value.code == "E-MESH-FLAT" and caught.value.path == "mesh.element_size"
    assert "1 of " in str(caught.value) and "in region 'background'" in str(caught.value) and "another element_size" in str(caught.value)
    with pytest.raises(ValueError, match="have no volume"):
        run(Document.from_dict(copy.deepcopy(DOCUMENT)), verbose=False)


def test_the_bound():
    nodes = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    tets = np.array([[0, 1, 2, 3]])
    for height, refused in ((0.0, True), (1e-10, True), (1e-6, False)):
        nodes[3, 2] = height
        for scale in (1e-9, 1.0, 1e3):
            if refused:
                with pytest.raises(GeometryError, match="1 of 1 tetrahedra"):
                    check_flat("c", nodes * scale, tets, None, None)
            else:
                check_flat("c", nodes * scale, tets, None, None)
