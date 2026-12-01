# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Runs of the 3D heat kinds that must end in a coded refusal.

Part 1: run() of thermal.steady3d, thermal.transient3d and joule.steady3d applies mesh.element_count_limit
on the extrude route before extruding, with the refusal build_thermal3d_mesh gives (E-MESH-ESTIMATE at
mesh.element_count_limit). Before, run() extruded and solved whatever the count.
"""
import copy
import time

import pytest

import simcase
from simcase import Document, DocumentError, GeometryError, build_thermal3d_mesh, run

import test_joule_steady3d as kj
import test_thermal_steady3d as ks
import test_thermal_transient3d as kt

DOCS = {"thermal.steady3d": lambda: ks.e1(0.8), "thermal.transient3d": lambda: kt.e1(0.8),
        "joule.steady3d": lambda: kj.layered(0.8)}


def _count(data):
    import simcase.thermal3d as t3
    from simcase.geometry_document import _pick, parse
    model = parse(data)
    comp = _pick(model, None)
    return t3.extrude_count(model, comp, t3._element_size(data, comp))["tetrahedra"]


@pytest.mark.parametrize("kind", list(DOCS))
def test_run_applies_the_count_limit_on_the_extrude_route_before_extruding(kind, monkeypatch):
    import meshine
    data = DOCS[kind]()
    n = _count(data)
    assert 1000 < n < 20000                                  # a small document
    data["mesh"]["element_count_limit"] = n - 1
    with pytest.raises(GeometryError) as built:
        build_thermal3d_mesh(copy.deepcopy(data))
    calls = []
    real = meshine.extrude

    def counted(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs)
    monkeypatch.setattr(meshine, "extrude", counted)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert calls == []
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    assert str(err.value) == str(built.value)


def test_a_fine_mesh_with_a_small_limit_is_refused_at_once():
    """The document that ran until memory ran out: element_size 0.1 mm (2,457,600 tetrahedra) and a limit
    of 1000. Refused after the footprint mesh, before any extrusion or solve."""
    data = ks.e1(0.8)
    data["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "301 K"}
    data["mesh"] = {"element_size": "0.1 mm", "element_count_limit": 1000}
    t0 = time.perf_counter()
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert time.perf_counter() - t0 < 1.0
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    assert "2457600 tetrahedra on the extrude route" in str(err.value)
