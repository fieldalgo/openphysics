# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Region keys of the 3D heat kinds by the contract's region-string order.

``heat_source_density`` keys of ``thermal.steady3d`` and ``thermal.transient3d`` resolve as the
geometry contract's region strings do (geometry_document.md, Selector rules): a named region
selection, then a region name, then a feature id (the cells that feature owns). A union of whole
regions goes to the solver as today's {region: Q} dict; only a key that splits a region gives a
per-tetrahedron source.

Checks (pre-registered with the coordinator, 2026-11-29, before measuring):

- R1: card 1 with its top layer given ``region`` "Si_top" (material Si) against the shipped card
  (material "Si (top)"): the same nodes; nodal T within 1e-12 relative.
- R2: a feature-id key against the same source by region name: identical T.
- R3: a named selection {"region": {"any": [...]}} and the layers feature's id against the region
  names they cover: identical T.
- R4: a key that splits a region (a box merged into a layer's region, keyed by its feature id):
  the source total within 1e-12 relative of Q x the exact selected volume; the heat balance
  (outward heat rate through the fixed faces against the source) within 1e-9; the tetrahedra
  with a source are exactly those whose centroid lies in the box (an independent classification).
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, run  # noqa: E402

CARD1 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
Q = "1e6 W/m^3"
Q_SI = 1e6


def e1(source, *, features=(), selections=None, h_mm=0.8):
    """A three-layer slab (mm) on the meshloom route (a box among the layers), 300 K on z0 and z1."""
    feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "lower"},
        {"name": "b", "thickness": 0.5, "material": "core"},
        {"name": "c", "thickness": 1, "material": "upper"}]}, *features]
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": None}, "features": feats}
    if selections:
        comp["selections"] = selections
    return {"openphysics": "0.3", "name": "R",
            "geometry": {"version": 1, "components": {"pkg": comp}},
            "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                          "core": {"thermal_conductivity": "0.5 W/(m K)"},
                          "upper": {"thermal_conductivity": "1 W/(m K)"},
                          "cu": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                 "heat_source_density": source}},
            "mesh": {"element_size": f"{h_mm} mm"}}


HEATER = {"name": "heater", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 1, "zmax": 1.5,
          "region": "hot", "material": "cu"}
#: a box merged into the upper layer's region: same material, so the merge is taken
PATCH = {"name": "patch", "type": "box", "xmin": 1, "xmax": 3, "ymin": 2, "ymax": 5, "zmin": 1.5, "zmax": 2.5,
         "region": "upper", "material": "upper"}


def _run(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def _identical(a, b):
    assert np.array_equal(np.asarray(a.mesh.nodes), np.asarray(b.mesh.nodes))
    assert np.array_equal(np.asarray(a.mesh.tets), np.asarray(b.mesh.tets))
    assert np.array_equal(np.asarray(a.temperature), np.asarray(b.temperature))


# ----------------------------------------------------------------------------- R1

def test_r1_a_layer_region_heats_the_top_silicon_as_the_second_material_does():
    shipped = json.loads(CARD1.read_text(encoding="utf-8"))
    shipped["mesh"]["element_size"] = "40 um"
    layered = copy.deepcopy(shipped)
    top = layered["geometry"]["components"]["stack3d"]["features"][0]["layers"][2]
    assert top["material"] == "Si (top)"
    top.update({"material": "Si", "region": "Si_top"})
    del layered["materials"]["Si (top)"]
    layered["physics"]["heat"]["heat_source_density"] = {"Si_top": "1e12 W/m^3"}
    a, b = _run(shipped), _run(layered)
    assert list(b.mesh.region_names) == ["Si", "SiO2", "Si_top", "via"]
    assert np.array_equal(np.asarray(a.mesh.nodes), np.asarray(b.mesh.nodes))
    ta, tb = np.asarray(a.temperature), np.asarray(b.temperature)
    assert np.max(np.abs(ta - tb)) <= 1e-12 * np.max(np.abs(ta))


# ----------------------------------------------------------------------------- R2, R3

def test_r2_a_feature_id_key_is_its_regions():
    _identical(_run(e1({"heater": Q}, features=[HEATER])), _run(e1({"hot": Q}, features=[HEATER])))


def test_r3_a_named_selection_and_the_layers_id_are_the_regions_they_cover():
    by_region = _run(e1({"lower": Q, "core": Q, "upper": Q}, features=[HEATER]))
    sel = {"slab": {"region": {"any": ["lower", "core", "upper"]}}}
    _identical(by_region, _run(e1({"slab": Q}, features=[HEATER], selections=sel)))
    _identical(by_region, _run(e1({"stack": Q}, features=[HEATER])))


def test_whole_regions_still_reach_the_solver_as_a_region_dict():
    result = _run(e1({"heater": Q}, features=[HEATER]))
    assert isinstance(result.inputs["heat_source_density"], dict)
    assert result.inputs["heat_source_density"]["hot"] == Q_SI


# ----------------------------------------------------------------------------- R4

def _volumes(result):
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    c = nodes[tets]
    return np.abs(np.einsum("ij,ij->i", c[:, 1] - c[:, 0], np.cross(c[:, 2] - c[:, 0], c[:, 3] - c[:, 0]))) / 6, \
        c.mean(axis=1)


def test_r4_a_key_that_splits_a_region_heats_exactly_its_feature(record_property):
    result = _run(e1({"patch": Q}, features=[PATCH]))
    source = np.asarray(result.inputs["heat_source_density"])
    volume, centroid = _volumes(result)
    assert source.shape == volume.shape
    mm = 1e-3
    inside = ((centroid[:, 0] > 1 * mm) & (centroid[:, 0] < 3 * mm) & (centroid[:, 1] > 2 * mm)
              & (centroid[:, 1] < 5 * mm) & (centroid[:, 2] > 1.5 * mm))
    assert np.array_equal(source > 0, inside), "the heated tetrahedra are the box's"
    assert np.all(source[inside] == Q_SI)
    exact = Q_SI * (2 * mm) * (3 * mm) * (1 * mm)
    total = float(np.sum(source * volume))
    outward = -sum(result.heat_rates_by_boundary()[k] for k in ("z0", "z1"))
    record_property("source_rel", abs(total - exact) / exact)
    record_property("balance_rel", abs(outward - exact) / exact)
    assert abs(total - exact) <= 1e-12 * exact
    assert abs(outward - exact) <= 1e-9 * exact
