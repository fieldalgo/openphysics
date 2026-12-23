# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Region keys of the 3D heat kinds by the contract's region-string order.

``heat_source_density`` keys of ``thermal.steady3d`` and ``thermal.transient3d`` resolve as the
geometry contract's region strings do (geometry_document.md, Selector rules): a named region
selection, then a region name, then a feature id (the cells that feature owns). A union of whole
regions goes to the solver as today's {region: Q} dict; only a key that splits a region gives a
per-tetrahedron source.

Checks (pre-registered 2026-11-29, before measuring):

- R1: card 1 with its top layer given ``region`` "Si_top" (material Si) against the shipped card
  (material "Si (top)"): the same nodes; nodal T within 1e-12 relative.
- R2: a feature-id key against the same source by region name: identical T.
- R3: a named selection {"region": {"any": [...]}} and the layers feature's id against the region
  names they cover: identical T.
- R4 (first registration): a key that splits a region heats exactly its feature. FAILED,
  2026-11-29: source total 6.301889e-3 W against Q x V = 6.0e-3 W (5.03e-2 relative, threshold
  1e-12); 36 of 165 heated tetrahedra straddle the box. The complex keeps no face between cells of
  one region, so the mesh does not conform to a feature merged into a region. After-result
  decision (2026-11-29): such a key is refused by name, and R4' replaces R4.
- R4' (re-registered before measuring): (1) the R4 document is refused, E-SELECTION-UNKNOWN at the
  key with its words, on steady and transient, before any solve; (2) for every accepted key here
  (R1-R3, card 1's layers id owning three whole regions, and a named selection {"material": "Cu"})
  the heated tetrahedra are exactly the union of the tetrahedra of whole mesh regions (set
  equality), the source total equals Q x those regions' mesh volume within 1e-12 relative, and Q x
  their exact complex volume within the route's volume gate (G1(b), 1e-12).
- R5: refusals by code, path and exact words on steady and transient: an unknown key, an ambiguous
  key (a region name that is another feature's id), two keys on one region, a fully covered feature.
- R6: thermal.transient3d on R1's document at 10 s against thermal.steady3d on it: within TH4's
  long-time tolerance, max |T(10 s) - T_steady| <= 1e-6 K.

Also pinned (not a check of this piece): build_mesh3d's named region selection that splits a merged
region picks tetrahedra by centroid, which is inexact (geometry_engine3d.md, Limits); the test
records which tetrahedra it returns today.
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


_RUNS: dict = {}


def _run(doc):
    """The run of a document, solved once per document in this file; the tests only read it."""
    key = json.dumps(doc)
    if key not in _RUNS:
        _RUNS[key] = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return _RUNS[key]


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


# ----------------------------------------------------------------------------- R4'

def _volumes(result):
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    c = nodes[tets]
    return np.abs(np.einsum("ij,ij->i", c[:, 1] - c[:, 0], np.cross(c[:, 2] - c[:, 0], c[:, 3] - c[:, 0]))) / 6, \
        c.mean(axis=1)


SPLIT = ("physics.heat.heat_source_density.patch: 'patch' selects part of region 'upper' (feature 'patch' "
         "shares it with 'stack'); a heat source key names whole regions (E-SELECTION-UNKNOWN)")


def _transient(doc, times=(0, 0.5, 1)):
    d = copy.deepcopy(doc)
    heat = d["physics"]["heat"]
    heat["type"] = "thermal.transient3d"
    heat["initial_temperature"] = "300 K"
    for m in d["materials"].values():
        m["volumetric_heat_capacity"] = "1e6 J/(m^3 K)"
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": list(times)}}
    return d


def _refusal(doc, monkeypatch):
    import galerkin.thermal3d as gs
    import galerkin.transient_heat3d as gt
    calls = []
    monkeypatch.setattr(gs, "solve_steady_heat_3d", lambda *a, **k: calls.append(a))
    monkeypatch.setattr(gt, "solve_transient_heat_3d", lambda *a, **k: calls.append(a))
    from simcase import DocumentError
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert calls == [], "refused before any solve"
    return err.value


@pytest.mark.parametrize("kind", ["steady", "transient"])
def test_r4p_a_key_that_splits_a_region_is_refused_before_solving(kind, monkeypatch):
    doc = e1({"patch": Q}, features=[PATCH])
    err = _refusal(doc if kind == "steady" else _transient(doc), monkeypatch)
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "physics.heat.heat_source_density.patch")
    assert str(err) == SPLIT


def test_r4p_a_named_selection_that_splits_a_region_is_refused(monkeypatch):
    sel = {"part": {"region": {"feature": "patch"}}}
    err = _refusal(e1({"part": Q}, features=[PATCH], selections=sel), monkeypatch)
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "physics.heat.heat_source_density.part")
    assert str(err) == ("physics.heat.heat_source_density.part: 'part' selects part of region 'upper' ('stack' holds "
                        "the rest of it); a heat source key names whole regions (E-SELECTION-UNKNOWN)")


def _card1(source, selections=None, top=None):
    d = json.loads(CARD1.read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = "40 um"
    if top is not None:
        d["geometry"]["components"]["stack3d"]["features"][0]["layers"][2].update(top)
        del d["materials"]["Si (top)"]
    if selections:
        d["geometry"]["components"]["stack3d"]["selections"] = selections
    d["physics"]["heat"]["heat_source_density"] = source
    return d


ACCEPTED = {
    "R1 layer region": (lambda: _card1({"Si_top": "1e12 W/m^3"}, top={"material": "Si", "region": "Si_top"}),
                        {"Si_top"}, 1e12),
    "R2 feature id": (lambda: e1({"heater": Q}, features=[HEATER]), {"hot"}, Q_SI),
    "R3 named selection": (lambda: e1({"slab": Q}, features=[HEATER],
                                      selections={"slab": {"region": {"any": ["lower", "core", "upper"]}}}),
                           {"lower", "core", "upper"}, Q_SI),
    "R3 layers id": (lambda: e1({"stack": Q}, features=[HEATER]), {"lower", "core", "upper"}, Q_SI),
    "card 1 layers id": (lambda: _card1({"stack": "1e12 W/m^3"}), {"Si", "SiO2", "Si (top)"}, 1e12),
    "card 1 material selection": (lambda: _card1({"copper": "1e12 W/m^3"},
                                                 selections={"copper": {"region": {"material": "Cu"}}}),
                                  {"via"}, 1e12),
}


@pytest.mark.parametrize("case", list(ACCEPTED))
def test_r4p_an_accepted_key_heats_whole_mesh_regions(case, record_property):
    make, names, q = ACCEPTED[case]
    result = _run(make())
    source = result.inputs["heat_source_density"]
    assert isinstance(source, dict) and set(source) == set(result.mesh.region_names)
    region_names = list(result.mesh.region_names)
    per_tet = np.array([source[region_names[r]] for r in np.asarray(result.mesh.regions)])
    chosen = {i for i, r in enumerate(region_names) if r in names}
    assert np.array_equal(np.flatnonzero(per_tet), np.flatnonzero(np.isin(np.asarray(result.mesh.regions),
                                                                           sorted(chosen))))
    volume, _ = _volumes(result)
    mesh_volume = float(volume[per_tet > 0].sum())
    total = float((per_tet * volume).sum())
    cx = result.built.complex
    exact = sum(cx.volume_of_region(r) for r in names) * 1e-36             # pm^3 -> m^3
    record_property("mesh_rel", abs(total - q * mesh_volume) / (q * mesh_volume))
    record_property("exact_rel", abs(total - q * exact) / (q * exact))
    assert abs(total - q * mesh_volume) <= 1e-12 * q * mesh_volume
    assert abs(total - q * exact) <= 1e-12 * q * exact


# ----------------------------------------------------------------------------- R5

COVER = {"name": "lid", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 1, "zmax": 1.5,
         "material": "cu"}
#: a box whose id is a region of another feature: "core" is the middle layer's region (the id differs
#: from the name, so the contract's rule on a region equal to a feature's name does not apply)
CORE_BOX = {"name": "core box", "id": "core", "type": "box", "xmin": 1, "xmax": 2, "ymin": 1, "ymax": 2, "zmin": 0, "zmax": 1,
            "region": "chip", "material": "cu"}
R5 = {
    "an unknown key": (e1({"nope": Q}, features=[HEATER]), "physics.heat.heat_source_density.nope",
                       "physics.heat.heat_source_density.nope: no meshed region of that name; expected one of "
                       "core, hot, lower, upper (E-SELECTION-UNKNOWN)"),
    "an ambiguous key": (e1({"core": Q}, features=[CORE_BOX]), "physics.heat.heat_source_density.core",
                         "physics.heat.heat_source_density.core: 'core' is both a region and a feature "
                         "(E-SELECTION-UNKNOWN)"),
    "two keys on one region": (e1({"heater": Q, "hot": Q}, features=[HEATER]), "physics.heat.heat_source_density.hot",
                               "physics.heat.heat_source_density.hot: 'heater' and 'hot' select the same region "
                               "'hot'; give each region one source (E-SELECTION-UNKNOWN)"),
    "a fully covered feature": (e1({"heater": Q}, features=[HEATER, COVER]), "physics.heat.heat_source_density.heater",
                                "physics.heat.heat_source_density.heater: 'heater' selects no meshed cell: later "
                                "features cover it, or it is void (E-SELECTION-UNKNOWN)"),
}


@pytest.mark.parametrize("kind", ["steady", "transient"])
@pytest.mark.parametrize("case", list(R5))
def test_r5_refusals_by_code_path_and_words(case, kind, monkeypatch):
    doc, path, words = R5[case]
    err = _refusal(doc if kind == "steady" else _transient(doc), monkeypatch)
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", path)
    assert str(err) == words


# ----------------------------------------------------------------------------- R6

def test_r6_the_transient_long_time_state_is_the_steady_one_with_a_layer_region():
    steady_doc = _card1({"Si_top": "1e12 W/m^3"}, top={"material": "Si", "region": "Si_top"})
    times = [0.0] + np.geomspace(1e-6, 10.0, 199).tolist()
    times[-1] = 10.0
    transient_doc = copy.deepcopy(steady_doc)
    for m, c in {"Si": "1.66e6 J/(m^3 K)", "SiO2": "1.75e6 J/(m^3 K)", "Cu": "3.45e6 J/(m^3 K)"}.items():
        transient_doc["materials"][m]["volumetric_heat_capacity"] = c
    transient_doc["physics"]["heat"].update({"type": "thermal.transient3d", "initial_temperature": "300 K"})
    transient_doc["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    steady, transient = _run(steady_doc), _run(transient_doc)
    assert np.array_equal(transient.mesh.nodes, steady.mesh.nodes)
    error = float(np.max(np.abs(transient.temperature[-1] - steady.temperature)))
    print(f"R6: max |T(10 s) - T_steady| = {error:.3e} K")
    assert error <= 1e-6


# ----------------------------------------------------------------------------- the selection limit, pinned

def test_a_named_selection_that_splits_a_merged_region_is_chosen_by_centroid_today(record_property):
    """Not changed here (geometry_engine3d.md, Limits). The selection's tetrahedra are those whose
    centroid lies in the box, 165 at 0.8 mm, 36 of them straddling its sides; their volume exceeds the
    box's by 5.03e-2 relative. A conforming mesh would change these numbers (old -> new)."""
    from simcase.geometry_engine3d import build_mesh3d
    built = build_mesh3d(e1({"lower": Q}, features=[PATCH], selections={"part": {"region": {"feature": "patch"}}}))
    kind, tets = built.selections["part"]
    nodes, tet_nodes = np.asarray(built.mesh.nodes), np.asarray(built.mesh.tets)
    c = nodes[tet_nodes[tets]]
    mm, eps = 1e-3, 1e-15
    inside = ((c[..., 0] >= 1 * mm - eps) & (c[..., 0] <= 3 * mm + eps) & (c[..., 1] >= 2 * mm - eps)
              & (c[..., 1] <= 5 * mm + eps) & (c[..., 2] >= 1.5 * mm - eps)).all(axis=1)
    e = c[:, 1:] - c[:, :1]
    volume = float(np.abs(np.einsum("ij,ij->i", e[:, 0], np.cross(e[:, 1], e[:, 2]))).sum() / 6)
    rel = volume / (2 * mm * 3 * mm * 1 * mm) - 1
    record_property("volume_rel", rel)
    assert kind == "region"
    assert (len(tets), int((~inside).sum())) == (165, 36)
    assert abs(rel - 5.0314835081e-2) <= 1e-9
