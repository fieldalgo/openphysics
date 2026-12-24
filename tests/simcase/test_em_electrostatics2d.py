# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.electrostatics2d``: conductors at fixed potentials in linear dielectrics on 2D material regions.

The physics of the solve is galerkin's (``tests/galerkin/test_electrostatics*.py``); these are checks of the
document route. Registered before the implementation, never loosened:

- E1: the shipped two-layer capacitor (planar) and coax (axisymmetric) documents run through ``run`` give the
  potential, element fields and conductor charges, bit for bit (SHA-256), of a direct galerkin call on the mesh
  ``run`` handed to it, with arguments this test builds itself.
- E2: closed forms P1 holds exactly, to 1e-10 of their scales: a two-layer planar parallel plate (nodal
  potential, charge per depth, energy, depth totals); the corner rule on a square with ``left`` and ``bottom``
  written in both orders.
- E3: the axisymmetric coaxial capacitor against Q = 2 pi eps0 eps_r L V0 / ln(b/a): at h = 0.05 mm
  |dQ|/Q <= 1e-3 and max nodal |V - V_exact| <= 1e-3 V0; observed order of |dQ| over 0.2, 0.1, 0.05 mm >= 1.8.
- E4: refusals by code and path, the engine not called.
- E5: save() writes the four files and refuses a second save into the same directory.
"""

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.electrostatics  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SHIPPED = ("em_electrostatics_two_layer_capacitor", "em_electrostatics_coax_axisymmetric")


def shipped(name):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = False
    return doc


def es_doc(domain, potentials, *, dimension="2d", size="0.25 mm", features=(), materials=None, background="air",
           depth="1 m"):
    comp = {"dimension": dimension, "length_unit": "mm",
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)), "background": {"material": background}}
    if dimension == "2d" and depth is not None:
        comp["depth"] = depth
    if features:
        comp["features"] = list(features)
    return {"openphysics": "0.3", "name": "es", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials if materials is not None else {"air": {"relative_permittivity": 1}},
            "physics": {"e": {"type": "em.electrostatics2d", "prescribed_electric_potential": potentials}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def spy_on(monkeypatch):
    calls = []
    original = galerkin.electrostatics.solve_electrostatics

    def spy(mesh, **kwargs):
        calls.append((mesh, kwargs))
        return original(mesh, **kwargs)
    monkeypatch.setattr(galerkin.electrostatics, "solve_electrostatics", spy)
    return calls


# ----------------------------------------------------------------------------- E1

def own_arguments(doc, mesh):
    """This test's arguments, written apart from simcase's: each region's eps_r from the document's own JSON,
    each named boundary's edge nodes, the first written name keeping a shared node."""
    comp = next(iter(doc["geometry"]["components"].values()))
    materials = doc["materials"]
    region_material = {"background": comp["background"]["material"]}
    for f in comp.get("features", []):
        region_material[f["name"]] = f["material"]
    eps = {r: float(materials[region_material[r]].get("relative_permittivity", 1)) for r in mesh.region_names}
    held, conductors = set(), {}
    for tag, text in next(iter(doc["physics"].values()))["prescribed_electric_potential"].items():
        value, unit = text.split()
        assert unit == "V"
        nodes = sorted(set(np.asarray(mesh.boundary_edges[tag]).ravel().tolist()) - held)
        held.update(nodes)
        conductors[tag] = (np.array(nodes, dtype=int), float(value))
    return {"relative_permittivity": eps, "conductors": conductors,
            "coordinate_system": "axisymmetric" if comp["dimension"] == "axisymmetric" else "cartesian"}


@pytest.mark.parametrize("name", SHIPPED)
def test_e1_bit_equal_to_a_direct_call(name, monkeypatch):
    calls = spy_on(monkeypatch)
    doc = shipped(name)
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, _kwargs), *checks = calls                      # the estimate of the mesh's error solves once for each conductor but one
    assert len(checks) == len(result.charge) - 1 and all(m is mesh for m, _ in checks)
    monkeypatch.undo()
    direct = galerkin.electrostatics.solve_electrostatics(mesh, **own_arguments(doc, mesh))
    s = result.solved
    for field in ("electric_potential", "electric_field", "electric_flux_density", "relative_permittivity"):
        assert sha(getattr(s, field)) == sha(getattr(direct, field)), field
    charges = direct.charge if result.axisymmetric else direct.charge_per_depth
    assert result.charge.keys() == charges.keys()
    assert sha(list(result.charge.values())) == sha(list(charges.values()))


# ----------------------------------------------------------------------------- E2

def test_e2_two_layer_parallel_plate_is_exact():
    W, d1, d2, V0, eps1, eps2, depth = 4e-3, 1e-3, 1e-3, 5.0, 4.4, 1.0, 1e-2
    doc = shipped("em_electrostatics_two_layer_capacitor")
    result = run(Document.from_dict(doc), verbose=False)
    q = V0 * W / (d1 / (epsilon_0 * eps1) + d2 / (epsilon_0 * eps2))
    v1 = q / W * d1 / (epsilon_0 * eps1)                    # potential at the interface y = d1
    y = result.node_coordinates[:, 1]
    exact = np.where(y <= d1, v1 * y / d1, v1 + (V0 - v1) * (y - d1) / d2)
    assert np.max(np.abs(result.electric_potential - exact)) <= 1e-10 * V0
    assert abs(result.charge["top"] - q) <= 1e-10 * q
    assert abs(result.charge["bottom"] + q) <= 1e-10 * q
    assert abs(result.stored_energy - q * V0 / 2) <= 1e-10 * q * V0 / 2
    s = result.summary()
    assert s["charge_per_depth"]["top"]["value"] == pytest.approx(q, rel=1e-10, abs=0)
    assert s["charge"]["top"]["value"] == pytest.approx(q * depth, rel=1e-10, abs=0)
    assert s["stored_energy"]["value"] == pytest.approx(q * V0 / 2 * depth, rel=1e-10, abs=0)
    assert s["corner_nodes_taken_from"] == {}


@pytest.mark.parametrize("first", ["left", "bottom"])
def test_e2_the_first_written_name_keeps_a_shared_corner(first):
    values = {"left": "2 V", "bottom": "0 V"}
    second = "bottom" if first == "left" else "left"
    doc = es_doc((0, 2, 0, 2), {first: values[first], second: values[second]}, size="0.5 mm")
    result = run(Document.from_dict(doc), verbose=False)
    corner = np.flatnonzero(np.all(result.node_coordinates == 0.0, axis=1))
    assert len(corner) == 1
    assert result.electric_potential[corner[0]] == float(values[first].split()[0])
    assert result.corner_nodes_taken_from == {second: {first: 1}}
    assert result.summary()["corner_nodes_taken_from"] == {second: {first: 1}}
    # every node of each name holds that name's value but the corner
    for tag in (first, second):
        nodes = np.unique(np.asarray(result.mesh.boundary_edges[tag]).ravel())
        nodes = nodes[nodes != corner[0]] if tag == second else nodes
        assert np.all(result.electric_potential[nodes] == float(values[tag].split()[0]))


# ----------------------------------------------------------------------------- E3

A, B, L, V0, EPS = 1.0, 2.0, 4.0, 1.0, 4.0       # mm, mm, mm, V, 1


def coax(size):
    return es_doc((A, B, 0, L), {"left": f"{V0} V", "right": "0 V"}, dimension="axisymmetric", size=size,
                  materials={"d": {"relative_permittivity": EPS}}, background="d")


def coax_errors(size):
    result = run(Document.from_dict(coax(size)), verbose=False)
    q = 2 * math.pi * epsilon_0 * EPS * L * 1e-3 * V0 / math.log(B / A)
    r = result.node_coordinates[:, 0]
    exact = V0 * np.log(B * 1e-3 / r) / math.log(B / A)
    return abs(result.charge["left"] - q) / q, float(np.max(np.abs(result.electric_potential - exact))) / V0


def test_e3_coaxial_capacitor_converges_to_the_closed_form():
    errors = {h: coax_errors(f"{h} mm") for h in (0.2, 0.1, 0.05)}
    dq, dv = errors[0.05]
    assert dq <= 1e-3, errors
    assert dv <= 1e-3, errors
    order = math.log(errors[0.1][0] / errors[0.05][0]) / math.log(2)
    assert order >= 1.8, errors


# ----------------------------------------------------------------------------- E4

def refused(doc, monkeypatch):
    calls = spy_on(monkeypatch)
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(doc), verbose=False)
    assert calls == []
    err = info.value
    found = [(d.code, d.path) for d in err.diagnostics] or [(err.code, err.path)]
    return found, str(err)


def base():
    return es_doc((0, 2, 0, 1), {"top": "1 V", "bottom": "0 V"}, size="0.5 mm")


def edited(change):
    doc = base()
    change(doc)
    return doc


CASES = {
    "no potential": (lambda d: d["physics"]["e"].update(prescribed_electric_potential={}),
                     "E-KEY-MISSING", "physics.e.prescribed_electric_potential"),
    "unknown boundary": (lambda d: d["physics"]["e"]["prescribed_electric_potential"].update(lid="1 V"),
                         "E-SELECTION-UNKNOWN", "physics.e.prescribed_electric_potential.lid"),
    "void background": (lambda d: d["geometry"]["components"]["c"]["background"].update(material=None),
                        "E-KEY-MISSING", "geometry.components.c.background.material"),
    "complex permittivity": (lambda d: d["materials"]["air"].update(relative_permittivity={"re": 2, "im": 0.1}),
                             "E-VALUE-FORM", "materials.air.relative_permittivity"),
    "negative permittivity": (lambda d: d["materials"]["air"].update(relative_permittivity=-2),
                              "E-DOMAIN", "materials.air.relative_permittivity"),
    "unknown material": (lambda d: d["geometry"]["components"]["c"]["background"].update(material="glass"),
                         "E-MATERIAL-UNKNOWN", "geometry.components.c.background.material"),
    "free charge": (lambda d: d["physics"]["e"].update(free_charge_density="1 C/m^3"),
                    "E-CONTRACT", "physics.e.free_charge_density"),
    "element order": (lambda d: d["physics"]["e"].update(element_order=2),
                      "E-CONTRACT", "physics.e.element_order"),
    "open boundary": (lambda d: d["physics"]["e"].update(open_boundary="right"),
                      "E-CONTRACT", "physics.e.open_boundary"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
    "study": (lambda d: d.update(study={"type": "sweep", "parameter": "x", "values": [1, 2]}), None, "study"),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_e4_refusals_by_code_and_path(case, monkeypatch):
    change, code, path = CASES[case]
    found, _text = refused(edited(change), monkeypatch)
    if code is None:
        assert any(p.startswith(path) for _c, p in found), found
    else:
        assert (code, path) in found, found


def test_e4_the_axis_is_not_a_boundary(monkeypatch):
    doc = es_doc((0, 2, 0, 1), {"axis": "1 V", "right": "0 V"}, dimension="axisymmetric", size="0.5 mm")
    found, text = refused(doc, monkeypatch)
    assert ("E-CONTRACT", "physics.e.prescribed_electric_potential.axis") in found
    assert "symmetry axis" in text


def test_e4_format_02_and_a_3d_component(monkeypatch):
    doc = base()
    doc["openphysics"] = "0.2"
    found, _ = refused(doc, monkeypatch)
    assert found
    doc = base()
    doc["geometry"]["components"]["c"]["dimension"] = "3d"
    found, _ = refused(doc, monkeypatch)
    assert any(p.startswith("geometry") for _c, p in found), found


def test_a_void_feature_is_an_electrode():
    # post hoc (not registered): the border of a void feature, "outer", held at a potential
    doc = es_doc((0, 4, 0, 4), {"bottom": "0 V", "outer": "1 V"}, size="0.5 mm",
                 features=[{"name": "hole", "type": "circle", "cx": 2, "cy": 2, "r": 0.5, "material": None}])
    result = run(Document.from_dict(doc), verbose=False)
    assert result.corner_nodes_taken_from == {}
    assert result.charge["outer"] > 0


# ----------------------------------------------------------------------------- E5

def test_e5_save_writes_the_result_and_refuses_a_second_save(tmp_path):
    doc = shipped("em_electrostatics_coax_axisymmetric")
    doc["results"]["save_fields"] = True
    result = run(Document.from_dict(doc), verbose=False)
    out = result.save(tmp_path / "o")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "em.electrostatics2d-result-v1"
    assert summary["field_layout"] == "em-electrostatics-axisymmetric-p1-v1"
    assert summary["charge"]["left"]["value"] == pytest.approx(result.charge["left"], rel=1e-15, abs=0)
    with np.load(out / "fields.npz") as f:
        assert sha(f["electric_potential"]) == sha(result.electric_potential)
    with pytest.raises(FileExistsError):
        result.save(out)


def test_json_round_trip_keeps_the_key_order_and_the_result():
    doc = es_doc((0, 2, 0, 2), {"left": "2 V", "bottom": "0 V"}, size="0.5 mm")
    again = json.loads(json.dumps(copy.deepcopy(doc)))
    a = run(Document.from_dict(doc), verbose=False)
    b = run(Document.from_dict(again), verbose=False)
    assert list(b.solver_arguments["conductors"]) == ["left", "bottom"]
    assert sha(a.electric_potential) == sha(b.electric_potential)
