# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.electrostatics3d``: conductors at fixed potentials in linear dielectrics on a 3d component, and their
capacitance matrix.

The physics of the solve is galerkin's (``tests/galerkin/test_electrostatics3d*.py``); these are checks of the
document route. Registered before the implementation and before any measurement, never loosened:

- ES3-1: the shipped layered plate (extrude route) and spherical capacitor (builder route) give the potential,
  element fields, eps_r, conductor charges, stored energy and capacitance matrix, bit for bit (SHA-256), of a
  direct galerkin call on the mesh ``run`` used, with arguments this test builds itself.
- ES3-2: a two-layer plate, exact in P1 (charge, balance, energy, nodal potential and the 1 x 1 matrix, 1e-10).
- ES3-3: concentric spheres (a = 0.5 m, b = 1.0 m, eps_r 1) on meshloom's nested spheres at h = 0.1, 0.07,
  0.05 m against C = 4 pi eps0 eps_r a b / (b - a): signed error > 0 at every size, order over the last two
  >= 1.8, finest error <= 2.5e-3, node counts those of galerkin's gate EC3, the solve's charge equal to C11
  (1e-10) and the two charges balanced (1e-10).
- ES3-4: refusals by code and path, the engine not called.
- ES3-5: save() writes the four files and refuses a second save into the same directory.
"""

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

import galerkin.electrostatics3d as es3  # noqa: E402
from refsol.electrostatics import concentric_sphere_capacitance, layered_plate_capacitance  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SHIPPED = ("em_electrostatics3d_layered_plate", "em_electrostatics3d_spherical_capacitor")


def shipped(name):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = False
    return doc


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def spy_on(monkeypatch):
    calls = []
    for name in ("solve_electrostatics_3d", "capacitance_matrix_3d"):
        original = getattr(es3, name)

        def spy(mesh, _original=original, _name=name, **kwargs):
            calls.append((_name, mesh, kwargs))
            return _original(mesh, **kwargs)
        monkeypatch.setattr(es3, name, spy)
    return calls


# ----------------------------------------------------------------------------- ES3-1

def _faces(mesh, tag):
    """The exterior faces a name selects, read here from the mesh itself: a tag, or the provenance parts of a
    feature id (the builder route's sphere surfaces)."""
    if tag in mesh.tagged_faces:
        return np.asarray(mesh.tagged_faces[tag]).reshape(-1, 3)
    parts = [np.asarray(f).reshape(-1, 3) for p, f in mesh.provenance_faces.items() if p.split(".", 1)[0] == tag]
    return np.concatenate(parts)


def own_arguments(doc, mesh):
    """This test's arguments, written apart from simcase's: each region's eps_r from the document's own JSON
    (regions named after the layers on the extrude route and after the features or the background otherwise),
    each named boundary's face nodes, the first written name keeping a shared node."""
    comp = next(iter(doc["geometry"]["components"].values()))
    materials = doc["materials"]
    region_material = {"background": comp["background"]["material"]}
    for f in comp.get("features", []):
        if f["type"] == "layers":
            region_material.update({lay["name"]: lay["material"] for lay in f["layers"]})
            region_material.update({lay["material"]: lay["material"] for lay in f["layers"]})
        else:
            region_material[f["name"]] = f["material"]
    eps = {r: float(materials[region_material[r]].get("relative_permittivity", 1)) for r in mesh.region_names}
    p = next(iter(doc["physics"].values()))
    held, conductors = set(), {}
    for tag, text in p["prescribed_electric_potential"].items():
        value, unit = text.split()
        assert unit == "V"
        nodes = sorted(set(_faces(mesh, tag).ravel().tolist()) - held)
        held.update(nodes)
        conductors[tag] = (np.array(nodes, dtype=np.int64), float(value))
    solve = {"relative_permittivity": eps, "conductors": conductors}
    matrix = None
    if "capacitance_matrix" in p:
        ground = p["capacitance_matrix"]["ground"]
        matrix = {"relative_permittivity": eps,
                  "conductors": {k: v[0] for k, v in conductors.items() if k not in ground},
                  "ground": np.concatenate([conductors[g][0] for g in ground])}
    return solve, matrix


@pytest.mark.parametrize("name", SHIPPED)
def test_es3_1_bit_equal_to_a_direct_call(name, monkeypatch):
    calls = spy_on(monkeypatch)
    doc = shipped(name)
    result = run(Document.from_dict(doc), verbose=False)
    # then the check of the mesh solves for all but one conductor alone
    alone = ["solve_electrostatics_3d"] * (len(doc["physics"][next(iter(doc["physics"]))]["prescribed_electric_potential"]) - 1)
    assert [c[0] for c in calls] == ["solve_electrostatics_3d", "capacitance_matrix_3d", *alone]
    mesh = calls[0][1]
    monkeypatch.undo()
    solve, matrix = own_arguments(doc, mesh)
    direct = es3.solve_electrostatics_3d(mesh, **solve)
    s = result.solved
    for field in ("electric_potential", "electric_field", "electric_flux_density", "relative_permittivity"):
        assert sha(getattr(s, field)) == sha(getattr(direct, field)), field
    assert list(result.charge) == list(direct.charge)
    assert sha(list(result.charge.values())) == sha([direct.charge[k] for k in result.charge])
    assert sha([result.stored_energy]) == sha([direct.stored_energy])
    assert sha(result.capacitance_matrix) == sha(es3.capacitance_matrix_3d(mesh, **matrix))


def test_a_document_with_a_capacitance_matrix_is_factored_once(monkeypatch):
    # the bits are ES3-1's; here only the number of factorizations
    from galerkin.core import solve as core_solve
    made, original = [], core_solve._superlu_factor

    def spy(matrix, dtype, **options):
        made.append(matrix.shape[0])
        return original(matrix, dtype, **options)
    monkeypatch.setattr(core_solve, "_superlu_factor", spy)
    run(Document.from_dict(shipped("em_electrostatics3d_layered_plate")), verbose=False)
    assert len(made) == 1


# ----------------------------------------------------------------------------- ES3-2

def test_es3_2_layered_plate_is_exact():
    lx = ly = 10e-3
    d1, d2, eps1, eps2, V0 = 1e-3, 2e-3, 2.0, 5.0, 1.0
    result = run(Document.from_dict(shipped("em_electrostatics3d_layered_plate")), verbose=False)
    C = layered_plate_capacitance(thickness=(d1, d2), relative_permittivity=(eps1, eps2), length=(lx, ly))
    assert C == pytest.approx(epsilon_0 * lx * ly / (d1 / eps1 + d2 / eps2), rel=1e-14, abs=0)
    q = C * V0
    assert abs(result.charge["z1"] - q) <= 1e-10 * q
    assert abs(result.charge["z0"] + result.charge["z1"]) <= 1e-10 * q
    assert abs(result.stored_energy - C * V0 ** 2 / 2) <= 1e-10 * C * V0 ** 2 / 2
    v1 = q / (epsilon_0 * lx * ly) * d1 / eps1                  # potential at the layer interface z = d1
    z = np.asarray(result.mesh.nodes)[:, 2]
    exact = np.where(z <= d1, v1 * z / d1, v1 + (V0 - v1) * (z - d1) / d2)
    assert np.max(np.abs(result.electric_potential - exact)) <= 1e-10 * V0
    assert result.capacitance_matrix.shape == (1, 1)
    assert abs(result.capacitance_matrix[0, 0] - C) <= 1e-10 * C
    s = result.summary()
    assert s["capacitance_conductors"] == ["z1"] and s["capacitance_ground"] == ["z0"]
    assert s["capacitance"]["unit"] == "F"


# ----------------------------------------------------------------------------- ES3-3

A, B = 0.5, 1.0
SIZES = (0.1, 0.07, 0.05)
#: the node counts of galerkin's gate EC3 on meshloom's nested spheres (docs/packages/galerkin/electrostatics_3d.md)
EC3_NODES = {0.1: 3701, 0.07: 9899, 0.05: 25882}


def spheres(size, eps=1.0):
    return {"openphysics": "0.3", "name": "spheres",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.5, "ymax": 1.5, "zmin": -1.5, "zmax": 1.5},
                "background": {"material": None},
                "features": [{"name": "shell", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": B, "material": "d"},
                             {"name": "core", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": A,
                              "material": None}]}}},
            "materials": {"d": {"relative_permittivity": eps}},
            "physics": {"e": {"type": "em.electrostatics3d",
                              "prescribed_electric_potential": {"core": "1 V", "shell": "0 V"},
                              "capacitance_matrix": {"ground": ["shell"]}}},
            "mesh": {"element_size": f"{size} m"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def sphere_case(size):
    result = run(Document.from_dict(spheres(size)), verbose=False)
    C = concentric_sphere_capacitance(position=(A, B), relative_permittivity=1.0)
    assert C == pytest.approx(4 * math.pi * epsilon_0 * A * B / (B - A), rel=1e-14, abs=0)
    c11 = float(result.capacitance_matrix[0, 0])
    q = result.charge
    assert abs(q["core"] - c11) <= 1e-10 * abs(c11)
    assert abs(q["core"] + q["shell"]) <= 1e-10 * abs(q["core"])
    return int(result.mesh.num_nodes), (c11 - C) / C


def test_es3_3_concentric_spheres_converge_to_the_closed_form():
    # the three sizes take 28.5 s locally (registered: marked slow only above 30 s)
    measured = {h: sphere_case(h) for h in SIZES}
    print("ES3-3 (h: nodes, signed relative error of C):", measured)
    assert {h: n for h, (n, _e) in measured.items()} == EC3_NODES
    errors = [measured[h][1] for h in SIZES]
    assert all(e > 0 for e in errors), errors
    order = math.log(errors[1] / errors[2]) / math.log(SIZES[1] / SIZES[2])
    assert order >= 1.8, (order, errors)
    assert errors[2] <= 2.5e-3, errors


# ----------------------------------------------------------------------------- ES3-4

def refused(doc, monkeypatch):
    calls = spy_on(monkeypatch)
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(doc), verbose=False)
    assert calls == []
    err = info.value
    found = [(d.code, d.path) for d in err.diagnostics] or [(err.code, err.path)]
    return found, str(err)


def base():
    doc = shipped("em_electrostatics3d_layered_plate")
    doc["mesh"]["element_size"] = "1 mm"
    return doc


def edited(change):
    doc = base()
    change(doc)
    return doc


def _entry(d):
    return d["physics"]["field"]


CASES = {
    "format 0.2": (lambda d: d.update(openphysics="0.2"), "E-FORMAT", "openphysics"),
    "2d component": (lambda d: d["geometry"]["components"]["capacitor"].update(dimension="2d"),
                     "E-CONTRACT", "geometry.components.capacitor.dimension"),
    "no potential": (lambda d: _entry(d).update(prescribed_electric_potential={}),
                     "E-KEY-MISSING", "physics.field.prescribed_electric_potential"),
    "unknown boundary": (lambda d: _entry(d)["prescribed_electric_potential"].update(lid="1 V"),
                         "E-SELECTION-UNKNOWN", "physics.field.prescribed_electric_potential.lid"),
    "complex permittivity": (lambda d: d["materials"]["film"].update(relative_permittivity={"re": 2, "im": 0.1}),
                             "E-VALUE-FORM", "materials.film.relative_permittivity"),
    "negative permittivity": (lambda d: d["materials"]["film"].update(relative_permittivity=-2),
                              "E-DOMAIN", "materials.film.relative_permittivity"),
    "free charge": (lambda d: _entry(d).update(free_charge_density="1 C/m^3"),
                    "E-CONTRACT", "physics.field.free_charge_density"),
    "element order": (lambda d: _entry(d).update(element_order=2), "E-CONTRACT", "physics.field.element_order"),
    "open boundary": (lambda d: _entry(d).update(open_boundary="z1"), "E-CONTRACT", "physics.field.open_boundary"),
    "plane": (lambda d: _entry(d).update(plane="z0"), "E-CONTRACT", "physics.field.plane"),
    "reference potential": (lambda d: _entry(d).update(reference_electric_potential="0 V"),
                            "E-CONTRACT", "physics.field.reference_electric_potential"),
    "ground not a conductor": (lambda d: _entry(d)["capacitance_matrix"].update(ground=["left"]),
                               "E-CONTRACT", "physics.field.capacitance_matrix.ground[0]"),
    "ground leaves no conductor": (lambda d: _entry(d)["capacitance_matrix"].update(ground=["z0", "z1"]),
                                   "E-CONTRACT", "physics.field.capacitance_matrix.ground"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
    "study": (lambda d: d.update(study={"type": "sweep", "parameter": "x", "values": [1, 2]}), None, "study"),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_es3_4_refusals_by_code_and_path(case, monkeypatch):
    change, code, path = CASES[case]
    found, _text = refused(edited(change), monkeypatch)
    if code is None:
        assert any(p.startswith(path) for _c, p in found), found
    else:
        assert (code, path) in found, found


# ----------------------------------------------------------------------------- ES3-5

def test_es3_5_save_writes_the_result_and_refuses_a_second_save(tmp_path):
    doc = shipped("em_electrostatics3d_layered_plate")
    doc["results"]["save_fields"] = True
    result = run(Document.from_dict(doc), verbose=False)
    out = result.save(tmp_path / "o")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "em.electrostatics3d-result-v1"
    assert summary["field_layout"] == "em-electrostatics3d-p1-node-tet-regions-v1"
    assert summary["charge"]["z1"] == {"value": result.charge["z1"], "unit": "C"}
    assert summary["stored_energy"]["unit"] == "J"
    with np.load(out / "fields.npz") as f:
        assert sha(f["electric_potential"]) == sha(result.electric_potential)
        assert f["electric_field"].shape == (result.mesh.num_tets, 3)
        assert sha(f["capacitance"]) == sha(result.capacitance_matrix)
    with pytest.raises(FileExistsError):
        result.save(out)
