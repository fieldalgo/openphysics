# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.magnetostatics2d``: conductors carrying steady currents in linear magnetic media on 2D material regions.

The physics of the solve is galerkin's (``tests/galerkin/test_magnetostatics*.py``); these are checks of the
document route. Registered before the implementation, never loosened:

- M1: the shipped busbar pair (planar) and solenoid (axisymmetric) documents run through ``run`` give A, B, H
  and the flux linkages, bit for bit (SHA-256), of a direct galerkin call on the mesh ``run`` handed to it, with
  arguments this test builds itself.
- M2: closed forms P1 holds exactly, to 1e-10 of their scales: a planar uniform field (left A = 0, right
  A = A0, top and bottom natural) with B = (0, -A0/W) and energy B^2 W H / (2 mu0 mu_r); the same with two
  permeability layers along x (H_y continuous).
- M3: the axisymmetric long solenoid (shell a = 2 mm < r < b = 2.5 mm, L = 10 mm, I = 1 A, domain r <= 4 mm,
  all exterior boundaries natural): at h = 0.05 mm the mean B_z over triangles with centroid r < a within
  1e-3 of mu0 I / L, the flux linkage within 1e-3 of its closed form (scipy quad); observed order of the
  flux-linkage error over h = 0.2, 0.1, 0.05 mm >= 1.8.
- M4: refusals by code and path, the engine not called.
- M5: save() writes the four files and refuses a second save into the same directory.
"""

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.magnetostatics  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SHIPPED = ("em_magnetostatics_busbar_pair", "em_magnetostatics_solenoid_axisymmetric")
KEY = "prescribed_magnetic_vector_potential"


def shipped(name):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = False
    return doc


def ms_doc(domain, *, prescribed=None, conductors=None, dimension="2d", size="0.5 mm", features=(),
           materials=None, background="air", depth="1 m"):
    comp = {"dimension": dimension, "length_unit": "mm",
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)), "background": {"material": background}}
    if dimension == "2d" and depth is not None:
        comp["depth"] = depth
    if features:
        comp["features"] = list(features)
    p = {"type": "em.magnetostatics2d"}
    if conductors is not None:
        p["conductors"] = conductors
    if prescribed is not None:
        p[KEY] = prescribed
    return {"openphysics": "0.3", "name": "ms", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials if materials is not None else {"air": {"relative_permeability": 1}},
            "physics": {"m": p}, "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def spy_on(monkeypatch):
    calls = []
    original = galerkin.magnetostatics.solve_magnetostatics

    def spy(mesh, **kwargs):
        calls.append((mesh, kwargs))
        return original(mesh, **kwargs)
    monkeypatch.setattr(galerkin.magnetostatics, "solve_magnetostatics", spy)
    return calls


# ----------------------------------------------------------------------------- M1

UNITS = {"A": 1.0, "Wb/m": 1.0}


def number(text):
    value, unit = text.split()
    return float(value) * UNITS[unit]


def own_arguments(doc, mesh):
    """This test's arguments, written apart from simcase's: each region's mu_r from the document's own JSON, the
    conductors as (region, current), and each prescribed name's value; a node an earlier name holds keeps that
    name's value (a callback by coordinates)."""
    comp = next(iter(doc["geometry"]["components"].values()))
    materials = doc["materials"]
    region_material = {"background": comp["background"]["material"]}
    for f in comp.get("features", []):
        region_material[f["name"]] = f["material"]
    mu = {r: float(materials[region_material[r]].get("relative_permeability", 1)) for r in mesh.region_names}
    p = next(iter(doc["physics"].values()))
    conductors = {c: (spec["region"], number(spec["current"])) for c, spec in (p.get("conductors") or {}).items()}
    nodes = np.asarray(mesh.nodes, dtype=float)
    first, prescribed = {}, {}
    for tag, text in (p.get(KEY) or {}).items():
        value = number(text)
        ids = sorted(set(np.asarray(mesh.boundary_edges[tag]).ravel().tolist()))
        shared = {tuple(nodes[i]): first[i] for i in ids if i in first}
        if shared:
            def callback(x, y, value=value, shared=shared):
                xs, ys = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
                return np.array([shared.get((float(a), float(b)), value) for a, b in zip(xs.ravel(), ys.ravel())]
                                ).reshape(xs.shape)
            prescribed[tag] = callback
        else:
            prescribed[tag] = value
        for i in ids:
            first.setdefault(i, value)
    return {"relative_permeability": mu, "conductors": conductors or None,
            "prescribed_magnetic_vector_potential": prescribed or None,
            "coordinate_system": "axisymmetric" if comp["dimension"] == "axisymmetric" else "cartesian"}


@pytest.mark.parametrize("name", SHIPPED)
def test_m1_bit_equal_to_a_direct_call(name, monkeypatch):
    calls = spy_on(monkeypatch)
    doc = shipped(name)
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, _kwargs), *checks = calls                      # the estimate of the mesh's error solves once for each conductor
    assert len(checks) == len(result.flux_linkage) and all(m is mesh for m, _ in checks)
    monkeypatch.undo()
    direct = galerkin.magnetostatics.solve_magnetostatics(mesh, **own_arguments(doc, mesh))
    s = result.solved
    for field in ("magnetic_vector_potential", "magnetic_flux_density", "magnetic_field", "relative_permeability",
                  "current_density"):
        assert sha(getattr(s, field)) == sha(getattr(direct, field)), field
    linkage = direct.flux_linkage if result.axisymmetric else direct.flux_linkage_per_depth
    assert result.flux_linkage.keys() == linkage.keys()
    assert sha(list(result.flux_linkage.values())) == sha(list(linkage.values()))


# ----------------------------------------------------------------------------- M2

def test_m2_uniform_field_is_exact():
    W, H, A0, mu_r = 4e-3, 2e-3, 1e-6, 3.0
    doc = ms_doc((0, 4, 0, 2), prescribed={"left": "0 Wb/m", "right": f"{A0!r} Wb/m"},
                 materials={"iron": {"relative_permeability": mu_r}}, background="iron", depth="5 mm")
    result = run(Document.from_dict(doc), verbose=False)
    x = result.node_coordinates[:, 0]
    assert np.max(np.abs(result.magnetic_vector_potential - A0 * x / W)) <= 1e-10 * A0
    b = result.magnetic_flux_density
    assert np.max(np.abs(b[:, 0])) <= 1e-10 * A0 / W
    assert np.max(np.abs(b[:, 1] + A0 / W)) <= 1e-10 * A0 / W
    energy = (A0 / W) ** 2 * W * H / (2 * mu_0 * mu_r)
    assert abs(result.magnetic_energy - energy) <= 1e-10 * energy
    s = result.summary()
    assert s["magnetic_energy"]["value"] == pytest.approx(energy * 5e-3, rel=1e-10, abs=0)


def test_m2_two_permeability_layers_are_exact():
    A0, mu1, mu2 = 1e-6, 1.0, 5.0
    w1, w2, height = 2e-3, 2e-3, 2e-3
    doc = ms_doc((0, 4, 0, 2), prescribed={"left": "0 Wb/m", "right": f"{A0!r} Wb/m"},
                 materials={"air": {"relative_permeability": mu1}, "core": {"relative_permeability": mu2}},
                 features=[{"name": "core", "type": "rect", "x": 2, "y": 0, "w": 2, "h": 2, "material": "core"}])
    result = run(Document.from_dict(doc), verbose=False)
    h_y = -A0 / (mu_0 * (mu1 * w1 + mu2 * w2))                       # H_y, the same in both layers
    x = result.node_coordinates[:, 0]
    exact = np.where(x <= w1, -mu_0 * mu1 * h_y * x, -mu_0 * mu1 * h_y * w1 - mu_0 * mu2 * h_y * (x - w1))
    assert np.max(np.abs(result.magnetic_vector_potential - exact)) <= 1e-10 * A0
    assert np.max(np.abs(result.magnetic_field[:, 1] - h_y)) <= 1e-10 * abs(h_y)
    energy = 0.5 * mu_0 * h_y ** 2 * (mu1 * w1 + mu2 * w2) * height
    assert abs(result.magnetic_energy - energy) <= 1e-10 * energy


@pytest.mark.parametrize("first", ["left", "bottom"])
def test_m2_the_first_written_name_keeps_a_shared_corner(first):
    values = {"left": "0 Wb/m", "bottom": "1e-6 Wb/m"}
    second = "bottom" if first == "left" else "left"
    doc = ms_doc((0, 2, 0, 2), prescribed={first: values[first], second: values[second]})
    result = run(Document.from_dict(doc), verbose=False)
    corner = np.flatnonzero(np.all(result.node_coordinates == 0.0, axis=1))
    assert len(corner) == 1
    assert result.magnetic_vector_potential[corner[0]] == number(values[first])
    assert result.corner_nodes_taken_from == {second: {first: 1}}


# ----------------------------------------------------------------------------- M3

RA, RB, LZ, RMAX, I = 2.0, 2.5, 10.0, 4.0, 1.0                     # mm, mm, mm, mm, A


def solenoid(size):
    return ms_doc((0, RMAX, 0, LZ), conductors={"winding": {"region": "winding", "current": f"{I} A"}},
                  dimension="axisymmetric", size=size,
                  features=[{"name": "winding", "type": "rect", "x": RA, "y": 0, "w": RB - RA, "h": LZ,
                             "material": "air"}])


def solenoid_closed_form():
    a, b, length = RA * 1e-3, RB * 1e-3, LZ * 1e-3
    j = I / ((b - a) * length)

    def field(s):                       # B_z of the infinite solenoid
        return mu_0 * j * (b - a) if s <= a else (mu_0 * j * (b - s) if s <= b else 0.0)

    def inner(r):                       # int_0^r B(s) s ds = r A_phi(r)
        return quad(lambda s: field(s) * s, 0.0, r, points=[a] if r > a else None, epsabs=0, epsrel=1e-13)[0]
    linkage = 2 * math.pi / (b - a) * quad(inner, a, b, epsabs=0, epsrel=1e-12)[0]
    return mu_0 * I / length, linkage


def solenoid_errors(size, closed=solenoid_closed_form()):
    b0, linkage = closed
    result = run(Document.from_dict(solenoid(size)), verbose=False)
    t = np.asarray(result.mesh.triangles)
    r = result.node_coordinates[t, 0].mean(axis=1)
    inside = r < RA * 1e-3
    mean_bz = float(np.mean(result.magnetic_flux_density[inside, 1]))
    return abs(mean_bz - b0) / b0, abs(result.flux_linkage["winding"] - linkage) / linkage


def test_m3_long_solenoid_converges_to_the_closed_form():
    errors = {h: solenoid_errors(f"{h} mm") for h in (0.2, 0.1, 0.05)}
    db, dl = errors[0.05]
    assert db <= 1e-3, errors
    assert dl <= 1e-3, errors
    order = math.log(errors[0.1][1] / errors[0.05][1]) / math.log(2)
    assert order >= 1.8, errors


# ----------------------------------------------------------------------------- M4

def refused(doc, monkeypatch):
    calls = spy_on(monkeypatch)
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(doc), verbose=False)
    assert calls == []
    err = info.value
    return [(d.code, d.path) for d in err.diagnostics] or [(err.code, err.path)], str(err)


def base():
    return ms_doc((0, 4, 0, 2), prescribed={"left": "0 Wb/m"},
                  conductors={"bar": {"region": "bar", "current": "1 A"}},
                  materials={"air": {"relative_permeability": 1}, "cu": {"relative_permeability": 1}},
                  features=[{"name": "bar", "type": "rect", "x": 1, "y": 0.5, "w": 1, "h": 1, "material": "cu"}])


def edited(change):
    doc = base()
    change(doc)
    return doc


def _p(d):
    return d["physics"]["m"]


CASES = {
    "planar without a prescribed boundary": (lambda d: _p(d).pop(KEY), "E-KEY-MISSING", f"physics.m.{KEY}"),
    "unknown boundary": (lambda d: _p(d)[KEY].update(lid="0 Wb/m"), "E-SELECTION-UNKNOWN", f"physics.m.{KEY}.lid"),
    "unknown conductor region": (lambda d: _p(d)["conductors"]["bar"].update(region="coil"),
                                 "E-SELECTION-UNKNOWN", "physics.m.conductors.bar.region"),
    "shared conductor region": (lambda d: _p(d)["conductors"].update(again={"region": "bar", "current": "1 A"}),
                                "E-CONTRACT", "physics.m.conductors.again.region"),
    "void background": (lambda d: d["geometry"]["components"]["c"]["background"].update(material=None),
                        "E-KEY-MISSING", "geometry.components.c.background.material"),
    "complex permeability": (lambda d: d["materials"]["cu"].update(relative_permeability={"re": 2, "im": 0.1}),
                             "E-VALUE-FORM", "materials.cu.relative_permeability"),
    "negative permeability": (lambda d: d["materials"]["cu"].update(relative_permeability=-2),
                              "E-DOMAIN", "materials.cu.relative_permeability"),
    "current density": (lambda d: _p(d).update(current_density="1 A/m^2"), "E-CONTRACT",
                        "physics.m.current_density"),
    "magnetic material": (lambda d: _p(d).update(magnetic_material={}), "E-CONTRACT", "physics.m.magnetic_material"),
    "permanent magnet": (lambda d: _p(d).update(permanent_magnet={}), "E-CONTRACT", "physics.m.permanent_magnet"),
    "element order": (lambda d: _p(d).update(element_order=2), "E-CONTRACT", "physics.m.element_order"),
    "reference potential": (lambda d: _p(d).update(reference_magnetic_vector_potential={}), "E-CONTRACT",
                            "physics.m.reference_magnetic_vector_potential"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_m4_refusals_by_code_and_path(case, monkeypatch):
    change, code, path = CASES[case]
    found, _text = refused(edited(change), monkeypatch)
    assert (code, path) in found, found


def test_m4_the_axis_is_not_a_boundary(monkeypatch):
    doc = solenoid("0.5 mm")
    doc["physics"]["m"][KEY] = {"axis": "0 Wb/m"}
    found, text = refused(doc, monkeypatch)
    assert ("E-CONTRACT", f"physics.m.{KEY}.axis") in found
    assert "symmetry axis" in text


def test_m4_format_02_and_a_3d_component(monkeypatch):
    doc = base()
    doc["openphysics"] = "0.2"
    found, _ = refused(doc, monkeypatch)
    assert found
    doc = base()
    doc["geometry"]["components"]["c"]["dimension"] = "3d"
    found, _ = refused(doc, monkeypatch)
    assert any(p.startswith("geometry") for _c, p in found), found


def test_an_axisymmetric_document_needs_no_prescribed_boundary():
    # the axis A_phi = 0 is the gauge; every exterior boundary is natural and reported
    doc = Document.from_dict(solenoid("0.5 mm"))
    assert sorted(d.path for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY") == [
        f"physics.m.{KEY}.bottom", f"physics.m.{KEY}.right", f"physics.m.{KEY}.top"]


# ----------------------------------------------------------------------------- M5

def test_m5_save_writes_the_result_and_refuses_a_second_save(tmp_path):
    doc = shipped("em_magnetostatics_busbar_pair")
    doc["results"]["save_fields"] = True
    result = run(Document.from_dict(doc), verbose=False)
    out = result.save(tmp_path / "o")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "em.magnetostatics2d-result-v1"
    assert summary["field_layout"] == "em-magnetostatics2d-p1-v1"
    assert summary["flux_linkage"]["go"]["value"] == pytest.approx(result.flux_linkage["go"] * 0.1, rel=1e-15)
    with np.load(out / "fields.npz") as f:
        assert sha(f["magnetic_vector_potential"]) == sha(result.magnetic_vector_potential)
    with pytest.raises(FileExistsError):
        result.save(out)


def test_json_round_trip_keeps_the_key_order_and_the_result():
    doc = ms_doc((0, 2, 0, 2), prescribed={"left": "0 Wb/m", "bottom": "1e-6 Wb/m"})
    again = json.loads(json.dumps(copy.deepcopy(doc)))
    a = run(Document.from_dict(doc), verbose=False)
    b = run(Document.from_dict(again), verbose=False)
    assert list(b.solver_arguments["prescribed_magnetic_vector_potential"]) == ["left", "bottom"]
    assert sha(a.magnetic_vector_potential) == sha(b.magnetic_vector_potential)


def valve(gap):
    """A solenoid valve: a frame, a winding of 500 ampere-turns and a plunger with 0.5 mm of clearance in its guide."""
    def part(name, x, y, w, h, material):
        return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material}
    return {"openphysics": "0.3", "name": "valve", "geometry": {"version": 1, "components": {"valve": {
        "dimension": "axisymmetric", "length_unit": "mm", "background": {"material": "air"},
        "domain": {"xmin": 0, "xmax": 40, "ymin": -16, "ymax": 70}, "features": [
            part("frame", 0, 10, 16, 34, "iron"), part("window", 5, 14, 8, 26, "air"), part("winding", 6, 15, 6, 24, "air"),
            part("bore", 0, 25, 5.5, 19, "air"), part("plunger", 0, 25 + gap, 5, 30, "iron")]}}},
        "materials": {"air": {"relative_permeability": 1}, "iron": {"relative_permeability": 2000}},
        "physics": {"field": {"type": "em.magnetostatics2d", "conductors": {"coil": {"region": "winding", "current": "500 A"}}}},
        "mesh": {"element_size": "0.5 mm"}}


def test_the_pull_of_a_valve_by_the_shell_and_by_energy():
    """The recipe of the page: a shell as thick as the clearance, and the change of the energy with the gap at one current."""
    small, middle, large = (run(Document.from_dict(valve(gap)), verbose=False) for gap in (1.9, 2.0, 2.1))
    pull = middle.solved.magnetic_force(body="plunger", thickness=0.5e-3).force
    assert pull[0] == 0 and pull[1] == pytest.approx((large.magnetic_energy - small.magnetic_energy) / 0.2e-3, rel=0.01)
    area = np.pi * 5e-3 ** 2
    reluctance = 2e-3 / (mu_0 * area) + np.log(1.1) / (mu_0 * 2 * np.pi * 4e-3)      # the gap and the guide, no fringing
    assert 1.0 < -pull[1] / ((500 / reluctance) ** 2 / (2 * mu_0 * area)) < 1.4


def test_the_two_kinds_of_side_bracket_an_open_coil():
    """The table of the page: flux walls give too little energy, natural sides too much, and both close in on one value."""
    found = {}
    for size in (16, 40):
        for walls in (True, False):
            tree = valve(2.0)
            block = tree["geometry"]["components"]["valve"]
            block["domain"] = {"xmin": 0, "xmax": size, "ymin": 27 - size, "ymax": 27 + size}
            block["features"] = [f for f in block["features"] if f["name"] == "winding"]
            tree["mesh"]["element_size"] = "1 mm"
            if walls:
                tree["physics"]["field"]["prescribed_magnetic_vector_potential"] = dict.fromkeys(("right", "bottom", "top"), "0 Wb/m")
            found[size, walls] = 2e3 * run(Document.from_dict(tree), verbose=False).magnetic_energy        # mH at 1 A
    assert [found[k] for k in ((16, True), (40, True), (40, False), (16, False))] == pytest.approx([1.271, 1.857, 1.920, 2.223], rel=1e-3)
    assert found[16, True] < found[40, True] < 1.900 < found[40, False] < found[16, False]
