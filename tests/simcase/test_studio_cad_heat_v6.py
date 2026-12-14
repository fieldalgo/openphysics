# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The steady heat solve of CAD document version 6 (cad_document_v6.md section 9) on hand-built PLCs
(tests/simcase/lib/cad_plc_v2.py), with the worker's --plc replay replaced by them.

Expected values are closed forms: layers in series (fixed, convection and flux ends) and a slab with
a uniform source. P1 tetrahedra reproduce a field linear in each layer exactly, and the quadratic
field of the source at its nodes (the 1D P1 solution is nodally exact), so the rates agree to the
solver's precision."""
import copy
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_plc_v2 import hollow_box, parallelepiped, single_box, stacked  # noqa: E402

from simcase.studio import cad_heat, cad_mesh  # noqa: E402

TIGHT = 1e-9


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def plc(monkeypatch):
    """Replace the worker's replay by a hand-built reply; each test sets ``plc.solid``."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled meshloom kernel required")
    pytest.importorskip("galerkin")

    class Holder:
        solid = None
    holder = Holder()
    monkeypatch.setattr(cad_mesh.cad_replay, "replay", lambda doc, for_mesh=False, **kw: copy.deepcopy(holder.solid))
    cad_mesh._cache.clear()
    return holder


def doc6(materials, bodies, conditions, interfaces=()):
    return dict(format="openphysics-cad", version=6, name="Part", unit="mm", next_id=30, workplanes=[], commands=[],
                materials=[dict(id=m, name=m, thermal_conductivity=k) for m, k in materials.items()],
                bodies=bodies, interfaces=list(interfaces), conditions=conditions)


def cond(i, kind, faces, **values):
    return dict(id=f"bc{i}", kind=kind, **values, faces=faces, unresolved=[])


def run(doc, h=1.0, **kw):
    return cad_heat.run(doc, h_mm=h, jobs=Jobs(), **kw)


def two_layers(**conditions_of):
    """A: 10 x 10 x 5 mm, k = 10, under B: 10 x 10 x 3 mm, k = 1, B covering A's top."""
    return doc6({"steel": 10, "ins": 1}, [dict(body="A", material="steel"), dict(body="B", material="ins")],
                conditions_of["conditions"], conditions_of.get("interfaces", ()))


def test_layers_in_series_with_fixed_ends(plc):
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = two_layers(conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                                 cond(2, "fixed_temperature", ["B/box/top"], kelvin=400)])
    reply = run(doc)
    assert reply["ok"], reply
    v = reply["record"]["values"]
    rate = 100 / (0.005 / 10 + 0.003 / 1) * 1e-4                  # W through 1 cm²
    assert v["outward_w"]["A/box/bottom"] == pytest.approx(rate, rel=TIGHT)
    assert v["outward_w"]["B/box/top"] == pytest.approx(-rate, rel=TIGHT)
    # every exposed face with a reference is listed; the sides are insulated (0 W)
    assert set(v["outward_w"]) == {f"{b}/box/{n}" for b in "AB" for n in ("bottom", "top", "front", "right", "back", "left")} \
        - {"A/box/top", "B/box/bottom"}
    assert all(v["outward_w"][f"A/box/{n}"] == 0 for n in ("front", "right", "back", "left"))
    assert v["conditions_w"] == pytest.approx({"bc1": rate, "bc2": -rate}, rel=TIGHT)
    assert v["interfaces"] == {"~A|B": dict(w=pytest.approx(-rate, rel=TIGHT), area_mm2=100.0, state="bonded")}
    interface_k = 300 + rate * 0.005 / 10 / 1e-4
    assert v["bodies"]["A"]["maximum_k"] == pytest.approx(interface_k, rel=TIGHT)
    assert v["bodies"]["B"]["minimum_k"] == pytest.approx(interface_k, rel=TIGHT)
    assert abs(v["balance_w"]) < TIGHT * rate


def test_a_separated_pair_passes_no_heat(plc):
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = two_layers(conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                                 cond(2, "fixed_temperature", ["B/box/top"], kelvin=400)],
                     interfaces=[dict(bodies=["A", "B"], state="separated")])
    v = run(doc)["record"]["values"]
    assert v["interfaces"]["~A|B"] == dict(w=0.0, area_mm2=100.0, state="separated")
    assert v["bodies"]["A"]["maximum_k"] == pytest.approx(300, rel=TIGHT)
    assert v["bodies"]["B"]["minimum_k"] == pytest.approx(400, rel=TIGHT)
    assert abs(v["outward_w"]["A/box/bottom"]) < 1e-9


def test_convection_and_flux_ends(plc):
    plc.solid = single_box()                       # 10 x 10 x 5 mm, k = 2
    h, ambient, base = 50.0, 350.0, 300.0
    doc = doc6({"m": 2}, [dict(body="A", material="m")],
               [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=base),
                cond(2, "convection", ["A/box/top"], coefficient=h, ambient_kelvin=ambient)])
    v = run(doc)["record"]["values"]
    flux = (ambient - base) / (1 / h + 0.005 / 2)               # W/m² into the top, out of the bottom
    assert v["outward_w"]["A/box/top"] == pytest.approx(-flux * 1e-4, rel=TIGHT)
    assert v["outward_w"]["A/box/bottom"] == pytest.approx(flux * 1e-4, rel=TIGHT)
    doc = doc6({"m": 2}, [dict(body="A", material="m")],
               [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=base), cond(2, "heat_flux", ["A/box/top"], flux=2000.0)])
    v = run(doc)["record"]["values"]
    assert v["outward_w"]["A/box/top"] == pytest.approx(-0.2, rel=TIGHT)
    assert v["bodies"]["A"]["maximum_k"] == pytest.approx(base + 2000 * 0.005 / 2, rel=TIGHT)


def test_a_uniform_source_leaves_through_the_fixed_faces(plc):
    plc.solid = single_box()
    doc = doc6({"m": 4}, [dict(body="A", material="m", heat_source_density=1e6)],
               [cond(1, "fixed_temperature", ["A/box/bottom", "A/box/top"], kelvin=300)])
    v = run(doc)["record"]["values"]
    generated = 1e6 * 500e-9
    assert v["bodies"]["A"]["generated_w"] == pytest.approx(generated, rel=TIGHT)
    # all of it leaves through the fixed faces (the balance), about half through each: the
    # unstructured mesh is not symmetric, so the halves agree only to the discretization
    assert v["conditions_w"]["bc1"] == pytest.approx(generated, rel=TIGHT)
    assert v["outward_w"]["A/box/bottom"] == pytest.approx(generated / 2, rel=1e-2)
    # the peak rise q L² / (8 k) = 0.78125 K, to first order in h on an unstructured P1 mesh
    assert v["bodies"]["A"]["maximum_k"] - 300 == pytest.approx(1e6 * 0.005 ** 2 / 8 / 4, rel=0.05)


def test_refusals_in_the_order_of_section_9(plc):
    plc.solid = stacked(top_lo=(2, 2), top_hi=(8, 8))          # A, B on A's top, C beside A along an edge
    mats = [dict(body=b, material="m") for b in "ABC"]
    fixed = lambda i, face, k: cond(i, "fixed_temperature", [face], kelvin=k)
    # CAD_CONDITION_INTERFACE: B's bottom lies wholly in the contact
    r = run(doc6({"m": 1}, mats, [fixed(1, "B/box/bottom", 300)]))
    assert (r["code"], r["params"]["face"]) == ("CAD_CONDITION_INTERFACE", "B/box/bottom")
    # CAD_CONDITION_CONFLICT: two faces of A that share an edge, at different temperatures
    r = run(doc6({"m": 1}, mats, [fixed(1, "A/box/front", 300), fixed(2, "A/box/left", 310)]))
    assert (r["code"], r["params"]["faces"]) == ("CAD_CONDITION_CONFLICT", ["A/box/front", "A/box/left"])
    # ...but A's right side and C's bottom meet only along the edge where the bodies do not touch
    no_conflict = [fixed(1, "A/box/right", 300), fixed(2, "C/box/bottom", 310), fixed(3, "B/box/top", 320)]
    # CAD_MATERIAL_MISSING before CAD_HEAT_ANCHOR
    r = run(doc6({"m": 1}, mats[:2], no_conflict))
    assert (r["code"], r["params"]["body"]) == ("CAD_MATERIAL_MISSING", "C")
    # CAD_HEAT_ANCHOR: separated, B is a group of its own with no fixed or convection face
    r = run(doc6({"m": 1}, mats, [fixed(1, "A/box/bottom", 300), fixed(2, "C/box/top", 310)],
                 interfaces=[dict(bodies=["A", "B"], state="separated")]))
    assert (r["code"], r["params"]["bodies"]) == ("CAD_HEAT_ANCHOR", ["B"])
    # bonded, A anchors B: C alone needs its own anchor
    r = run(doc6({"m": 1}, mats, [fixed(1, "A/box/bottom", 300)]))
    assert (r["code"], r["params"]["bodies"]) == ("CAD_HEAT_ANCHOR", ["C"])
    reply = run(doc6({"m": 1}, mats, no_conflict))
    assert reply["ok"], reply
    # a version 6 document is the only source of materials
    r = run(doc6({"m": 1}, mats, no_conflict), conductivity=10)
    assert (r["code"], r["path"]) == ("CAD_SCHEMA", "/conductivity")


def test_the_record_lists_exactly_the_fields_of_section_9(plc):
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = two_layers(conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                                 cond(2, "fixed_temperature", ["B/box/top"], kelvin=400)])
    record = run(doc, curve_tolerance_mm=0.5)["record"]
    # cad_document_v12.md section 10: an optional measured comes last and is not part of what it means
    assert [k for k in record if k != "measured"] == ["result", "run", "document", "settings", "mesh_key", "mesh",
                                                      "versions", "values", "maps", "field", "surface"]
    assert record["result"] == "cad-steady-heat-v3" and record["document"] == doc
    assert record["settings"] == {"h_mm": 1.0, "curve_tolerance_mm": 0.5}
    assert set(record["versions"]) == {"cad_kernel", "cad_protocol", "plc", "adapter", "meshloom", "meshloom_kernel",
                                       "galerkin", "heat_adapter"} and record["versions"]["heat_adapter"] == 3
    assert list(record["values"]) == ["outward_w", "conditions_w", "interfaces", "bodies", "balance_w"]
    assert set(record["values"]["bodies"]["A"]) == {"generated_w", "volume_mm3", "minimum_k", "maximum_k"}
    assert set(record["field"]["boundary_faces"]) == set(record["values"]["outward_w"])
    text = json.dumps(record)
    assert '"?' not in text and '"~' not in text.replace('"~A|B"', "")    # only the interface key
    # materials and temperatures do not enter the mesh key: changing them solves on the same mesh
    warmer = copy.deepcopy(doc)
    warmer["conditions"][1]["kelvin"] = 410
    warmer["materials"][1]["thermal_conductivity"] = 2
    again = run(warmer, curve_tolerance_mm=0.5)["record"]
    assert again["mesh_key"] == record["mesh_key"]


def test_a_version_5_run_takes_the_request_material(plc):
    """Section 9: the request's conductivity and source become one material for every body, the
    bytes track A's assignRunMaterial writes (case H1 pins them for a version 4 plate)."""
    plc.solid = single_box()
    v5 = dict(format="openphysics-cad", version=5, name="Part", unit="mm", next_id=6, workplanes=[], commands=[],
              conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                          cond(2, "fixed_temperature", ["A/box/top"], kelvin=320)])
    record = run(v5, conductivity=10)["record"]
    document = record["document"]
    assert document["version"] == cad_mesh.cad_replay.DOCUMENT_VERSION and document["next_id"] == 7
    assert json.dumps(document["materials"], separators=(",", ":")) == '[{"id":"mat6","name":"Material","thermal_conductivity":10}]'
    assert document["bodies"] == [{"body": "A", "material": "mat6"}] and document["interfaces"] == []
    assert record["values"]["outward_w"]["A/box/top"] == pytest.approx(-20 / 0.005 * 10 * 1e-4, rel=TIGHT)
    with_source = run(v5, conductivity=10, heat_source_density=5)["record"]["document"]
    assert with_source["bodies"] == [{"body": "A", "material": "mat6", "heat_source_density": 5}]


def test_a_version_1_to_4_run_needs_the_worker_upgrade(plc, monkeypatch):
    """Versions 1–4 go through the worker's upgrade (track A, cad_replay.upgrade); until it exists
    such a run is refused rather than upgraded by a second implementation."""
    plc.solid = single_box()
    v4 = dict(format="openphysics-cad", version=4, name="Part", unit="mm", next_id=6, workplanes=[], commands=[],
              conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300)])
    if not hasattr(cad_mesh.cad_replay, "upgrade"):
        assert run(v4, conductivity=10)["code"] == "CAD_WORKER"
        return
    # with the upgrade: the worker upgrades the document (the PLC replay stays the hand-built one)
    # the worker as cad_replay finds it: OPENPHYSICS_CAD_WORKER, else openphysics-cad-worker on PATH
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("the worker's --upgrade needs the CAD worker (OPENPHYSICS_CAD_WORKER or on PATH)")
    # the run embeds the upgraded document, at the current version, with the run material
    document = run(v4, conductivity=10)["record"]["document"]
    assert document["version"] == cad_mesh.cad_replay.DOCUMENT_VERSION and document["next_id"] == 7
    assert document["materials"] == [{"id": "mat6", "name": "Material", "thermal_conductivity": 10}]
    assert document["bodies"] == [{"body": "A", "material": "mat6"}]


def test_one_face_takes_one_value_of_each_category(plc):
    plc.solid = single_box()
    mats = [dict(body="A", material="m")]
    twice = [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300), cond(2, "convection", ["A/box/bottom"],
                                                                             coefficient=5, ambient_kelvin=290)]
    r = run(doc6({"m": 1}, mats, twice))
    assert (r["code"], r["params"]) == ("CAD_CONDITION_OVERLAP", dict(face="A/box/bottom", condition="bc2", kind="convection"))
    # a thermal condition and a mesh_size condition on one face are two categories
    both = [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300), cond(2, "mesh_size", ["A/box/bottom"], size=0.8)]
    assert run(doc6({"m": 1}, mats, both))["ok"]


def test_the_routes_take_the_curve_tolerance(plc, monkeypatch):
    """Section 8: the run's curve tolerance reaches the --plc request and the record's settings; a
    tolerance above the target size is refused before the replay."""
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app

    seen = {}
    plc.solid = single_box()

    def replay(doc, for_mesh=False, **sizes):
        seen.update(sizes)
        return copy.deepcopy(plc.solid)
    monkeypatch.setattr(cad_mesh.cad_replay, "replay", replay)
    doc = doc6({"m": 1}, [dict(body="A", material="m")], [cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300)])
    client = TestClient(app)
    reply = client.post("/api/model3d/cad/heat", json=dict(doc=doc, h_mm=2, curve_tolerance_mm=0.25)).json()
    assert reply["ok"], reply
    assert seen == {"h_mm": 2.0, "curve_tolerance_mm": 0.25}
    assert reply["record"]["settings"] == {"h_mm": 2.0, "curve_tolerance_mm": 0.25}
    assert client.post("/api/model3d/cad/mesh", json=dict(doc=doc, h_mm=2, curve_tolerance_mm=3)).json()["code"] == "CAD_MESH_SIZE"


def test_a_tilted_slab_conducts_across_its_thickness(plc):
    """Fixed temperatures on the two faces across a, with a along b x c = (75, 18, -3) so that the four
    tilted sides contain the slab's normal: the field is linear across the slab and tangent to the
    insulated sides, so the rate is k dT A / d exactly, d = V / A the distance between the planes."""
    import numpy as np
    plc.solid = parallelepiped(a=(25, 6, -1))
    doc = doc6({"m": 3}, [dict(body="A", material="m")], [cond(1, "fixed_temperature", ["A/p/i0"], kelvin=300),
                                                        cond(2, "fixed_temperature", ["A/p/i1"], kelvin=340)])
    v = run(doc, h=2.0)["record"]["values"]
    area = plc.solid["bodies"][0]["face_table"][4]["area_mm2"]       # i0
    distance = plc.solid["bodies"][0]["measure"]["volume"] / area
    rate = 3 * 40 * area * 1e-6 / (distance * 1e-3)
    assert v["outward_w"]["A/p/i0"] == pytest.approx(rate, rel=TIGHT)
    assert v["outward_w"]["A/p/i1"] == pytest.approx(-rate, rel=TIGHT)
    assert abs(v["balance_w"]) < TIGHT * rate and np.isclose(v["bodies"]["A"]["maximum_k"], 340, rtol=0, atol=1e-9)


def test_a_failed_heat_balance_is_refused_with_its_ratio(plc, monkeypatch):
    """Section 10: a solve galerkin refuses at its heat balance is CAD_HEAT with params {reason:
    "balance", error_rel}, the normalized balance galerkin computed (simcase.solve_steady_heat3d
    passes it as the ValueError's balance_error). The gate is closed to force the refusal; the
    subprocess's reply is made in-process so the injection reaches it."""
    import types

    import galerkin.thermal3d
    import simcase
    plc.solid = stacked(top_lo=(0, 0), top_hi=(10, 10), side=False)
    doc = two_layers(conditions=[cond(1, "fixed_temperature", ["A/box/bottom"], kelvin=300),
                                 cond(2, "fixed_temperature", ["B/box/top"], kelvin=400)])
    seen, real_solve, real_run = [], simcase.solve_steady_heat3d, cad_heat.subprocess.run

    def solve(*a, **kw):
        try:
            return real_solve(*a, **kw)
        except ValueError as exc:
            seen.append(exc)
            raise

    def in_process(args, **kw):
        if args[-1] != cad_heat.__spec__.name:
            return real_run(args, **kw)
        reply = cad_heat._reply(*json.loads(kw["input"]))
        return types.SimpleNamespace(stdout=json.dumps(reply, allow_nan=False).encode())
    monkeypatch.setattr(simcase, "solve_steady_heat3d", solve)
    monkeypatch.setattr(cad_heat.subprocess, "run", in_process)
    monkeypatch.setattr(galerkin.thermal3d, "_BALANCE_TOLERANCE", -1.0)
    reply = run(doc)
    assert len(seen) == 1 and 0 <= seen[0].balance_error <= 1e-10
    assert (reply["ok"], reply["code"]) == (False, "CAD_HEAT")
    assert reply["params"] == {"reason": "balance", "error_rel": seen[0].balance_error}
    assert "tolerance" not in reply["refused"]
    # any other refusal of the solve keeps CAD_HEAT without a reason
    monkeypatch.setattr(galerkin.thermal3d, "_BALANCE_TOLERANCE", 1e-10)
    monkeypatch.setattr(simcase, "solve_steady_heat3d", lambda *a, **kw: (_ for _ in ()).throw(ValueError("other")))
    other = run(doc)
    assert other["code"] == "CAD_HEAT" and "params" not in other


def test_heat_through_a_body_around_a_closed_cavity(plc):
    """A9's shape (PLC v2 holes): 350 K on the six walls of a closed cavity and 300 K on the cube's
    outside. The cavity is not meshed (the body's volume is 7,000 mm3), the heat entering through the
    cavity walls leaves through the outside, and the balance holds."""
    plc.solid = hollow_box()
    walls = [f"A/cavity/{n}" for n in ("bottom", "top", "front", "right", "back", "left")]
    outside = [f"A/box/{n}" for n in ("bottom", "top", "front", "right", "back", "left")]
    doc = doc6({"steel": 10}, [dict(body="A", material="steel")],
               [cond(1, "fixed_temperature", walls, kelvin=350), cond(2, "fixed_temperature", outside, kelvin=300)])
    reply = run(doc, h=2.0)
    assert reply["ok"], reply
    v = reply["record"]["values"]
    assert v["bodies"]["A"]["volume_mm3"] == pytest.approx(7000, rel=1e-12)
    assert (v["bodies"]["A"]["minimum_k"], v["bodies"]["A"]["maximum_k"]) == pytest.approx((300, 350), abs=1e-9)
    entering, leaving = v["conditions_w"]["bc1"], v["conditions_w"]["bc2"]
    assert entering < 0 < leaving and abs(entering + leaving) <= TIGHT * leaving
    assert abs(v["balance_w"]) <= TIGHT * leaving
