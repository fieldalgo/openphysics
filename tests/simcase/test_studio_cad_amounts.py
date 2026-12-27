# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a condition asks for and what the mesh gives it, beside a run's record (cad_document_v16.md section 16, cad_amounts).

The part is a drawn cylinder of radius 1 and height 2 mm. Its amounts are known exactly (pi r^2, 2 pi r h), and what the
mesh gives is checked against the solve's own sums, not against the table's areas. Those taking ``client`` need the CAD
worker and the compiled mesher and are skipped, not passed, without them."""
import base64
import copy
import math

import numpy as np
import pytest

from simcase.studio import cad_amounts

from test_studio_cad_runs import URL, client, wait  # noqa: F401  (client is a fixture)

R, H = 1.0, 2.0
END, SIDE, VOLUME = math.pi * R * R, 2 * math.pi * R * H, math.pi * R * R * H             # mm2, mm2, mm3


def cylinder(square=False):
    if square:
        points = [("a", 0, 0), ("b", 1, 0), ("c", 1, 1), ("d", 0, 1)]
        sketch = dict(points=[dict(id=f"s-{p}", xy=[x, y]) for p, x, y in points], circles=[],
                      lines=[dict(id=f"s-{p}{q}", start=f"s-{p}", end=f"s-{q}") for p, q in ("ab", "bc", "cd", "da")],
                      constraints=[dict(id=f"s-{p}{ax}", kind="coordinate", point=f"s-{p}", axis=ax, value=v)
                                   for p, x, y in points for ax, v in (("x", x), ("y", y))])
    else:
        sketch = dict(points=[dict(id="s-c", xy=[0, 0])], lines=[], circles=[dict(id="s-o", center="s-c", r=R)],
                      constraints=[dict(id="s-at", kind="origin", point="s-c"), dict(id="s-r", kind="radius", curve="s-o", value=R)])
    return {"format": "openphysics-cad", "version": 16, "name": "Cylinder", "unit": "mm", "next_id": 50, "files": [], "workplanes": [],
            "commands": [dict(op="sketch", id="sketch1", plane="XY", arcs=[], **sketch),
                         dict(op="extrude", id="extrude1", sketch="sketch1", body="body1", operation="new", depth=H, flip=False)],
            "materials": [dict(id="mat1", name="M", thermal_conductivity=100.0, density=2700.0, specific_heat=896.0, young_modulus=7e10,
                               poisson_ratio=0.3, thermal_expansion=2e-5)],
            "bodies": [dict(body="body1", material="mat1")], "interfaces": [], "conditions": [], "studies": []}


def solved(client, conditions, study=None, source=None, square=False, h_mm=2):                 # noqa: F811
    """A finished run's answer, ``{status, record, amounts}``; ``conditions``: ``(kind, "low"|"top"|"side", values)`` in order, their IDs bc1, bc2, ..."""
    doc = cylinder(square)
    table = client.post("/api/model3d/cad/replay", json={"doc": doc}).json()["bodies"][0]["face_table"]
    where = {"low": [f for f in table if f["surface"] == "plane" and abs(f["centroid_mm"][2]) < 1e-9],
             "top": [f for f in table if f["surface"] == "plane" and abs(f["centroid_mm"][2] - H) < 1e-9]}
    where["side"] = [f for f in table if f not in where["low"] + where["top"]]
    doc["conditions"] = [dict(id=f"bc{i}", kind=kind, **v, unresolved=[], faces=[f["reference"] for w in at.split("+") for f in where[w]])
                         for i, (kind, at, v) in enumerate(conditions, 1)]
    if source:
        doc["bodies"][0]["heat_source_density"] = source
    if study:
        doc["studies"] = [dict(id="study1", name="S", **study)]
    reply = client.post(URL, json=dict(doc=doc, h_mm=h_mm, **({"study": "study1"} if study else {}))).json()
    assert reply["ok"], reply
    final, _ = wait(client, reply["run"])
    assert final["status"] == "done", final
    return final


HELD = ("fixed_temperature", "low", dict(kelvin=300.0))


def test_a_flux_a_convection_and_a_source_on_a_cylinder(client):                              # noqa: F811
    r = solved(client, [HELD, ("heat_flux", "top", dict(flux=1e5)), ("convection", "side", dict(coefficient=50.0, ambient_kelvin=280.0))],
               source=1e8)
    amounts, values = r["amounts"], r["record"]["values"]
    assert list(amounts["conditions"]) == ["bc2", "bc3"]                                       # a held temperature has no amount
    flux, air, source = amounts["conditions"]["bc2"], amounts["conditions"]["bc3"], amounts["bodies"]["body1"]
    assert flux["quantity"] == source["quantity"] == "heat_w" and air["quantity"] == "area_mm2"
    assert flux["asked"] == pytest.approx(1e5 * END * 1e-6, rel=1e-9) and air["asked"] == pytest.approx(SIDE, rel=1e-9)
    assert source["asked"] == pytest.approx(1e8 * VOLUME * 1e-9, rel=1e-9)
    # what entered, by the solve's own sums
    assert flux["applied"] == pytest.approx(-values["conditions_w"]["bc2"], rel=1e-9)
    assert source["applied"] == pytest.approx(values["bodies"]["body1"]["generated_w"], rel=1e-9)
    assert 0.6 < flux["applied"] / flux["asked"] < 0.99 and flux["differs"] is True and source["differs"] is True
    assert air["applied"] < air["asked"] and air["differs"] is (air["applied"] < 0.99 * air["asked"])


def test_a_pressure_on_the_flat_end_only_and_never_a_total_force(client):                      # noqa: F811
    held, study = ("fixed", "low", {}), dict(kind="structural")
    r = solved(client, [held, ("pressure", "top", dict(pa=2e6)), ("pressure", "side", dict(pa=1e6))], study)
    amounts = r["amounts"]
    assert set(amounts) == {"conditions", "net_force"} and set(amounts["conditions"]) == {"bc2"}
    # the round side pushes with nothing, its two rims cut alike, and has its own entry (section 16, net_force)
    side = amounts["net_force"]["bc3"]
    assert side["asked"] < 1e-9 * side["gross"] and side["applied"] < 1e-9 * side["gross"] and side["differs"] is False
    end = amounts["conditions"]["bc2"]
    assert end["quantity"] == "force_n" and end["asked"] == pytest.approx(2 * END, rel=1e-9) and "faces" not in end
    assert end["applied"] == pytest.approx(-r["record"]["values"]["loads_n"]["bc2"][2], rel=1e-9) and end["differs"] is True
    r = solved(client, [held, ("pressure", "top+side", dict(pa=1e6))], study)                  # the round side is left out, and said so
    both = r["amounts"]["conditions"]["bc2"]
    assert both["faces"] == r["record"]["document"]["conditions"][1]["faces"][:1] and both["asked"] == pytest.approx(END, rel=1e-9)
    r = solved(client, [held, ("force", "top", dict(fx=0.0, fy=0.0, fz=-5.0)), ("pressure", "side", dict(pa=1e6))], study)
    assert set(r["amounts"]) == {"net_force"} and set(r["amounts"]["net_force"]) == {"bc3"}       # never the total force


def test_straight_edges_give_all_that_is_asked_and_the_numbers_of_the_run_stay(client, monkeypatch):      # noqa: F811
    asked = [HELD, ("heat_flux", "top", dict(flux=1e5))]
    r = solved(client, asked, square=True)
    entry = r["amounts"]["conditions"]["bc2"]
    assert entry["differs"] is False and entry["applied"] == pytest.approx(entry["asked"], rel=1e-9)
    monkeypatch.setattr(cad_amounts, "of_record", lambda *a: None)
    bare = solved(client, asked, square=True)
    assert "amounts" not in bare
    keys = lambda q: {k: v for k, v in q["record"].items() if k not in ("run", "measured")}
    assert keys(bare) == keys(r) and "amounts" not in str(sorted(r["record"])) + str(sorted(r["record"]["mesh"]))

    def broken(*args):
        raise KeyError("a defect of ours")
    monkeypatch.setattr(cad_amounts, "of_record", broken)                                      # the table is lost, not the run
    kept = solved(client, asked, square=True)
    assert kept["status"] == "done" and "amounts" not in kept and keys(kept) == keys(r)


def test_a_saved_record_gives_the_same_table_and_other_bodies_are_refused(client):             # noqa: F811
    r = solved(client, [HELD, ("heat_flux", "top", dict(flux=1e5))], source=1e8)
    route = "/api/model3d/cad/amounts"
    assert client.post(route, json={"record": r["record"]}).json() == dict(ok=True, amounts=r["amounts"])
    bare = {k: v for k, v in r["record"].items() if k not in ("field", "surface")}
    assert client.post(route, json={"record": dict(bare, maps="not kept")}).json() == dict(ok=True, amounts=None)
    assert client.post(route, json={"record": {"result": "x"}}).json()["code"] == "CAD_EXPORT"
    broken = copy.deepcopy(r["record"])
    broken["document"]["commands"][1]["depth"] = -1
    assert client.post(route, json={"record": broken}).json()["ok"] is False


def test_a_thermo_structural_run_has_both_tables_and_order_2_the_same(client):                 # noqa: F811
    study = dict(kind="thermo_structural", reference_kelvin=300.0)
    conditions = [HELD, ("heat_flux", "top", dict(flux=1e5)), ("fixed", "low", {}), ("pressure", "top", dict(pa=1e6))]
    one = solved(client, conditions, study)["amounts"]
    assert set(one["conditions"]) == {"bc2", "bc4"}
    assert solved(client, conditions, dict(study, element_order=2))["amounts"] == one  # the edges stay straight


def test_with_two_meshes_each_condition_is_counted_on_its_own(client):                         # noqa: F811
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat_mesh=dict(h_mm=1.0, curve_tolerance_mm=0.01))
    r = solved(client, [HELD, ("heat_flux", "top", dict(flux=1e5)), ("fixed", "low", {}), ("pressure", "top", dict(pa=1e6))], study)
    entries, values = r["amounts"]["conditions"], r["record"]["values"]
    assert len(r["record"]["meshes"]) == 2
    assert entries["bc2"]["applied"] == pytest.approx(-values["heat"]["conditions_w"]["bc2"], rel=1e-9)
    assert entries["bc4"]["applied"] == pytest.approx(-values["structure"]["loads_n"]["bc4"][2], rel=1e-9)
    assert entries["bc2"]["applied"] / entries["bc2"]["asked"] > entries["bc4"]["applied"] / entries["bc4"]["asked"] + 0.01


def test_a_face_covered_in_part_uses_its_exact_exposed_area(client):                           # noqa: F811
    """A smaller square block on the cylinder's end: the flux enters what the block leaves free, pi - 1 mm2 of it exactly."""
    doc = cylinder()
    block = cylinder(square=True)["commands"]
    block[0].update(id="sketch2", plane="wp1")
    for part in ("points", "lines", "constraints"):
        block[0][part] = [{k: v.replace("s-", "t-") if isinstance(v, str) else v for k, v in x.items()} for x in block[0][part]]
    for x in block[0]["points"]:                                                               # centred, so that it lies inside the circle
        x["xy"] = [v - 0.5 for v in x["xy"]]
    for x in block[0]["constraints"]:
        x["value"] -= 0.5
    block[1].update(id="extrude2", sketch="sketch2", body="body2", depth=1)
    doc["workplanes"] = [dict(id="wp1", origin=[0, 0, H], x_axis=[1, 0, 0], normal=[0, 0, 1])]
    doc["commands"] += block
    doc["bodies"].append(dict(body="body2", material="mat1"))
    table = client.post("/api/model3d/cad/replay", json={"doc": doc}).json()["bodies"][0]["face_table"]
    low, top = ([f["reference"] for f in table if f["surface"] == "plane" and abs(f["centroid_mm"][2] - z) < 1e-9] for z in (0, H))
    doc["conditions"] = [dict(id="bc1", kind="fixed_temperature", kelvin=300.0, unresolved=[], faces=low),
                         dict(id="bc2", kind="heat_flux", flux=1e5, unresolved=[], faces=top)]
    final, _ = wait(client, client.post(URL, json=dict(doc=doc, h_mm=1)).json()["run"])
    entry = final["amounts"]["conditions"]["bc2"]
    assert entry["asked"] == pytest.approx(1e5 * (END - 1) * 1e-6, rel=1e-9) and "reason" not in entry
    assert entry["applied"] == pytest.approx(-final["record"]["values"]["conditions_w"]["bc2"], rel=1e-9) and entry["differs"] is True


def test_the_table_alone():
    """Without a worker: an unknown contact leaves the asked amount open, and the mark starts above one per cent."""
    pack = lambda a, d: base64.b64encode(np.asarray(a, dtype=d).tobytes()).decode()
    face = lambda ref, surface="plane", **more: dict(reference=ref, surface=surface, area_mm2=10.0, **more)
    solid = dict(contacts=[dict(bodies=["b", "c"], tag="~b|c", area_mm2=None, faces=[])], bodies=[
        dict(id="a", measure=dict(volume=100.0), face_table=[face("a/1"), face("a/2", exposed_area_mm2=6.0), face("a/3", "cylinder")]),
        dict(id="b", measure=dict(volume=5.0), face_table=[face("b/1"), face("b/2", exposed_area_mm2=6.0)])])
    sizes, x, faces = {"a/1": 9.9, "a/2": 5.0, "a/3": 9.0, "b/1": 9.0, "b/2": 5.0}, [], {}
    for ref, area in sizes.items():                                                            # one right triangle a face
        faces[ref] = pack([[len(x), len(x) + 1, len(x) + 2]], "<u4")
        x += [[0, 0, 0], [2e-3, 0, 0], [0, area * 1e-3, 0]]
    flux = lambda i, *refs: dict(id=i, kind="heat_flux", flux=1e6, faces=list(refs))
    doc = dict(bodies=[dict(body="a", heat_source_density=1e9)], conditions=[
        flux("c1", "a/1"), flux("c2", "a/1", "a/2"), flux("c3", "b/2"), flux("c4", "a/1", "b/1"), flux("c5", "a/1"),
        dict(id="c6", kind="pressure", pa=1e6, faces=["a/3"]), dict(id="c7", kind="convection", coefficient=5, ambient_kelvin=300, faces=["a/9"])])
    values = dict(heat=dict(conditions_w=dict.fromkeys(["c1", "c2", "c3", "c4", "c7"], 0.0), bodies=dict(a=dict(volume_mm3=98.0))),
                  structure=dict(loads_n=dict(c6=[0, 0, 0])))
    record = dict(document=doc, values=values, field=dict(nodes_m=pack(x, "<f8"), boundary_faces=faces))
    out = cad_amounts.of_record(record, solid)
    near = pytest.approx
    assert out["conditions"] == dict(                     # c5 is not of this run, c6 is curved, c7 has no exposed face
        c1=dict(quantity="heat_w", asked=near(10.0), applied=near(9.9), differs=False),
        c2=dict(quantity="heat_w", asked=near(16.0), applied=near(14.9), differs=True),
        c3=dict(quantity="heat_w", asked=near(6.0), applied=near(5.0), differs=True),
        c4=dict(quantity="heat_w", asked=None, applied=near(18.9), differs=None, reason="partly_covered"))
    assert out["bodies"] == dict(a=dict(quantity="heat_w", asked=near(100.0), applied=near(98.0), differs=True))
    assert cad_amounts.of_record(dict(record, values=dict(outward_a={})), solid) is None
    assert cad_amounts.of_record(dict(record, field=None), solid) is None
