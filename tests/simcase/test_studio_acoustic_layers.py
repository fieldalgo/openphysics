# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Absorbers, perforated plates, acoustic screens and the moving frame on Studio's 2D acoustics page: the record against
``simcase.run``, the power balance, the places and walls the server names against the reader's refusals, and the forms.
Pre-registered (gates U1 to U12). The page's own answers come from ``studio_physics2d_acoustics_runner.mjs``."""
import base64
import copy
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

from fastapi.testclient import TestClient

import simcase
from simcase import Document, DocumentError
from simcase.studio import physics2d_acoustics as A
from simcase.studio import physics2d_runs
from simcase.studio.server import app

ROOT = Path(__file__).resolve().parents[2]
RUNNER = Path(__file__).with_name("studio_physics2d_acoustics_runner.mjs")
STATIC = (Path(A.__file__).parent / "static").as_uri() + "/"
EXAMPLES = ("perforated_absorber", "perforated_lined_duct", "screen_absorber", "bonded_film_absorber")
FILM = "bonded_film_absorber"
_RUNS = {}


def page(request: dict):
    done = subprocess.run(["node", str(RUNNER), STATIC], input=json.dumps(request), capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def sound(doc) -> dict:
    return next(iter(doc["physics"].values()))


def record(result) -> dict:
    """The page's record, as the route sends it."""
    return {"result": physics2d_runs.RECORD, "adapter": A.ID, "document": json.loads(physics2d_runs.text_of(result.doc.data)),
            **A.record(result)}


def solved(name):
    """(result of ``simcase.run``, the page's record of its own solve of the same document)."""
    if name not in _RUNS:
        doc = EVERYTHING() if name == "everything" else example(name)
        read = A.read(copy.deepcopy(doc))
        _RUNS[name] = simcase.run(Document.from_dict(doc), verbose=False), record(A.solve(read, A.mesh(read)))
    return _RUNS[name]


def f32(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4")


def rect(name, x, y, w, h, material):
    return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material}


def EVERYTHING() -> dict:
    """A cloth, a perforated plate and a foam with a film glued to its face, one behind the other in a tube."""
    d = example(FILM)
    (tube,), e = d["geometry"]["components"].values(), sound(d)
    tube["features"] = [rect("middle", 25, 0, 10, 20, "air"), rect("rear", 35, 0, 15, 20, "air"), rect("lining", 50, 0, 50, 20, "foam")]
    tube["selections"] = {name: {"boundary": {"between": pair}} for name, pair in
                          {"cloth": ["background", "middle"], "plate": ["middle", "rear"], "face": ["rear", "lining"]}.items()}
    e["acoustic_screens"] = {"cloth": sound(example("screen_absorber"))["acoustic_screens"]["cloth"]}
    e["perforated_plates"] = copy.deepcopy(sound(example("perforated_absorber"))["perforated_plates"])
    return d


def DRAWN() -> dict:
    """Two foams that touch and leave the gas a corner, a cavity beside the gas and a void; the first foam's frame moves."""
    d = example(FILM)
    (tube,), e = d["geometry"]["components"].values(), sound(d)
    tube["domain"] = {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 40}
    tube["features"] = [rect("solid", 0, 30, 10, 10, None), rect("cavity", 20, 0, 20, 40, "air"), rect("lower", 50, 0, 50, 20, "foam"),
                        rect("upper", 70, 20, 30, 20, "foam")]
    tube["selections"] = {}
    e.pop("bonded_sheets")
    e["slip_walls"] = []
    regions = e.pop("porous_regions")
    e["porous_regions"] = {"lower": regions["lining"], "upper": {**regions["lining"], "frame": "rigid"}}
    e["frame_mounting"] = {"bottom": "bonded", "right": "bonded"}
    return d


# ----------------------------------------------------------------------------- U1, U2: the record

@pytest.mark.parametrize("name", [*EXAMPLES, "everything"])
def test_u1_the_record_is_the_run(name):
    result, rec = solved(name)
    arrays, summary = result.arrays(), result.summary()
    p = arrays["acoustic_pressure"]
    fields = {f["name"]: f for f in rec["fields"]}
    for j, row in enumerate(summary["frequencies"]):
        assert np.array_equal(f32(rec["steps"]["fields"]["acoustic_pressure_magnitude"][j]), np.abs(p[j]).astype("<f4"))
        values = {label: v for label, v, _unit in rec["steps"]["values"][j]}
        end = " per metre of depth"
        for screen, own in (row.get("acoustic_screens") or {}).items():
            assert values[f"Dissipation in the screen {screen}{end}"] == own["interior_impedance_dissipation_per_depth"]["value"]
            assert values[f"Transfer impedance of {screen}"] == A._complex(own["interior_transfer_impedance"])
        for plate, own in (row.get("perforated_plates") or {}).items():
            share = own["hole_particle_velocity"]["value"] / own["hole_particle_velocity_limit"]["value"]
            assert values[f"Share of that limit in {plate} (at the drive as given)"] == pytest.approx(100 * share, rel=1e-14)
        moves = "frame_dissipation_per_depth" in row
        assert moves == (f"Of which in the moving frame{end}" in values) == ("frame_displacement_magnitude" in fields)
        if moves:
            assert values[f"Of which in the moving frame{end}"] == row["frame_dissipation_per_depth"]["value"]
            u = arrays["frame_displacement"][j]
            want = np.sqrt(np.abs(u[:, 0]) ** 2 + np.abs(u[:, 1]) ** 2).astype("<f4")
            got = f32(rec["steps"]["fields"]["frame_displacement_magnitude"][j])
            assert np.array_equal(got, want, equal_nan=True) and np.isnan(got).any() and np.nanmax(got) > 0
    lost = {s["name"]: s["values"] for s in rec["history"]["series"]}
    for title, key in (("Loss in the perforated plates", "perforated_plates"), ("Loss in the screens", "acoustic_screens")):
        assert (title in lost) == (key in sound(result.doc.data))
        if title in lost:
            assert lost[title] == [sum(v["interior_impedance_dissipation_per_depth"]["value"] for v in r[key].values()) for r in summary["frequencies"]]
    assert page({"action": "check_record", "record": rec}) == {"ok": True}


def test_u1_the_frame_has_no_displacement_in_the_gas_not_even_in_a_corner_between_two_foams():
    """The corner of the gas between the foams has triangles whose nodes nearly all lie on the frame; the page still reads
    no value there, and the displacement in the foam."""
    d = DRAWN()
    d["mesh"]["element_size"], sound(d)["frequency"] = "4 mm", "500 Hz"
    sound(d)["porous_regions"]["upper"]["frame"] = "moving"
    sound(d)["frame_mounting"]["top"] = "sliding"
    read = A.read(d)
    result = A.solve(read, A.mesh(read))
    rec, mesh = record(result), result.mesh
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    centres, corner = corners.mean(axis=1), np.array([0.07, 0.02])
    foam = np.isin(np.asarray(mesh.regions), [mesh.region_names.index(n) for n in ("lower", "upper")])
    near = (np.abs(corners - corner).max(axis=2).min(axis=1) < 1e-9) & ~foam                      # the gas triangles at the corner
    assert near.any()
    ask = lambda points: page({"action": "values", "record": rec, "field": "frame_displacement_magnitude", "points": points.tolist()})
    inner = 0.02 * centres[near] + 0.98 * corner
    assert ask(centres[~foam]) == ["nan"] * int((~foam).sum()) and ask(inner) == ["nan"] * len(inner)
    got = ask(centres[foam])
    assert all(isinstance(v, float) and v > 0 for v in got)


def test_u2_the_balance_closes_with_everything_and_not_without_the_screens():
    result, rec = solved("everything")
    for bal, row in zip(rec["steps"]["balance"], result.summary()["frequencies"], strict=True):
        assert bal["ratio"] <= A.CLOSURE_BOUND and {"porous", "plates", "screens"} <= set(bal) and "frame" not in bal
        assert A._balance({k: v for k, v in row.items() if k != "acoustic_screens"}, False)["ratio"] > A.CLOSURE_BOUND
        assert 0 < row["frame_dissipation_per_depth"]["value"] < bal["porous"]
    assert not [w for w in rec["warnings"] if w["code"] == "W-POWER-BALANCE"]


# ----------------------------------------------------------------------------- U7: places and walls

def accepted(doc):
    """None, or the refusal of the reader."""
    try:
        Document.from_dict(copy.deepcopy(doc)).validate()
    except DocumentError as exc:
        return exc
    return None


CLOTH = {"specific_acoustic_impedance": "400 Pa s/m"}


@pytest.mark.parametrize("name", [*EXAMPLES, "everything", "drawn"])
def test_u7_the_reader_takes_a_screen_at_every_free_place_and_at_no_taken_one(name):
    doc = {"everything": EVERYTHING, "drawn": DRAWN}.get(name, lambda: example(name))()
    assert accepted(doc) is None
    moves = A.moving_regions(sound(doc))
    places = simcase.acoustic_places(doc)["places"]
    assert places and simcase.acoustic_places(Document.from_dict(copy.deepcopy(doc)))["places"] == places
    for place in places:
        d = copy.deepcopy(doc)
        (component,) = d["geometry"]["components"].values()
        new = place["selection"] or "new"
        component.setdefault("selections", {}).setdefault(new, {"boundary": {"between": place["between"]}})
        if place["held"]:
            component["selections"]["again"] = component["selections"][new]
            new = "again"
        sound(d).setdefault("acoustic_screens", {})[new] = dict(CLOTH)
        refusal = accepted(d)
        free = place["held"] is None and not moves & set(place["between"])
        assert (refusal is None) == free, (place, refusal)
        assert refusal is None or refusal.path.startswith(("physics.sound.acoustic_screens.", "physics.sound.bonded_sheets."))


def test_u7_the_places_are_all_the_boundaries_between_two_regions():
    places = simcase.acoustic_places(DRAWN())["places"]
    assert [p["between"] for p in places] == [["background", "cavity"], ["background", "lower"], ["background", "upper"], ["lower", "upper"]]


@pytest.mark.parametrize("name, region", [(FILM, "lining"), ("everything", "lining"), ("perforated_lined_duct", "lining"), ("drawn", "lower"),
                                          ("drawn", "upper")])
def test_u7_the_walls_are_exactly_those_the_reader_asks_for(name, region):
    doc = {"everything": EVERYTHING, "drawn": DRAWN}.get(name, lambda: example(name))()
    e = sound(doc)
    e.pop("perforated_plates", None)
    e.pop("frame_mounting", None)
    doc["materials"]["foam"] = example(FILM)["materials"]["foam"]
    for own in e["porous_regions"]:
        e["porous_regions"][own]["frame"] = "moving" if own == region else "rigid"
    walls = simcase.acoustic_places(doc)["walls"][region]
    assert walls
    for left_out in (None, *walls):
        e["frame_mounting"] = {wall: "bonded" for wall in walls if wall != left_out}
        refusal = accepted(doc)
        if left_out is None:
            assert refusal is None, refusal
        else:
            assert (refusal.code, refusal.path) == ("E-KEY-MISSING", "physics.sound.frame_mounting") and repr(left_out) in str(refusal)


def test_u7_a_wall_with_a_pressure_or_an_impedance_beside_the_frame_is_not_asked_for():
    d = example(FILM)
    sound(d)["frame_mounting"].pop("right")
    sound(d)["specific_acoustic_impedance"] = {"right": "413 Pa s/m"}
    sound(d)["slip_walls"].remove("right")
    assert accepted(d) is None and simcase.acoustic_places(d)["walls"]["lining"] == ["bottom", "top"]


def test_u7_a_refused_document_still_has_its_places_at_the_check_route():
    d = example(FILM)
    del d["materials"]["foam"]["frame_youngs_modulus"], sound(d)["frame_mounting"]
    with TestClient(app) as client:
        reply = client.post("/api/physics2d/check", json={"doc": d}).json()
        assert reply["ok"] is False and reply["layout"] == simcase.acoustic_places(d) and reply["layout"]["walls"]["lining"] == ["bottom", "right", "top"]
        next(iter(d["geometry"]["components"].values()))["features"][0]["type"] = "no such shape"
        reply = client.post("/api/physics2d/check", json={"doc": d}).json()
        assert reply["ok"] is False and "layout" not in reply and "no such shape" in reply["detail"]


# ----------------------------------------------------------------------------- U11: the bounds

def test_u11_the_bound_counts_the_unknowns_of_the_moving_frame(monkeypatch):
    read = A.read(example(FILM))
    meshed = A.mesh(read)
    result, _rec = solved(FILM)
    u = result.arrays()["frame_displacement"][0]
    unknowns = result.arrays()["acoustic_pressure"].shape[1] + 2 * int(np.sum(~np.isnan(u[:, 0])))
    edges = A.edge_count(meshed[0].triangles)
    counted = len(meshed[0].nodes) + edges + A.frame_unknowns(meshed[0], sound(read.si))
    film = 2 * np.sum(np.isclose(np.asarray(meshed[0].nodes)[:, 0], 0.05)) - 1     # the film has a second side in the solve
    assert counted + film == unknowns
    monkeypatch.setattr(A, "MAX_UNKNOWN_FREQUENCIES", 3 * counted)
    assert A.bound(read, meshed) is None
    monkeypatch.setattr(A, "MAX_UNKNOWN_FREQUENCIES", 3 * counted - 1)
    refused = A.bound(read, meshed)
    assert refused["path"] == "physics.sound.frequency" and f"{counted} unknowns at 3 frequencies" in refused["detail"]


def test_u11_the_records_size_counts_the_displacement():
    _result, rec = solved(FILM)
    mesh = rec["mesh"]
    size = A.record_bytes(mesh["node_count"], mesh["triangle_count"], mesh["edge_count"], 3, 3, 1, True)
    held = len(physics2d_runs.text_of(rec))
    assert held <= size < 3 * held
