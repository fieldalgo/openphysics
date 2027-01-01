# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Absorbers, perforated plates, acoustic screens and the moving frame on Studio's 2D acoustics page: the record against
``simcase.run``, the power balance, the places and walls the server names against the reader's refusals, and the forms.
Pre-registered (gates U1 to U12). The page's own answers come from ``studio_physics2d_acoustics_runner.mjs``."""
import base64
import copy
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from fastapi.testclient import TestClient

import simcase
from simcase import Document, DocumentError
from simcase.studio import physics2d_acoustics as A
from simcase.studio import physics2d_runs
from simcase.studio.physics2d_child import regions_of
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
        assert moves == (f"Of the porous dissipation, in the porous frame{end}" in values) == ("frame_displacement_magnitude" in fields)
        if moves:
            assert values[f"Of the porous dissipation, in the porous frame{end}"] == row["frame_dissipation_per_depth"]["value"]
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


def mids(mesh, edges):
    """(T, 3): the row in ``edges`` of every side of every triangle."""
    row = {tuple(sorted(e)): i for i, e in enumerate(np.asarray(edges).tolist())}
    return np.array([[row[tuple(sorted(side))] for side in ((a, b), (b, c), (c, a))] for a, b, c in np.asarray(mesh.triangles).tolist()])


def test_u1_the_frame_has_no_displacement_in_the_gas_not_even_in_a_wedge_between_two_foams():
    """The first triangle of a narrow wedge of gas between two foams has two edges on the frame, so the frame moves at all its
    vertices and at two of its midpoints; the page still reads no value there, and the displacement in the foam."""
    d, tip = DRAWN(), np.array([0.07, 0.02])
    d["mesh"]["element_size"], sound(d)["frequency"] = "4 mm", "500 Hz"
    features = next(iter(d["geometry"]["components"].values()))["features"]
    features[-1] = {"name": "upper", "type": "polygon", "points": [[70, 20], [100, 30], [100, 40], [70, 40]], "material": "foam"}
    sound(d)["porous_regions"]["upper"]["frame"] = "moving"
    sound(d)["frame_mounting"]["top"] = "sliding"
    read = A.read(d)
    result = A.solve(read, A.mesh(read))
    rec, mesh = record(result), result.mesh
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    centres = corners.mean(axis=1)
    foam = np.isin(np.asarray(mesh.regions), [mesh.region_names.index(n) for n in ("lower", "upper")])
    moves = ~np.isnan(result.arrays()["frame_displacement"][0][:, 0])
    cells = np.concatenate([np.asarray(mesh.triangles), len(mesh.nodes) + mids(mesh, result.arrays()["edges"])], axis=1)
    first = ~foam & (moves[cells].sum(axis=1) == 5)
    assert first.sum() == 2 and np.abs(corners[first] - tip).max(axis=2).min(axis=1).max() < 1e-9        # the wedge's, and the square corner's beside it
    ask = lambda points: page({"action": "values", "record": rec, "field": "frame_displacement_magnitude", "points": points.tolist()})
    assert ask(centres[~foam]) == ["nan"] * int((~foam).sum()) and ask(0.02 * centres[first] + 0.98 * tip) == ["nan"] * 2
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
        sound(d).setdefault("acoustic_screens", {})[new] = dict(CLOTH, **({"frame_contact": "bonded"} if moves & set(place["between"]) else {}))
        refusal = accepted(d)
        on = moves & set(place["between"]) and set(place["between"]) <= set(sound(doc)["porous_regions"])      # one absorber on another
        free = place["held"] is None and not on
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


# ----------------------------------------------------------------------------- the forms

def menus() -> dict:
    from simcase.studio.server import quantity_menus
    return json.loads(json.dumps(quantity_menus()["quantities"]))


def ask(action, doc, row=None, **more):
    """One look at the page, or one Apply or Remove, as a user does it: with the server's menus and its layout."""
    return page({"action": action, "doc": doc, "row": row, "menus": menus(), "layout": simcase.acoustic_places(doc), **more})


def fields(doc, row, fill=None, **more) -> dict:
    (form,) = ask("form", doc, row, fill=fill or {}, **more)["forms"]
    assert form["left"] == []
    return {f["name"]: f for f in form["fields"]}


def shows(doc, row, fill=None, **more) -> set:
    return {name for name, f in fields(doc, row, fill, **more).items() if f["shown"]}


def apply(doc, row, fill, **more) -> dict:
    got = ask("submit", doc, row, fill=fill, **more)
    assert "doc" in got, got
    return got["doc"]


def place(doc, *between) -> str:
    """The option of the place select for the boundary between two regions."""
    return next(v for v, text in fields(doc, "add_layer")["place"]["options"] if v and json.loads(v)["between"] == sorted(between))


def without(doc, *keys) -> dict:
    """The document before a user adds what ``keys`` hold: no entries and no selections."""
    d = copy.deepcopy(doc)
    for key in keys:
        sound(d).pop(key, None)
    for component in d["geometry"]["components"].values():
        component.pop("selections", None)
    return d


def same_but_names(got, want):
    """Equal documents up to the names of the selections and the order of keys."""
    def renamed(d):
        d = copy.deepcopy(d)
        (component,) = d["geometry"]["components"].values()
        names = {name: "+".join(sorted(s["boundary"]["between"])) for name, s in component.get("selections", {}).items()}
        component["selections"] = {names[n]: {"boundary": {"between": sorted(s["boundary"]["between"])}} for n, s in component.get("selections", {}).items()}
        for key in ("perforated_plates", "acoustic_screens", "bonded_sheets"):
            if key in sound(d):
                sound(d)[key] = {names[n]: v for n, v in sound(d)[key].items()}
        d.pop("name")
        return d
    assert renamed(got) == renamed(want)


PLATE = {"what": "plate", "hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": "0.01", "hole_ends": "computed_sharp_edges"}


def test_u3_a_document_without_layers_has_one_more_row_and_no_other_change():
    shipped = json.loads((Path(A.__file__).parent / "static" / "physics2d-acoustics-examples.json").read_text(encoding="utf-8"))
    for x in shipped:
        keys = [row[0] for row in ask("rows", x["document"])]
        assert [k for k in keys if k == "add_layer" or k.startswith(("plate.", "screen."))] == ["add_layer"]
        assert keys[-1] == "mesh" and keys[-2] == "add_layer"
        assert ask("submit", x["document"], "add_layer").get("doc", x["document"]) == x["document"]         # Apply on the empty form


@pytest.mark.parametrize("name", EXAMPLES)
def test_u4_apply_without_an_edit_changes_no_byte(name):
    doc = example(name)
    done = ask("apply_unchanged", doc)
    assert done and all(f.get("same") is True for f in done), [f for f in done if not f.get("same")]
    for row in [r[0] for r in ask("rows", doc) if r[0].startswith(("porous.", "plate.", "screen.", "add_"))]:      # as the page binds them
        for i, _form in enumerate(ask("form", doc, row)["forms"]):
            got = ask("submit", doc, row, form=i)
            assert json.dumps(got["doc"]) == json.dumps(doc), (row, i)


def test_u5_a_plate_built_on_the_page_is_the_shipped_document():
    want = example("perforated_absorber")
    start = without(want, "perforated_plates")
    got = apply(start, "add_layer", {**PLATE, "place": place(start, "cavity", "background")})
    same_but_names(got, want)
    assert accepted(got) is None and list(sound(got)["perforated_plates"]) == ["plate"]
    want = example("perforated_lined_duct")
    start = without(want, "perforated_plates")
    got = apply(start, "add_layer", {"what": "plate", "place": place(start, "lining", "background"), "hole_diameter": "0.5 mm", "plate_thickness": "0.5 mm",
                                     "share_by": "hole_spacing", "hole_spacing": "2.2156 mm", "hole_pattern": "square", "hole_ends": "computed_sharp_edges",
                                     "porous_contact": "true"})
    same_but_names(got, want)


def test_u5_a_screen_built_on_the_page_is_the_shipped_document():
    want = example("screen_absorber")
    start = without(want, "acoustic_screens")
    got = apply(start, "add_layer", {"what": "screen", "place": place(start, "cavity", "background"), "specific_acoustic_impedance": "400 Pa s/m",
                                     "surface_mass_density": "0.1 kg/m^2"})
    same_but_names(got, want)
    assert accepted(got) is None


IN_GAS = {"hole_diameter", "plate_thickness", "share_by", "open_area_ratio", "hole_ends"}


def test_u6_a_plates_form_shows_what_its_choices_need():
    gas, foam = example("perforated_absorber"), example("perforated_lined_duct")
    assert shows(gas, "plate.plate") == IN_GAS
    spaced = IN_GAS - {"open_area_ratio"} | {"hole_spacing", "hole_pattern"}
    assert shows(gas, "plate.plate", {"share_by": "hole_spacing"}) == spaced
    assert shows(gas, "plate.plate", {"hole_ends": "given_factors"}) == IN_GAS | {"end_resistance_factor", "end_mass_factor"}
    assert shows(foam, "plate.facing") == spaced | {"porous_contact"}


def test_u6_the_add_form_opens_with_one_question_and_no_answer():
    gas, foam = without(example("perforated_absorber"), "perforated_plates"), without(example("perforated_lined_duct"), "perforated_plates")
    assert shows(gas, "add_layer") == {"what"}
    assert shows(gas, "add_layer", {"what": "absorber"}) == {"what", "region", "model", "gas", "airflow_resistivity"}
    assert shows(gas, "add_layer", {"what": "plate"}) == {"what", "place"} | IN_GAS
    assert shows(gas, "add_layer", {"what": "screen"}) == {"what", "place", "specific_acoustic_impedance", "surface_mass_density"}
    assert shows(foam, "add_layer", {"what": "plate"}) == {"what", "place"} | IN_GAS                    # the place says whether it can touch
    assert shows(foam, "add_layer", {"what": "plate", "place": place(foam, "lining", "background")}) == {"what", "place", "porous_contact"} | IN_GAS
    for name, f in fields(foam, "add_layer").items():
        assert f["value"] == {"share_by": "open_area_ratio", "gas": "air"}.get(name, ""), name                    # nothing is chosen for the user


def test_u6_no_choice_is_made_for_the_user():
    start = without(example("perforated_lined_duct"), "perforated_plates")
    full = {**PLATE, "place": place(start, "lining", "background"), "porous_contact": "false"}
    for left_out, words in (("place", "where it lies"), ("hole_ends", "the hole edges"), ("porous_contact", "touches the absorber"),
                            ("hole_diameter", "the hole diameter"), ("open_area_ratio", "the open share")):
        fill = {k: v for k, v in full.items() if k != left_out}
        if left_out == "place":
            del fill["porous_contact"]
        got = ask("submit", start, "add_layer", fill=fill)
        assert words in got["error"], (left_out, got)
    assert accepted(apply(start, "add_layer", full)) is None
    got = ask("submit", start, "add_layer", fill={"what": "screen", "place": full["place"]})
    assert "the flow resistance, the mass per area, or both" in got["error"]


def test_u6_a_choice_drops_the_fields_of_the_other():
    doc = example("perforated_lined_duct")
    got = apply(doc, "plate.facing", {"share_by": "open_area_ratio", "open_area_ratio": "0.04", "hole_ends": "given_factors", "end_resistance_factor": "4"})
    assert sound(got)["perforated_plates"]["facing"] == {"hole_diameter": "0.5 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.04, "hole_ends": "given_factors",
                                                         "end_resistance_factor": 4, "porous_contact": True}
    back = apply(got, "plate.facing", {"share_by": "hole_spacing", "hole_spacing": "2.2156 mm", "hole_pattern": "square", "hole_ends": "computed_sharp_edges"})
    assert back == doc


def test_u6_the_range_beside_a_field_is_the_registrys():
    from simcase import quantities
    got = fields(without(example("perforated_lined_duct"), "perforated_plates"), "add_layer")
    want = {"above 0": {"min_exclusive": "0"}, "above 0, at most 1": {"min_exclusive": "0", "max": "1"}, "at least 0": {"min": "0"}}
    for name in ("hole_diameter", "plate_thickness", "open_area_ratio", "hole_spacing", "end_resistance_factor", "end_mass_factor", "surface_mass_density"):
        entry = quantities.quantity(name)
        assert entry.band is None and dict(entry.domain) == want[got[name]["hint"]], name
    assert got["specific_acoustic_impedance"]["hint"] == "above 0"


def test_u6_a_field_that_does_not_show_is_hidden_and_not_part_of_the_form():
    doc = example("perforated_lined_duct")
    html = ask("html", doc, "plate.facing")
    groups = html.split('<fieldset class="p2d-when"')[1:]
    hidden = {name for g in groups if " hidden disabled>" in g[:g.index("</fieldset>")] for name in ("open_area_ratio", "hole_spacing", "hole_pattern",
              "end_resistance_factor", "end_mass_factor", "porous_contact") if f'name="{name}"' in g[:g.index("</fieldset>")]}
    assert hidden == set(fields(doc, "plate.facing")) - shows(doc, "plate.facing") == {"open_area_ratio", "end_resistance_factor", "end_mass_factor"}
    assert "<details" in html and "<details open" not in html and 'type="button" data-ac-remove=' in html


def test_u7_the_page_offers_the_free_places_and_no_taken_one():
    doc = EVERYTHING()
    (form,) = ask("form", doc, "add_layer")["forms"]                                     # an absorber still has a region to go to
    assert [v for v, _t in form["fields"][0]["options"]] == ["", "absorber"] and "split the region in the document first" in ask("form", doc, "add_layer")["text"]
    less = without(doc, "perforated_plates", "acoustic_screens", "bonded_sheets")
    offered = [json.loads(v)["between"] for v, _text in fields(less, "add_layer")["place"]["options"] if v]
    onto = [p for p in simcase.acoustic_places(less)["places"] if A.moving_regions(sound(less)) & set(p["between"])]
    assert len(onto) == 1 and offered == [p["between"] for p in simcase.acoustic_places(less)["places"]]      # the face of the moving frame too
    one = apply(less, "add_layer", {"what": "screen", "place": place(less, "middle", "rear"), "specific_acoustic_impedance": "400 Pa s/m"})
    assert [json.loads(v)["between"] for v, _text in fields(one, "add_layer")["place"]["options"] if v] == [b for b in offered if b != ["middle", "rear"]]
    two = apply(one, "add_layer", {"what": "screen", "place": place(one, "background", "middle"), "surface_mass_density": "0.2 kg/m^2"})
    assert list(sound(two)["acoustic_screens"]) == ["screen", "screen_2"] and accepted(two) is None


def test_u12_a_cloth_and_a_plate_on_a_frame_that_moves():
    """The face of a moving frame takes both once the form is told how they sit on it; nothing is chosen for the user."""
    doc = without(EVERYTHING(), "perforated_plates", "acoustic_screens", "bonded_sheets")
    (region,) = A.moving_regions(sound(doc))
    (at,) = [p for p in simcase.acoustic_places(doc)["places"] if region in p["between"]]
    where = place(doc, *at["between"])
    cloth = {"what": "screen", "place": where, "specific_acoustic_impedance": "400 Pa s/m"}
    assert "cloth_contact" in shows(doc, "add_layer", {"what": "screen", "place": where}) and "cloth_contact" not in shows(
        doc, "add_layer", {"what": "screen", "place": place(doc, "middle", "rear")})
    assert "how the screen sits on the frame" in ask("submit", doc, "add_layer", fill=cloth)["error"]
    assert "needs its flow resistance" in ask("submit", doc, "add_layer", fill={
        "what": "screen", "place": where, "surface_mass_density": "0.2 kg/m^2", "cloth_contact": "bonded"})["error"]
    got = apply(doc, "add_layer", {**cloth, "cloth_contact": "bonded"})
    ((name, screen),) = sound(got)["acoustic_screens"].items()
    assert screen == {"specific_acoustic_impedance": "400 Pa s/m", "frame_contact": "bonded"} and accepted(got) is None
    assert ask("submit", got, f"screen.{name}")["doc"] == got
    plate = {"what": "plate", "place": where, "hole_diameter": "3 mm", "plate_thickness": "1 mm", "open_area_ratio": "0.05", "hole_ends": "computed_sharp_edges"}
    shown = shows(doc, "add_layer", {"what": "plate", "place": where})
    assert "frame_contact" in shown and "porous_contact" not in shown
    for how in ("bonded", "gap"):
        got = apply(doc, "add_layer", {**plate, "frame_contact": how})
        ((name, one),) = sound(got)["perforated_plates"].items()
        assert one["frame_contact"] == how and "porous_contact" not in one and accepted(got) is None
        assert ask("submit", got, f"plate.{name}")["doc"] == got
        still = apply(got, f"porous.{region}", {"frame": "limp"})                              # the frame no longer has a stiffness
        ((_name, one),) = sound(still)["perforated_plates"].items()
        assert one["porous_contact"] is (how == "bonded") and "frame_contact" not in one and accepted(still) is None


def test_u7_a_selection_the_geometry_has_is_used_by_its_name():
    doc = example("screen_absorber")
    del sound(doc)["acoustic_screens"]
    got = apply(doc, "add_layer", {"what": "screen", "place": place(doc, "cavity", "background"), "specific_acoustic_impedance": "400 Pa s/m"})
    assert list(sound(got)["acoustic_screens"]) == ["cloth"] and got["geometry"] == doc["geometry"]


@pytest.mark.parametrize("name, row, change, path, code", [
    ("perforated_absorber", "plate.plate", {"open_area_ratio": "0.2"}, "physics.sound.perforated_plates.plate.open_area_ratio", "E-DOMAIN"),
    ("perforated_absorber", "plate.plate", {"hole_diameter": "3 kg"}, "physics.sound.perforated_plates.plate.hole_diameter", "E-UNIT-DIMENSION"),
    ("screen_absorber", "screen.cloth", {"surface_mass_density": "-1 kg/m^2"}, "physics.sound.acoustic_screens.cloth.surface_mass_density", "E-DOMAIN"),
])
def test_u8_a_refusal_of_the_reader_stands_at_its_row(name, row, change, path, code):
    doc = apply(example(name), row, change)
    refusal = accepted(doc)
    assert (refusal.path, refusal.code) == (path, code)
    told = {"path": refusal.path, "detail": str(refusal), "code": refusal.code}
    assert [key for key, _label, text in ask("rows", doc, refusal=told) if text.endswith("⚠")] == [row]


def test_u8_the_warnings_of_plates_and_screens_name_their_rows():
    doc = example("perforated_absorber")
    sound(doc)["perforated_plates"]["plate"]["open_area_ratio"] = 0.005
    sound(doc)["prescribed_acoustic_pressure"]["left"] = "200 Pa"
    read = A.read(doc)
    rec = record(A.solve(read, A.mesh(read)))
    where = {w["code"]: w["path"] for w in rec["warnings"]}
    assert {"W-PERFORATED-PLATE-RANGE", "W-PERFORATED-PLATE-LEVEL"} <= set(where)
    assert set(ask("paths", doc, paths=[where["W-PERFORATED-PLATE-RANGE"], where["W-PERFORATED-PLATE-LEVEL"]])) == {"plate.plate"}
    share = next(v for label, v, _unit in rec["values"] if label.startswith("Share of that limit"))
    assert share > 100                                                                       # the warning's own measure
    doc = example("perforated_lined_duct")
    del sound(doc)["perforated_plates"]
    sound(doc)["acoustic_screens"] = {"facing": {"surface_mass_density": "0.5 kg/m^2"}}
    found = Document.from_dict(doc).diagnostics
    (path,) = {d.path for d in found if d.code == "W-POROUS-FRAME"}
    assert ask("paths", doc, paths=[path]) == ["porous.lining"]


@pytest.mark.parametrize("name, key, thing", [("perforated_absorber", "perforated_plates", "plate.plate"), ("perforated_lined_duct", "perforated_plates", "plate.facing"),
                                              ("screen_absorber", "acoustic_screens", "screen.cloth")])
def test_u9_remove_takes_the_thing_out_and_leaves_the_selection(name, key, thing):
    doc = example(name)
    got = ask("remove", doc, thing)
    want = copy.deepcopy(doc)
    del sound(want)[key]
    assert got["doc"] == want and accepted(want) is None
    assert thing.split(".")[1] in got["says"] and "no undo" in got["says"]


def test_u10_the_words_are_in_english_and_korean():
    _shell, words = page({"action": "strings"})
    assert sorted(words["ko"]) == sorted(words["en"])
    holes = lambda text: sorted(part.split("}")[0] for part in text.split("{")[1:])
    assert all(holes(words["ko"][k]) == holes(text) for k, text in words["en"].items())


# ----------------------------------------------------------------------------- the absorber and its moving frame

RIGID = {"model", "gas", "airflow_resistivity", "porosity", "tortuosity", "viscous_characteristic_length", "thermal_characteristic_length", "frame"}
MOVING = {"frame_mass_density", "frame_youngs_modulus", "poisson_ratio", "mechanical_loss_factor"}
FOAM = {"porosity": "0.97", "airflow_resistivity": "57000 Pa s/m^2", "tortuosity": "1.54", "viscous_characteristic_length": "24.6 um",
        "thermal_characteristic_length": "73.8 um", "frame_mass_density": "46 kg/m^3", "frame_youngs_modulus": "214 kPa", "poisson_ratio": "0.3",
        "mechanical_loss_factor": "0.115"}
FACE = "film:lining::background|lining"


def bare_tube() -> dict:
    """The duct of ``bonded_film_absorber`` with gas where the foam goes."""
    d = without(example(FILM), "porous_regions", "frame_mounting", "bonded_sheets")
    del d["materials"]["foam"]
    next(iter(d["geometry"]["components"].values()))["features"][0]["material"] = "air"
    assert accepted(d) is None
    return d


def built(**change) -> dict:
    """What a user fills in for the moving foam with a film."""
    return {"what": "absorber", "region": "lining", "model": "johnson_champoux_allard", **FOAM, "frame": "moving", "wall:lining:right": "bonded",
            "wall:lining:bottom": "sliding", "wall:lining:top": "sliding", FACE: "0.5 kg/m^2", **change}


def test_u5_a_moving_foam_with_a_film_built_on_the_page_is_the_shipped_document():
    want, got = example(FILM), apply(bare_tube(), "add_layer", built())
    assert accepted(got) is None
    assert got["materials"]["absorber"].pop("source") and want["materials"]["foam"].pop("source")
    assert list(got["materials"]) == ["air", "absorber"]
    got["materials"]["foam"] = got["materials"].pop("absorber")
    (feature,) = next(iter(got["geometry"]["components"].values()))["features"]
    assert feature["material"] == "absorber"
    feature["material"] = "foam"
    same_but_names(got, want)


def test_u6_an_absorbers_form_shows_what_its_choices_need():
    doc = example(FILM)
    walls = {"wall:lining:right", "wall:lining:bottom", "wall:lining:top"}
    face = "film:lining:face:background|lining"
    optional = {"static_thermal_permeability"}                                             # behind the closed More
    assert shows(doc, "porous.lining") == RIGID | MOVING | walls | {face} | optional
    assert shows(doc, "porous.lining", {"frame": "rigid"}) == RIGID | optional
    assert shows(doc, "porous.lining", {"frame": "limp"}) == RIGID | {"frame_mass_density"} | optional
    assert shows(doc, "porous.lining", {"model": "delany_bazley_miki"}) == {"model", "gas", "airflow_resistivity"}
    tube = bare_tube()
    jca = {"what": "absorber", "model": "johnson_champoux_allard"}
    assert shows(tube, "add_layer", jca) == {"what", "region"} | RIGID | optional
    assert shows(tube, "add_layer", {**jca, "frame": "moving"}) == {"what", "region"} | RIGID | MOVING | optional       # the region has the walls
    assert shows(tube, "add_layer", {**jca, "frame": "moving", "region": "lining"}) == {"what", "region"} | RIGID | MOVING | walls | {FACE} | optional
    assert all(f["value"] == "" for name, f in fields(tube, "add_layer").items() if name not in ("share_by", "gas"))


def test_u6_more_is_closed_but_for_a_value_or_a_refusal_inside():
    doc = example(FILM)
    more = lambda d, **k: fields(d, "porous.lining", **k)["static_thermal_permeability"]["more"]
    assert more(doc) == {"title": "More (1 optional)", "open": False}
    given = copy.deepcopy(doc)
    given["materials"]["foam"]["static_thermal_permeability"] = "8.9e-10 m^2"
    assert more(given)["open"] is True
    told = {"path": "materials.foam.static_thermal_permeability", "detail": "no", "code": "E-DOMAIN"}
    assert more(doc, refusal=told)["open"] is True and more(doc, refusal={**told, "path": "materials.foam.porosity"})["open"] is False


def test_u6_the_ranges_of_an_absorber_and_no_number_filled_in():
    from simcase import _porous_absorbers, quantities
    got = fields(bare_tube(), "add_layer")
    assert got["frame_youngs_modulus"]["hint"] == "usually 1000 to 1e7 Pa" and dict(quantities.quantity("frame_youngs_modulus").band)["abs_range"] == ("1e3", "1e7")
    assert got["poisson_ratio"]["hint"] == f"at least 0, at most {_porous_absorbers.FRAME_BOUNDS['poisson_ratio']}"
    assert got["mechanical_loss_factor"]["hint"] == f"at least 0, at most {_porous_absorbers.FRAME_BOUNDS['mechanical_loss_factor']:g}"
    assert (got["porosity"]["hint"], got["tortuosity"]["hint"]) == ("above 0, at most 1", "at least 1")
    for name in ("airflow_resistivity", "viscous_characteristic_length", "thermal_characteristic_length", "static_thermal_permeability", "frame_mass_density"):
        assert got[name]["hint"] == "above 0" and quantities.quantity(name).band is None, name
    text = ask("html", bare_tube(), "add_layer")
    assert "Doutres" in text and "Allard" in text


@pytest.mark.parametrize("left_out, words", [("region", "the region"), ("model", "the model"), ("frame", "what the frame does"), ("porosity", "the porosity"),
                                             ("frame_youngs_modulus", "young's modulus"), ("wall:lining:right", "sits on the wall right")])
def test_u6_an_absorber_is_not_added_with_an_answer_missing(left_out, words):
    fill = {k: v for k, v in built().items() if k != left_out}
    if left_out == "region":
        fill = {k: v for k, v in fill.items() if ":" not in k}
    if left_out == "model":
        fill = {k: fill[k] for k in ("what", "region", "airflow_resistivity")}
    if left_out == "frame":
        fill = {k: v for k, v in fill.items() if ":" not in k and k not in MOVING}
    got = ask("submit", bare_tube(), "add_layer", fill=fill)
    assert words in got.get("error", ""), got


def test_u5_the_frame_changes_by_its_one_choice_and_leaves_nothing_behind():
    doc = example(FILM)
    still = apply(doc, "porous.lining", {"frame": "rigid"})
    assert not {"frame_mounting", "bonded_sheets"} & set(sound(still)) and sound(still)["porous_regions"]["lining"]["frame"] == "rigid"
    assert still["materials"] == doc["materials"] and accepted(still) is None                 # the material keeps the frame's values
    unused = [d.path for d in Document.from_dict(still).diagnostics if d.code == "I-UNUSED-PROPERTY"]
    assert unused and set(ask("paths", still, paths=unused)) == {"porous.lining"}
    again = apply(still, "porous.lining", {k: v for k, v in built(**{FACE: ""}).items() if k in ("frame",) or k.startswith("wall:")})
    assert "bonded_sheets" not in sound(again) and sound(again)["frame_mounting"] == sound(doc)["frame_mounting"] and accepted(again) is None
    film = apply(again, "porous.lining", {"film:lining:face:background|lining": "0.5 kg/m^2"})
    same_but_names(film, doc)
    drifts = apply(doc, "porous.lining", {"frame": "limp"})
    assert sound(drifts)["porous_regions"]["lining"]["frame"] == "limp" and "frame_mounting" not in sound(drifts) and accepted(drifts) is None
    simple = apply(doc, "porous.lining", {"model": "delany_bazley_miki", "airflow_resistivity": "10 kPa s/m^2"})
    assert sound(simple)["porous_regions"]["lining"] == {"model": "delany_bazley_miki", "gas": "air"} and accepted(simple) is None


def test_u5_two_moving_foams_share_a_wall_and_one_can_stop():
    doc = DRAWN()
    both = apply(doc, "porous.upper", {"frame": "moving", "wall:upper:right": "bonded", "wall:upper:top": "sliding"})
    assert sound(both)["frame_mounting"] == {"bottom": "bonded", "right": "bonded", "top": "sliding"} and accepted(both) is None
    one = apply(both, "porous.lower", {"frame": "rigid"})
    assert sound(one)["frame_mounting"] == {"right": "bonded", "top": "sliding"} and accepted(one) is None


def test_u8_a_frame_property_and_a_mounting_land_at_the_absorber():
    doc = example(FILM)
    paths = ["materials.foam.frame_youngs_modulus", "physics.sound.frame_mounting", "physics.sound.frame_mounting.right", "physics.sound.bonded_sheets.face",
             "physics.sound.bonded_sheets.face.surface_mass_density", "physics.sound.porous_regions.lining.frame"]
    assert ask("paths", doc, paths=paths) == ["porous.lining"] * len(paths)
    doc["materials"]["foam"]["frame_youngs_modulus"] = "60 MPa"
    (found,) = [d for d in Document.from_dict(doc).diagnostics if d.code == "W-MAGNITUDE"]
    assert ask("paths", doc, paths=[found.path]) == ["porous.lining"]


def test_u9_remove_gives_the_region_back_its_gas():
    doc = example(FILM)
    got = ask("remove", doc, "porous.lining")
    want = copy.deepcopy(doc)
    for key in ("porous_regions", "frame_mounting", "bonded_sheets"):
        del sound(want)[key]
    next(iter(want["geometry"]["components"].values()))["features"][0]["material"] = "air"
    assert got["doc"] == want and accepted(want) is None and "foam" in got["says"]
    both = apply(DRAWN(), "porous.upper", {"frame": "moving", "wall:upper:right": "bonded", "wall:upper:top": "sliding"})
    left = ask("remove", both, "porous.lower")["doc"]
    assert sound(left)["frame_mounting"] == {"right": "bonded", "top": "sliding"} and accepted(left) is None


def test_a8_a_round_tube_takes_a_moving_foam_on_the_page_too():
    """The same clicks in an axisymmetric document; the page asks for the wall and the end, not for the axis."""
    d = bare_tube()
    (tube,), e = d["geometry"]["components"].values(), sound(d)
    tube.update(dimension="axisymmetric", domain={"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 100})
    tube.pop("depth", None)
    tube["features"][0].update(x=0, y=50, w=20, h=50)
    e.update(prescribed_acoustic_pressure={"bottom": "1 Pa"}, slip_walls=["right", "top"], absorption={"at": "bottom"})
    face = "film:lining::background|lining"
    fill = {k: v for k, v in built().items() if ":" not in k} | {"wall:lining:right": "sliding", "wall:lining:top": "bonded", face: "0.5 kg/m^2"}
    assert {name for name in shows(d, "add_layer", fill) if ":" in name} == {"wall:lining:right", "wall:lining:top", face}
    got = apply(d, "add_layer", fill)
    assert accepted(got) is None
    read = A.read(got)
    rec = record(A.solve(read, A.mesh(read)))
    values = {label: v for label, v, _unit in rec["steps"]["values"][1]}
    assert values["Of the porous dissipation, in the porous frame over the revolution"] > 0 and rec["steps"]["balance"][1]["ratio"] <= A.CLOSURE_BOUND
    assert rec["mesh"]["coordinates"] == ["r", "z"] and page({"action": "check_record", "record": rec}) == {"ok": True}
    assert abs(
        values["Sound absorption coefficient at bottom"] - 0.9624) < 1e-3


# -- on the Studio of 2027-01-01: text typed and not applied, reasons of accepted warnings, the cut line (gates M3, M6 to M8)
def form_tags(doc, row, layout):
    return re.findall(r"<form ([^>]*)>", page({"action": "html", "doc": doc, "row": row, "layout": layout}))


@pytest.mark.parametrize("name,row", [("perforated_absorber", "plate.plate"), ("screen_absorber", "screen.cloth"), (FILM, "porous.lining"),
                                      ("everything", "add_layer")])
def test_m3_a_form_is_the_same_form_before_and_after_the_checks_answer(name, row):
    """The page keeps typed text by the form's attributes: what the server finds in the geometry must not be one of them."""
    doc = EVERYTHING() if name == "everything" else example(name)
    layout = simcase.acoustic_places(doc)
    before, after = form_tags(doc, row, None), form_tags(doc, row, layout)
    assert before == after and len(after) == 1
    assert ("data-adds" in after[0]) == (row == "add_layer")                                    # never text that waits to be applied


@pytest.mark.parametrize("name,row,key,code,fill", [
    ("perforated_absorber", "plate.plate", ("perforated_plates", "plate"), "W-PERFORATED-PLATE-LEVEL", {"plate_thickness": "0.7 mm"}),
    ("screen_absorber", "screen.cloth", ("acoustic_screens", "cloth"), "W-MAGNITUDE", {"specific_acoustic_impedance": "500 Pa s/m"}),
    (FILM, "porous.lining", ("porous_regions", "lining"), "W-POROUS-MESH", {"porosity": "0.9"})])
def test_m6_a_reason_stays_with_the_values_it_was_given_for(name, row, key, code, fill):
    doc = example(name)
    sound(doc)[key[0]][key[1]]["accept"] = {code: "looked at"}
    assert json.dumps(ask("submit", doc, row)["doc"]) == json.dumps(doc)
    changed = ask("submit", doc, row, fill=fill)["doc"]
    assert changed != doc and "accept" not in sound(changed)[key[0]][key[1]]


def test_m8_a_cut_line_has_a_displacement_in_the_frame_only():
    result, rec = solved(FILM)
    rec = {**rec, "mesh": {**rec["mesh"], **regions_of(result, rec["mesh"])}}                      # as the run's child process sends it
    nodes = np.frombuffer(base64.b64decode(rec["mesh"]["nodes"]), dtype="<f8").reshape(-1, 2)
    y = float(nodes[:, 1].min() + 0.37 * np.ptp(nodes[:, 1]))
    rows = page({"action": "cut", "record": rec, "from": [float(nodes[:, 0].min()), y], "to": [float(nodes[:, 0].max()), y]})
    beside = {region: {r["u"] is None for r in rows if r["region"] == region} for region in ("background", "lining")}
    assert beside == {"background": {True}, "lining": {False}}
    largest = max(r["u"] for r in rows if r["u"] is not None)
    size = np.sqrt((np.abs(result.arrays()["frame_displacement"][-1]) ** 2).sum(axis=1))
    assert 0.5 * np.nanmax(size) < largest < 1.01 * np.nanmax(size)                              # a quadratic passes its nodes' largest by a little


def test_u7_each_regions_share_of_the_area():
    """A tube of 100 by 20 mm: the gas up to 25 mm, two regions of 10 and 15 mm, and the foam over the last 50 mm."""
    assert simcase.acoustic_places(EVERYTHING())["area_share"] == pytest.approx({"background": 0.25, "middle": 0.10, "rear": 0.15, "lining": 0.50}, rel=1e-12)


def test_u9_a_plate_no_longer_touches_an_absorber_that_was_removed():
    doc = example("perforated_lined_duct")
    (region,), (plate,) = sound(doc)["porous_regions"], sound(doc)["perforated_plates"]
    assert sound(doc)["perforated_plates"][plate]["porous_contact"] is True
    left = ask("remove", doc, f"porous.{region}")["doc"]
    assert "porous_contact" not in sound(left)["perforated_plates"][plate] and accepted(left) is None
    # another absorber on the plate's other side: it still touches one
    both = EVERYTHING()
    del sound(both)["bonded_sheets"]
    for name in ("middle", "rear"):
        sound(both)["porous_regions"][name] = {"model": "delany_bazley_miki", "gas": "air"}
    sound(both)["perforated_plates"]["plate"]["porous_contact"] = True
    one = ask("remove", both, "porous.rear", button="rear")["doc"]
    assert sound(one)["perforated_plates"]["plate"]["porous_contact"] is True
    assert "porous_contact" not in sound(ask("remove", one, "porous.middle", button="middle")["doc"])["perforated_plates"]["plate"]


def test_u9_a_film_that_an_absorber_was_put_against_can_be_removed():
    """The gas before the film becomes an absorber: no field holds the film any more, and the run refuses it."""
    start = EVERYTHING()
    del sound(start)["perforated_plates"]
    assert ask("remove", start, "porous.lining", button="lining")["buttons"] == ["lining"]       # a film on the gas has its field
    full = {"what": "absorber", "region": "rear", "model": "delany_bazley_miki", "airflow_resistivity": "20000 Pa s/m^2"}
    got = ask("submit", start, "add_layer", fill=full)["doc"]
    assert "bonded_sheets.face" in str(accepted(got)) and ask("paths", got, paths=["physics.sound.bonded_sheets.face"]) == ["porous.lining"]
    answer = ask("remove", got, "porous.lining", button="face")
    assert answer["buttons"] == ["face", "lining"] and "between two absorbers" in answer["says"]
    assert "bonded_sheets" not in sound(answer["doc"]) and "bonded_sheets" not in str(accepted(answer["doc"]))
    assert {**sound(got), "bonded_sheets": None} == {**sound(answer["doc"]), "bonded_sheets": None}
    assert answer["doc"]["geometry"] == got["geometry"]
