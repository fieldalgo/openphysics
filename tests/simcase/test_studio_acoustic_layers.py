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
    for row in [r[0] for r in ask("rows", doc)]:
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
    assert shows(gas, "add_layer", {"what": "plate"}) == {"what", "place"} | IN_GAS
    assert shows(gas, "add_layer", {"what": "screen"}) == {"what", "place", "specific_acoustic_impedance", "surface_mass_density"}
    assert shows(foam, "add_layer", {"what": "plate"}) == {"what", "place"} | IN_GAS                    # the place says whether it can touch
    assert shows(foam, "add_layer", {"what": "plate", "place": place(foam, "lining", "background")}) == {"what", "place", "porous_contact"} | IN_GAS
    for name, f in fields(foam, "add_layer").items():
        assert f["value"] == ("open_area_ratio" if name == "share_by" else ""), name                    # nothing is chosen for the user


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
    assert ask("form", doc, "add_layer")["forms"] == [] and "split the region in the document first" in ask("form", doc, "add_layer")["text"]
    less = without(doc, "perforated_plates", "acoustic_screens", "bonded_sheets")
    offered = [json.loads(v)["between"] for v, _text in fields(less, "add_layer")["place"]["options"] if v]
    assert offered == [["background", "middle"], ["middle", "rear"]]                              # not the face of the moving frame
    one = apply(less, "add_layer", {"what": "screen", "place": place(less, "middle", "rear"), "specific_acoustic_impedance": "400 Pa s/m"})
    assert [json.loads(v)["between"] for v, _text in fields(one, "add_layer")["place"]["options"] if v] == [["background", "middle"]]
    two = apply(one, "add_layer", {"what": "screen", "place": place(one, "background", "middle"), "surface_mass_density": "0.2 kg/m^2"})
    assert list(sound(two)["acoustic_screens"]) == ["screen", "screen_2"] and accepted(two) is None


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
