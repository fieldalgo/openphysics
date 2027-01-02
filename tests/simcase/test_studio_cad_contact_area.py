# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record's optional ``contacts_without_area`` (cad_document_v17.md section 13): a current over an edge or a point where two
conductors meet, which another body bonded to both keeps whole in the mesh. The model is a checkerboard of four blocks of
1 x 1 x 0.25 mm: two conductors meet at a corner and carry nothing in truth. The judgement itself is tested in
``test_contact_without_area.py``; here are the ways a CAD study solves a current, and what becomes of the note."""
import itertools
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.sparse.csgraph import connected_components

import test_studio_cad_study as cad
import test_studio_cad_thermoelastic as te
import simcase
from simcase.studio import cad_contact_area, cad_reuse, cad_study, cad_sweep
from test_studio_cad_study import native  # noqa: F401

KEY, SHARE = cad_contact_area.KEY, "contact_without_area_share"
STATIC = Path(cad_study.__file__).parent / "static"
#: a conductivity that falls with the temperature, as a table: the electric and the heat solve loop
TABLE = {"kelvin": [250.0, 900.0], "values": [1.2e6, 4e5]}
#: a filling that joins the two conductors when it is warm (a seventh of theirs), not at the start (a 200th)
JOINS = {"kelvin": [250.0, 300.0, 390.0, 600.0], "values": [5e3, 5e3, 1.5e5, 1.5e5]}
TIMES = dict(initial_kelvin=300.0, time=dict(end_s=2.0, steps=2))
GOOD, FILL = "mat90", "mat98"


@pytest.fixture(autouse=True)
def nothing_kept():
    cad_reuse.STORE.clear()
    yield
    cad_reuse.STORE.clear()


def blocks(places, depth=0.25):
    """A document's commands with one block per ``(x0, x1, y0, y1)``, and each block's ``(body, its faces by name)``."""
    commands, made, n = [], [], 1
    for x0, x1, y0, y1 in places:
        sketch, extrude, body = f"sketch{n}", f"extrude{n + 1}", f"body{n + 2}"
        corners = [("a", x0, y0), ("b", x1, y0), ("c", x1, y1), ("d", x0, y1)]
        commands += [dict(op="sketch", id=sketch, plane="XY", arcs=[], circles=[],
                          points=[dict(id=f"{sketch}-{k}", xy=[float(x), float(y)]) for k, x, y in corners],
                          lines=[dict(id=f"{sketch}-{side}", start=f"{sketch}-{a}", end=f"{sketch}-{b}") for side, a, b in
                                 (("low", "a", "b"), ("right", "b", "c"), ("high", "c", "d"), ("left", "d", "a"))],
                          constraints=[dict(id=f"{sketch}-{k}{axis}", kind="coordinate", point=f"{sketch}-{k}", axis=axis, value=v)
                                       for k, x, y in corners for axis, v in (("x", x), ("y", y))]),
                     dict(op="extrude", id=extrude, sketch=sketch, body=body, operation="new", depth=depth, flip=False)]
        made.append((body, {side: f"{body}/{extrude}/{sketch}/side/{sketch}-{side}" for side in ("left", "right", "low", "high")}))
        n += 3
    return dict(format="openphysics-cad", version=5, name="Blocks", unit="mm", next_id=n, workplanes=[], commands=commands,
                conditions=[]), made


def board(study, monkeypatch, *, second=(1, 2, 1, 2), fill=True, fill_sigma=None, sigma=1e6, kelvin=300.0, conditions=(), also=(), **entry):
    """The checkerboard: conductors ``body3`` and ``body6``, and insulators (or ``fill_sigma``) in the other two squares."""
    model, made = blocks([(0, 1, 0, 1), second] + ([(1, 2, 0, 1), (0, 1, 1, 2)] if fill else []))
    monkeypatch.setitem(cad.FIXTURES, "blocks", model)
    left, right = made[0][1]["left"], made[1][1]["right"]
    ends = [dict(id="bc91", kind="potential", volts=1e-3, faces=[left]), dict(id="bc92", kind="potential", volts=0.0, faces=[right])]
    if study["kind"] != "electric":
        ends.append(dict(id="bc94", kind="fixed_temperature", kelvin=kelvin, faces=[left, right]))
    solid = te.SYNTHETIC if study["kind"] == "thermo_structural" else {}
    doc = cad.document("blocks", [*ends, *conditions], study, bodies=[
        dict(body=body, material=GOOD if i < 2 else FILL) for i, (body, _) in enumerate(made)],
        materials=[cad.material(GOOD, electrical_conductivity=sigma, **solid)] + (
            [cad.material(FILL, electrical_conductivity=fill_sigma, **solid)] if fill else []))
    return dict(doc, version=17, studies=[*doc["studies"], *also], **entry)


def record_of(doc, h=0.5):
    """``cad_study.run`` with the solve in this process, not in a child of its own, which takes most of a small run's time."""
    checked = cad_study.check(doc, "study99", h, None)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, cad.Jobs())
    assert meshed.get("ok", True), meshed
    plan = cad_reuse.plan(meshed["inputs"], meshed, enabled=True)
    solved = cad_study.solve(*json.loads(json.dumps([meshed["volume"], meshed["inputs"]])), reuse=plan.child())
    assert "refused" not in solved, solved
    reused = plan.finish(solved)
    record = cad_study.record("0" * 32, doc, checked["study"], meshed["built"], json.loads(json.dumps(solved)), checked["prepared"]["solid"],
                              meshed["meshes"])
    return dict(record, measured=dict(reuse=reused))


def meaning(record):
    return {k: v for k, v in record.items() if k not in ("run", "measured")}


def read(records):
    """Whether Studio's readers take each record, and the note's words in English where it has one."""
    script = f"""import {{isCadStudyRecord,isCadStructuralRecord}} from {json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())};
      import {{contactAreaText}} from {json.dumps((STATIC / 'workspace-cad-touching.mjs').as_uri())};
      import {{cadRecordSummary}} from {json.dumps((STATIC / 'workspace-cad-summary.mjs').as_uri())};
      import fs from 'node:fs'; console.log(JSON.stringify(JSON.parse(fs.readFileSync(0,'utf8')).map(r=>
       [!!(isCadStudyRecord(r)||isCadStructuralRecord(r)),contactAreaText(r)?.en??null,cadRecordSummary(r).at(-1)])));"""
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], input=json.dumps([{k: v for k, v in r.items() if k != "measured"} for r in records]), capture_output=True,
                              text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_a_filled_corner_is_told_and_an_empty_one_carries_nothing(native, monkeypatch):  # noqa: F811
    record = record_of(board(dict(kind="electric"), monkeypatch))
    note = record[KEY]
    assert list(note) == ["bodies", "at_mm", "share"] and note["bodies"] == ["body3", "body6"]
    assert note["at_mm"][:2] == pytest.approx([1, 1]) and 0 <= note["at_mm"][2] <= 0.25
    assert note["share"] == pytest.approx(1, abs=1e-9) and record["values"]["conditions"]["bc91"]["a"] > 0.04
    keys = list(record)
    assert keys[keys.index(KEY) - 1] == "versions" and keys[keys.index(KEY) + 1] == "values"
    assert cad_sweep.record_summary(record)[-1] == [SHARE, note["share"]] and cad_sweep.summary_unit(SHARE) is None
    empty = record_of(board(dict(kind="electric"), monkeypatch, fill=False))
    assert KEY not in empty and abs(empty["values"]["conditions"]["bc91"]["a"]) < 1e-12
    (taken, words, last), (_, silent, _) = read([record, empty])
    assert taken and words.startswith("body3 and body6 touch only along an edge or at a point, near (1, 1, ") and last == [SHARE, note["share"]]
    assert silent is None
    # not in another place, and nothing but what it is; the bodies need not balance one by one for the note only, all together always
    rest = {k: v for k, v in record.items() if k != KEY}
    values = json.loads(json.dumps(record["values"]))
    free = next(face for face in values["outward_a"] if values["outward_a"][face] == 0.0 or abs(values["outward_a"][face]) < 1e-12)
    values["outward_a"][free] += 1e-3
    values["balance_a"] += 1e-3
    assert [taken for taken, *_rest in read([rest, dict(record, values=values)])] == [False, False]
    bad = [{KEY: note, **rest}, dict(rest, **{KEY: note})] + [dict(record, **{KEY: dict(note, **change)}) for change in (
        dict(bodies=[]), dict(bodies=["body6", "body3"]), dict(bodies=["body3", "body9"]), dict(at_mm=[1, 1]), dict(share=0.01),
        dict(share=None), dict(more=1))]
    assert [taken for taken, *_rest in read([r for r in bad if r[KEY]["bodies"]])] == [False] * (len(bad) - 1)


def test_the_split_of_the_nodes_does_not_reach_every_contact(native, monkeypatch):  # noqa: F811
    """A third conductor that is bonded to one and set apart from the other keeps the edge whole with the insulator on the far
    side. With each filling bonded to one conductor only, the edge is split and nothing passes."""
    apart = lambda *pairs: [dict(bodies=list(pair), state="separated") for pair in pairs]
    bodies = [dict(body=f"body{n}", material=m) for n, m in ((3, GOOD), (6, GOOD), (9, GOOD), (12, FILL))]
    doc = board(dict(kind="electric"), monkeypatch, interfaces=apart(("body6", "body9")))
    assert record_of(dict(doc, bodies=bodies))[KEY]["share"] == pytest.approx(1, abs=1e-9)
    record = record_of(dict(doc, interfaces=apart(("body3", "body9"), ("body6", "body12"))))
    assert KEY not in record and abs(record["values"]["conditions"]["bc91"]["a"]) < 1e-12


HEAT = dict(id="study98", name="Heat", kind="joule")
HELD = dict(id="bc95", kind="fixed", faces=["body3/extrude2/sketch1/side/sketch1-left"])
OVER = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98")
TWO_WAY = dict(OVER, coupling=dict(thermoelastic=True, tolerance_k=1e-6, relaxation=0.5))
WARMS = dict(initial_kelvin=300.0, time=dict(end_s=0.5, steps=5))
STUDIES = {
    "joule": (dict(kind="joule"), {}, ["electric"]),
    "joule on two meshes": (dict(kind="joule", electric_mesh=dict(h_mm=1.0)), {}, None),
    "transient joule": (dict(kind="joule", **TIMES), {}, None),
    "coupled joule": (dict(kind="joule"), dict(sigma=TABLE, fill_sigma=1.0), None),
    "coupled transient joule": (dict(kind="joule", **TIMES), dict(sigma=TABLE), None),
    "a structure over joule": (OVER, dict(also=[HEAT]), ["electric", "heat"]),
    "a structure over coupled joule": (OVER, dict(also=[HEAT], sigma=TABLE), ["coupled"]),
    "thermoelastic over joule": (TWO_WAY, dict(also=[dict(HEAT, **TIMES)]), None),
    "thermoelastic over coupled joule": (TWO_WAY, dict(also=[dict(HEAT, **TIMES)], sigma=TABLE), None),
}


@pytest.mark.parametrize("name", STUDIES)
def test_every_study_that_solves_a_current_tells_of_it(native, monkeypatch, name):  # noqa: F811
    """And it stays where a second run takes the kept electric solve, or the kept loop, in place of its own."""
    study, more, kept = STUDIES[name]
    doc = board(study, monkeypatch, conditions=[HELD] if study["kind"] == "thermo_structural" else (), **more)
    record = record_of(doc)
    assert record[KEY]["bodies"] == ["body3", "body6"] and record[KEY]["share"] == pytest.approx(1, abs=1e-3)
    [(taken, words, last)] = read([record])
    # a record whose current goes from body to body where no interface gives it is read for its note
    assert taken and "a current passes there" in words and last == [SHARE, record[KEY]["share"]]
    if kept:
        again = record_of(doc)
        assert [e["of"] for e in again["measured"]["reuse"]["reused"] if e["stage"] == "solve"] == kept
        assert meaning(again) == meaning(record)


@pytest.mark.parametrize("study, more", [(dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=0.12, steps=5)), {}), (TWO_WAY, dict(also=[dict(HEAT, **WARMS)], conditions=[HELD]))],
                         ids=["joule", "thermoelastic"])
def test_every_interval_of_a_transient_is_looked_at(native, monkeypatch, study, more):  # noqa: F811
    """The filling joins the conductors in the last interval, whose currents the record keeps, and did not in the first."""
    looks, see = [], cad_contact_area.Look.see
    monkeypatch.setattr(cad_contact_area.Look, "see", lambda self, *solve: (see(self, *solve), looks.append(self.contacts.weight(
        self.last[0], self.last[1], self.terminals)))[0])
    record = record_of(board(study, monkeypatch, fill_sigma=JOINS, kelvin=400.0, **more))
    assert len(looks) == WARMS["time"]["steps"] and looks[-1] is None
    assert record[KEY]["share"] == max(found[0] for found in looks if found) > 0.5


def test_the_largest_share_of_the_solves_is_told(monkeypatch):
    """Two conducting tetrahedra of bodies ``a`` and ``c``; the insulator ``b`` is left out of what the judgement gets."""
    mesh = SimpleNamespace(bodies=["a", "b", "c"], regions=np.array([0, 1, 2]), cells=np.arange(12).reshape(3, 4), nodes=np.zeros((12, 3)),
                           exposed={"a/x/1": np.array([[0, 1, 2]])},
                           sides={b: {"side": np.array([[i, i + 1, i + 2]])} for b, i in (("a", 0), ("b", 4), ("c", 8))})
    sigma, asked = dict(a=1.0, b=None, c=2.0), []
    look = cad_contact_area.Look(mesh, dict(electric=dict(sigma=sigma, potentials=dict(bc1=dict(faces=["a/x/1"]), bc2=dict(faces=["c/x/1"])))))
    shares = iter([0.01, 0.2, 0.05])
    monkeypatch.setattr(simcase, "ContactsWithoutArea", lambda part: SimpleNamespace(weight=lambda s, j, ends, skip: asked.append(
        (part.tets.tolist(), part.regions.tolist(), s.tolist(), {k: v.tolist() for k, v in ends.items()}, skip.tolist())) or (next(shares), "c", "a", [1e-3, 0, 2e-3], None)))
    assert look.note() is None
    for k, told in ((1.0, None), (2.0, 0.2), (2.0, 0.2), (3.0, 0.2)):                 # the same current again is not looked at
        look.see(sigma, SimpleNamespace(current_density=np.full((3, 3), k)))
        assert look.note() == (told and dict(bodies=["a", "c"], at_mm=[1.0, 0.0, 2.0], share=told))
    assert [(*a[:2], pytest.approx(a[2]), *a[3:]) for a in asked] == [([[0, 1, 2, 3], [8, 9, 10, 11]], [0, 2], [1.0, 2.0], dict(bc1=[0, 1, 2]), [3, 7, 11])] * 3


def test_conductors_with_an_area_are_not_told_from_the_layer_by_the_sides_either(native, monkeypatch):  # noqa: F811
    """The judgement gets the tetrahedra by the sides of the bodies only, and nodes further in are not taken for contacts."""
    checked = cad_study.check(board(dict(kind="electric"), monkeypatch, second=(1, 2, 0.5, 2), fill=False), "study99", 0.125, None)
    meshed = cad_study.mesh_run(checked, cad.Jobs())
    mesh, sigma = cad_study.Mesh(meshed["volume"], meshed["inputs"]), meshed["inputs"]["electric"]["sigma"]
    electric, _, values = cad_study.solve_electric(mesh, meshed["inputs"])
    look = cad_contact_area.Look(mesh, meshed["inputs"])
    look.see(sigma, electric)
    assert look.keep.sum() < len(mesh.cells) and len(look.inside) and values["conditions"]["bc91"]["a"] > 0.02
    assert look.found is None


def grid(size, hollow=lambda place: np.zeros(len(place), dtype=bool)):
    """The nodes of a box of ``size`` cells of side 1, six tetrahedra to a cell, and the corner of each tetrahedron's cell."""
    points = np.stack(np.meshgrid(*[np.arange(n + 1) for n in size], indexing="ij"), axis=-1).reshape(-1, 3)
    place = points[(points < size).all(axis=1)]
    place = place[~hollow(place)]
    number = lambda p: p @ [(size[1] + 1) * (size[2] + 1), size[2] + 1, 1]
    cells = [np.stack([number(place + np.sum(np.eye(3, dtype=int)[list(way[:k])], axis=0, initial=0)) for k in range(4)], axis=1)
             for way in itertools.permutations(range(3))]
    return points, np.concatenate(cells), np.concatenate([place] * 6)


@pytest.mark.parametrize("by_the_sides, further_in, told", [(1e5, 1e2, True), (1e4, 1e7, False)], ids=["would be missed", "would be false"])
def test_a_conductivity_that_varies_in_a_body_is_judged_by_the_mean_over_all_of_it(by_the_sides, further_in, told, monkeypatch):
    """A checkerboard of 8 x 8 x 8 cells to a body, its conductors at 1e6 S/m. By the sides of the bodies alone the filling joins
    them (a tenth) or does not (a hundredth); by its geometric mean it is the other way round."""
    points, cells, place = grid((16, 16, 8))
    regions = np.array([[0, 2], [3, 1]])[place[:, 0] // 8, place[:, 1] // 8]
    sides = {}
    for body, (x, y) in enumerate(((0, 0), (8, 8), (0, 8), (8, 0))):
        low, high = np.array([x, y, 0]), np.array([x + 8, y + 8, 8])
        mine = ((points >= low) & (points <= high)).all(axis=1)
        sides["abcd"[body]] = {"side": np.flatnonzero(mine & ((points == low) | (points == high)).any(axis=1))}
    ends = [np.flatnonzero((points[:, 0] == x) & (points[:, 1] <= high) & (points[:, 1] >= low)) for x, low, high in ((0, 0, 8), (16, 8, 16))]
    mesh = SimpleNamespace(nodes=points * 1e-3, cells=cells, regions=regions, bodies=list("abcd"), sides=sides,
                           exposed={"a/x/1": ends[0], "b/x/1": ends[1]})
    inputs = dict(electric=dict(sigma=dict(a=1e6, b=1e6, c=1e5, d=1e5), potentials=dict(bc1=dict(faces=["a/x/1"]), bc2=dict(faces=["b/x/1"]))))
    near = np.isin(cells, np.concatenate([side["side"] for side in sides.values()])).any(axis=1)
    sigma = np.where(regions < 2, 1e6, np.where(near, by_the_sides, further_in))
    current = SimpleNamespace(current_density=np.where((regions < 2)[:, None], [1.0, 1.0, 0.0], 0.0))

    def note():
        look = cad_contact_area.Look(mesh, inputs)
        look.see(sigma, current)
        return look.found
    layer = note()
    monkeypatch.setattr(cad_contact_area, "_layer", lambda mesh, conducting: (conducting, None))
    whole = note()
    assert (layer is not None) == (whole is not None) == told
    assert not told or (layer[:3] == whole[:3] and layer[0] > 0.01)


def test_the_layers_around_a_cavity_are_one_body():
    """A cube of 8 x 8 x 8 cells with a hole of 2 x 2 x 2: the layer by its outer side and that by the hole's do not meet."""
    points, cells, _ = grid((8, 8, 8), lambda place: ((place >= 3) & (place < 5)).all(axis=1))
    outer = np.flatnonzero(((points == 0) | (points == 8)).any(axis=1))
    inner = np.flatnonzero(((points >= 3) & (points <= 5)).all(axis=1) & ((points == 3) | (points == 5)).any(axis=1))
    mesh = SimpleNamespace(nodes=points * 1.0, cells=cells, regions=np.zeros(len(cells), dtype=int), sides={"a": {"out": outer, "hole": inner}})
    keep, inside = cad_contact_area._layer(mesh, np.ones(len(cells), dtype=bool))
    alone = np.isin(cells, np.concatenate([outer, inner])).any(axis=1)
    pieces = lambda part: len(np.unique(connected_components(cad_contact_area._graph(cells[part], len(points)), directed=False)[1][np.unique(cells[part])]))
    assert pieces(alone) == 2 and pieces(keep) == 1 and alone.sum() < keep.sum() < len(cells)
    assert not np.isin(inside, np.concatenate([outer, inner])).any()
