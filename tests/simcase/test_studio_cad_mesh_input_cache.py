# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The kept meshing input (tools/studio_cad/mesh_input.rs).

The reply of a ``--plc`` replay is kept in the server's import cache and given again for a document of the same
geometry, sizes and options: a run with another material, load or study does not replay the commands again. No
reply, mesh key or record depends on it. Each reply here is compared with the one without a cache, and each test
says whether the kept reply was used: an entry the worker writes again is a new file, one it reads is not.

The tests need the CAD worker (and the last one the compiled mesher); without them they are skipped, not passed.
"""
import copy
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_heat, cad_mesh, cad_replay, cad_study

DATA = Path(__file__).parent / "data"
PAIR = json.loads((DATA / "cad_assembly_pair.json").read_text())
H = 4.0


@pytest.fixture(autouse=True)
def cache(monkeypatch, tmp_path):
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    where = tmp_path / "cache"
    where.mkdir()
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(where))
    return where


def part():
    """An imported box (the file of two solids, its first) and a fixed temperature on one of its faces."""
    text = (DATA / "cad_step" / "two_solids.step").read_bytes().decode()
    sha256, size = cad_replay.text_digest(text)
    solids = cad_replay.step_list("two_solids.step", text)["solids"]
    doc = {"format": "openphysics-cad", "version": 16, "name": "Two solids", "unit": "mm", "next_id": 20,
           "files": [{"id": "file1", "name": "two_solids.step", "sha256": sha256, "bytes": size, "text": text}],
           "workplanes": [],
           "commands": [{"op": "import", "id": f"import{2 * k + 2}", "file": "file1", "body": f"body{2 * k + 3}",
                         "item": s["item"], "occurrence": s["occurrence"]} for k, s in enumerate(solids)],
           "materials": [{"id": "mat10", "name": "k10", "thermal_conductivity": 10.0}],
           "bodies": [{"body": f"body{2 * k + 3}", "material": "mat10"} for k in range(len(solids))],
           "interfaces": [], "conditions": [], "studies": []}
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    faces = [[f["reference"] for f in b["face_table"]] for b in reply["bodies"]]
    doc["conditions"] = [fixed(12, 400.0, faces[0][0]), fixed(13, 300.0, faces[1][0])]
    return doc, faces


def fixed(n, kelvin, *faces):
    return {"id": f"bc{n}", "kind": "fixed_temperature", "kelvin": kelvin, "faces": list(faces), "unresolved": []}


def plc(doc, **options):
    options.setdefault("h_mm", H)
    return json.dumps(cad_replay.replay(copy.deepcopy(doc), for_mesh=True, **options), sort_keys=True)


def without_cache(doc, monkeypatch, **options):
    with monkeypatch.context() as m:
        m.setenv("OPENPHYSICS_CAD_CACHE", "")
        return plc(doc, **options)


def kept(cache):
    """The kept meshing inputs, each with its file's identity: another one when it was written again."""
    return {p.name: (p.stat().st_ino, p.stat().st_mtime_ns) for p in cache.glob("*.plc.json")}


def changed(doc, edit):
    doc = copy.deepcopy(doc)
    edit(doc)
    return doc


def test_a_change_the_replay_does_not_read_takes_the_kept_input(cache, monkeypatch):
    doc, faces = part()
    first = plc(doc)
    assert json.loads(first)["ok"] and first == without_cache(doc, monkeypatch)
    before = kept(cache)
    assert len(before) == 1
    spare = faces[0][1]
    edits = {
        "name": lambda d: d.update(name="Another name"),
        "next id": lambda d: d.update(next_id=40),
        "file name": lambda d: d["files"][0].update(name="renamed.step"),
        "import name": lambda d: d["commands"][0].update(name="Lid"),
        "colour": lambda d: d["commands"][0].update(appearance={"color": [1.0, 0.25, 0.0]}),
        "material": lambda d: d["materials"][0].update(thermal_conductivity=55.0),
        "body's own size": lambda d: d["bodies"][0].update(mesh_size=2.0),
        "bodies": lambda d: d.update(bodies=[]),
        "temperature": lambda d: d["conditions"][0].update(kelvin=351.25),
        "face of a temperature": lambda d: d["conditions"][0].update(faces=[spare]),
        "two faces": lambda d: d["conditions"][0].update(faces=[faces[0][0], spare]),
        "a condition removed": lambda d: d["conditions"].pop(),
        "no condition": lambda d: d.update(conditions=[]),
        "studies": lambda d: d.update(studies=[{"id": "study15", "name": "Heating", "kind": "transient_heat",
                                                "initial_kelvin": 300.0, "time": {"end_s": 1.0, "steps": 2}}]),
        "a flux": lambda d: d["conditions"].append({"id": "bc14", "kind": "heat_flux", "flux": 100.0, "faces": [spare], "unresolved": []}),
    }
    replies = {first}
    for what, edit in edits.items():
        other = changed(doc, edit)
        want = without_cache(other, monkeypatch)
        assert json.loads(want)["ok"], (what, want[:300])
        assert plc(other) == want, what
        assert kept(cache) == before, what
        replies.add(want)
    # the temperatures are in the reply: these edits do not all give the first one
    assert len(replies) == 6, len(replies)


def test_the_temperatures_of_one_run_do_not_stay_for_the_next(cache, monkeypatch):
    """One geometry run in turn with temperatures on different faces, with one of them removed, and as at first."""
    doc, faces = part()
    a, b = faces
    sets = [[fixed(12, 400.0, a[0]), fixed(13, 300.0, b[0])], [fixed(12, 350.0, a[2], b[3])], [fixed(13, 300.0, b[0])],
            [fixed(12, 310.0, a[0]), fixed(13, 320.0, a[1], b[1])], [], [fixed(12, 400.0, a[0]), fixed(13, 300.0, b[0])]]
    docs = [changed(doc, lambda d: d.update(conditions=s)) for s in sets]
    want = [without_cache(d, monkeypatch) for d in docs]
    assert len(set(want)) == 5 and want[0] == want[-1]
    for conditions, reply in zip(sets, map(json.loads, want)):
        hot = {f["reference"]: f["kelvin"] for body in reply["bodies"] for f in body["face_table"] if f["kelvin"] is not None}
        assert hot == {face: c["kelvin"] for c in conditions for face in c["faces"]}
    assert plc(docs[0]) == want[0]
    before = kept(cache)
    for d, w in zip(docs[1:], want[1:]):
        assert plc(d) == w
        assert kept(cache) == before


def test_a_geometric_change_or_another_option_does_not(cache, monkeypatch):
    doc, faces = part()
    size = {"id": "bc14", "kind": "mesh_size", "size": 2.0, "faces": [faces[0][0]], "unresolved": []}
    doc["conditions"] = []
    plc(doc)
    text = doc["files"][0]["text"]
    edits = {
        "one solid": lambda d: d.update(commands=d["commands"][:1], bodies=d["bodies"][:1]),
        "order": lambda d: d.update(commands=d["commands"][::-1]),
        "body": lambda d: (d["commands"][0].update(body="body9"), d["bodies"][0].update(body="body9")),
        "import's id": lambda d: d["commands"][0].update(id="import9"),
        "surfaces": lambda d: d["commands"][0].update(surfaces="analytic"),
        # the size of a face divides it and its edges (cad_document_v16.md section 23)
        "a face's size": lambda d: d["conditions"].append(size),
        "another size of it": lambda d: d["conditions"].append(dict(size, size=1.0)),
        "another face's size": lambda d: d["conditions"].append(dict(size, faces=[faces[1][0]])),
        "text": lambda d: d["files"][0].update(text=text + "\n", **dict(zip(("sha256", "bytes"), cad_replay.text_digest(text + "\n")))),
    }
    count = 1
    for what, edit in edits.items():
        other = changed(doc, edit)
        want = without_cache(other, monkeypatch)
        assert json.loads(want)["ok"], (what, want[:300])
        assert plc(other) == want, what
        count += 1
        assert len(kept(cache)) == count, what
    for options in (dict(h_mm=4.000000000000001), dict(h_mm=3.0), dict(curve_tolerance_mm=0.05), dict(curve_tolerance_mm=0.1)):
        want = without_cache(doc, monkeypatch, **options)
        assert plc(doc, **options) == want
        count += 1
        assert len(kept(cache)) == count, options
    # a plain replay neither takes nor keeps one
    before = kept(cache)
    assert cad_replay.replay(copy.deepcopy(doc))["display"]
    assert kept(cache) == before


def test_a_sketched_dimension_is_geometry(cache, monkeypatch):
    plate = {"format": "openphysics-cad", "version": 13, "name": "Plate", "unit": "mm", "next_id": 30, "files": [], "workplanes": [],
             "commands": PAIR["parts"][0]["commands"], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    first = plc(plate)
    assert json.loads(first)["ok"], first
    for edit in (lambda d: d["commands"][1].update(depth=5.000000000000001), lambda d: d.update(unit="cm")):
        other = changed(plate, edit)
        before = kept(cache)
        assert plc(other) == without_cache(other, monkeypatch)
        assert len(kept(cache)) == len(before) + 1


def test_a_refused_condition_is_refused_the_same(cache, monkeypatch):
    doc, faces = part()
    plc(doc)
    before = kept(cache)
    missing = {"id": "bc14", "kind": "heat_flux", "flux": 1.0, "faces": ["body3/import2/face999"], "unresolved": []}
    open_item = dict(fixed(14, 300.0), unresolved=[{"source": faces[0][2], "reason": "missing", "candidates": []}])
    for edit in (lambda d: d["conditions"].append(missing),
                 lambda d: d["conditions"].append(fixed(14, 300.0, "body3/import2/face999")),
                 lambda d: d["conditions"].append(fixed(14, 300.0, faces[0][0])),
                 lambda d: d["conditions"].append(open_item),
                 lambda d: d["conditions"][0].update(kelvin=5000.0),
                 lambda d: d.update(surplus=1)):
        other = changed(doc, edit)
        want = without_cache(other, monkeypatch)
        assert json.loads(want)["ok"] is False
        assert plc(other) == want
        assert kept(cache) == before


def test_an_assembly_takes_its_kept_input(cache, monkeypatch):
    first = plc(PAIR)
    assert json.loads(first)["ok"] and first == without_cache(PAIR, monkeypatch)
    before = kept(cache)
    assert len(before) == 1
    for edit in (lambda d: d["conditions"][0].update(kelvin=333.0), lambda d: d["parts"][0].update(name="Sheet"),
                 lambda d: d["instances"][1].update(name="upper"), lambda d: d["materials"][0].update(thermal_conductivity=3.0)):
        other = changed(PAIR, edit)
        assert plc(other) == without_cache(other, monkeypatch)
        assert kept(cache) == before
    moved = changed(PAIR, lambda d: d["instances"][1].update(placement={"translation": [1, 0, 5]}))
    assert plc(moved) == without_cache(moved, monkeypatch)
    assert len(kept(cache)) == 2


@pytest.mark.parametrize("damage", ["cut", "empty", "changed", "another"])
def test_a_damaged_entry_is_made_again(cache, monkeypatch, damage):
    doc, _ = part()
    want = plc(doc)
    (path,) = cache.glob("*.plc.json")
    whole = path.read_bytes()
    bad = {"cut": whole[:-100], "empty": b"", "changed": whole.replace(b'"area', b'"arEa', 1), "another": b"{}"}[damage]
    assert bad != whole
    path.write_bytes(bad)
    assert plc(doc) == want
    assert path.read_bytes() == whole
    assert not list(cache.glob("*.tmp"))


def test_two_runs_at_once_keep_one_whole_entry(cache, monkeypatch):
    doc, _ = part()
    want = without_cache(doc, monkeypatch)
    for path in cache.iterdir():
        path.unlink()
    with ThreadPoolExecutor(2) as pool:
        assert set(pool.map(lambda _: plc(doc), range(2))) == {want}
    assert len(kept(cache)) == 1 and not list(cache.glob("*.tmp"))
    assert plc(doc) == want


def test_a_request_stopped_at_its_limit_leaves_nothing(cache, monkeypatch):
    doc, _ = part()
    for path in cache.iterdir():
        path.unlink()
    with monkeypatch.context() as m:
        m.setattr(cad_replay, "plc_time_limit", lambda d: 0.001)
        reply = json.loads(plc(doc))
    assert reply.get("params") == {"reason": "timeout"}, str(reply)[:300]
    assert not list(cache.iterdir())


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def test_the_mesh_key_and_the_records_are_the_same(cache, monkeypatch):
    """Two studies of one document, and then with other temperatures on other faces: each record as without a cache."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")

    def record(doc, study):
        cad_mesh._cache.clear()
        doc = copy.deepcopy(doc)
        out = cad_heat.run(doc, 2, jobs=Jobs()) if study is None else cad_study.run(doc, study, 2, jobs=Jobs())
        assert out["ok"], out
        r = out["record"]
        # what a run measures of itself and its own ID; nothing else may differ
        r.pop("run"), r.pop("measured")
        return json.dumps(r, sort_keys=True)

    doc = copy.deepcopy(PAIR)
    doc["studies"] = [{"id": "study15", "name": "Heating", "kind": "transient_heat", "initial_kelvin": 300.0,
                       "time": {"end_s": 10.0, "steps": 2}},
                      {"id": "study16", "name": "Soak", "kind": "transient_heat", "initial_kelvin": 350.0,
                       "time": {"end_s": 20.0, "steps": 2}}]
    side = next(f["reference"] for f in cad_replay.replay(doc)["bodies"][0]["face_table"] if f["reference"] and "/bottom" in f["reference"])
    other = changed(doc, lambda d: d["conditions"][0].update(kelvin=420.0, faces=[side]))
    runs = [(d, s) for d in (doc, other) for s in (None, "study15", "study16")]
    with monkeypatch.context() as m:
        m.setenv("OPENPHYSICS_CAD_CACHE", "")
        want = [record(d, s) for d, s in runs]
    assert len(set(want)) == len(runs)
    assert record(*runs[0]) == want[0]
    before = kept(cache)
    assert len(before) == 1
    assert [record(d, s) for d, s in runs] == want
    assert kept(cache) == before
