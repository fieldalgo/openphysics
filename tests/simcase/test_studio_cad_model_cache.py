# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The kept model (tools/studio_cad/model.rs): what a ``--plc`` replay has made before it samples the faces.

A plain replay draws the model an earlier request on the same geometry kept, and a request at another size, curve
tolerance or size of a face samples it, instead of replaying the commands, measuring the bodies and finding the contacts
again. No reply depends on it: each reply here is byte for byte the worker's without a cache. Whether the kept model was used shows in its file: a request that makes the model
itself writes a new file. The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import hashlib
import json
import os
import signal
import subprocess
import time
from pathlib import Path

import cad_enclosure_docs as E
import cad_worker
import pytest

import test_cad_plc_pinned as P
import test_studio_cad_face_size as F
import test_studio_cad_time_refusal as T
from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data"
PAIR = json.loads((DATA / "cad_assembly_pair.json").read_text())


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("Pinned CAD worker required")
    return path


def run(worker, doc, *options, cache=None, budget=None, **more):
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD")}
    env.update({"OPENPHYSICS_CAD_STEP_CACHE": str(cache)} if cache else {}, **({cad_replay.CACHE_BUDGET_ENV: str(budget)} if budget else {}))
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    return subprocess.run([worker, *options], input=raw, capture_output=True, check=True, env=dict(env, **more), timeout=300).stdout


def ask(worker, doc, *options, **more):
    """The reply for meshing."""
    return run(worker, doc, "--plc", *options, **more)


def models(cache):
    """The kept models, each with its file's identity: another one when it was written again."""
    return {p.name: (p.stat().st_ino, p.stat().st_mtime_ns) for p in cache.glob("*.model.json")}


def enclosed(name, *more):
    return dict(E.CASES[name](), version=16, materials=[], bodies=[], interfaces=[], files=[], studies=[], **dict(more))


def imported(name, *commands):
    """The first solid of a STEP file of the tests' data (body3)."""
    text = (DATA / "cad_step" / name).read_bytes().decode()
    sha256, size = cad_replay.text_digest(text)
    solid = cad_replay.step_list(name, text)["solids"][0]
    return {"format": "openphysics-cad", "version": 16, "name": "p", "unit": "mm", "next_id": 200, "workplanes": [],
            "files": [{"id": "file1", "name": name, "sha256": sha256, "bytes": size, "text": text}],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                          "occurrence": solid["occurrence"]}, *commands],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def turned():
    """Two instances of a sheet, the second turned and moved: its body keeps the size measured before the move, which the box
    of its own corners does not give (the region's seed was another point when the size was measured again)."""
    doc = copy.deepcopy(PAIR)
    doc["instances"][1]["placement"] = {"translation": [50, 0, 0], "rotation": {"axis": [1, 2, 3], "angle": 37}}
    return dict(doc, conditions=[])


CASES = {
    "a part with a fillet": lambda: P.ring(),
    "a body in its enclosure": lambda: enclosed("cylinder_in_box"),
    "a sphere in a sphere": lambda: enclosed("sphere_in_sphere"),
    "a shaft through a plate": lambda: F.document(*F.shaft()),
    "an import": lambda: imported("two_solids.step"),
    "an assembly": lambda: copy.deepcopy(PAIR),
    "an assembly with a turned instance": turned,
}


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("options", [(), ("--edge-points",), ("--contact-pairs",), ("--face-geometry",)])
def test_another_size_samples_the_kept_model_to_the_same_bytes(worker, tmp_path, case, options):
    doc = CASES[case]()
    first = ask(worker, doc, "--h-mm=4", *options, cache=tmp_path)
    assert json.loads(first)["ok"] and first == ask(worker, doc, "--h-mm=4", *options)
    before = models(tmp_path)
    assert len(before) == 1
    for sizes in (["--h-mm=2.5"], ["--h-mm=6", "--curve-tolerance-mm=0.2"], ["--h-mm=4.000000000000001"], ["--h-list=5,4,1.7"]):
        assert ask(worker, doc, *sizes, *options, cache=tmp_path) == ask(worker, doc, *sizes, *options), sizes
        assert models(tmp_path) == before, sizes
    # another option is another reply of the same model
    for other in ((), ("--edge-points",), ("--contact-pairs",), ("--face-geometry",)):
        assert ask(worker, doc, "--h-mm=2.4", *other, cache=tmp_path) == ask(worker, doc, "--h-mm=2.4", *other)
    assert models(tmp_path) == before


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("options", [(), ("--face-geometry",)])
def test_a_plain_replay_draws_the_kept_model_and_the_mesh_starts_from_it(worker, tmp_path, case, options):
    doc = CASES[case]()
    want = run(worker, doc, *options)
    assert json.loads(want)["ok"]
    assert run(worker, doc, *options, cache=tmp_path) == want
    drawn = models(tmp_path)
    assert len(drawn) == 1
    for other in ((), ("--face-geometry",)):
        assert run(worker, doc, *other, cache=tmp_path) == run(worker, doc, *other)
        assert models(tmp_path) == drawn
    # the first mesh starts from it and adds what the sampling starts from; then it stays
    for h, same in ((4, False), (3, True)):
        before = models(tmp_path)
        assert ask(worker, doc, f"--h-mm={h}", cache=tmp_path) == ask(worker, doc, f"--h-mm={h}")
        assert (models(tmp_path) == before) is same
    assert run(worker, doc, *options, cache=tmp_path) == want


def test_an_edit_that_changes_no_geometry_draws_the_kept_model(worker, tmp_path):
    doc = CASES["a body in its enclosure"]()
    first = run(worker, doc, cache=tmp_path)
    before = models(tmp_path)
    faces = [f["reference"] for f in json.loads(first)["bodies"][0]["face_table"]]
    material = dict(doc, materials=[{"id": "mat90", "name": "m", "thermal_conductivity": 1.0}])
    fixed = {"id": "bc91", "kind": "fixed_temperature", "kelvin": 350.0, "faces": faces[:1], "unresolved": []}
    open_item = {"face": "body3/gone", "reason": "deleted", "candidates": faces[:2]}
    edits = [material, dict(material, bodies=[{"body": "body3", "material": "mat90"}]), dict(doc, name="q"),
             dict(doc, conditions=[fixed]), dict(doc, conditions=[dict(fixed, kelvin=351.0, faces=faces[1:3])]),
             dict(doc, conditions=[{"id": "bc91", "kind": "heat_flux", "flux": 1.0, "faces": faces[:1], "unresolved": []}]),
             dict(doc, conditions=[{"id": "bc91", "kind": "mesh_size", "size": 1.0, "faces": faces[:1], "unresolved": []}]),
             dict(doc, conditions=[dict(fixed, faces=[], unresolved=[open_item])]),
             dict(doc, studies=[{"id": "study92", "name": "Study", "kind": "structural"}]), doc]
    for edit in edits:
        want = run(worker, edit, "--face-geometry")
        assert json.loads(want)["ok"], want[:300]
        assert run(worker, edit, "--face-geometry", cache=tmp_path) == want
        assert models(tmp_path) == before
    # an edit of a feature makes another model; undone and redone, each is still there
    other = copy.deepcopy(doc)
    next(c for c in other["commands"] if c["op"] == "extrude")["depth"] += 0.5
    assert run(worker, other, cache=tmp_path) == run(worker, other)
    both = models(tmp_path)
    assert len(both) == 2
    for again in (doc, other, doc):
        assert run(worker, again, cache=tmp_path) == run(worker, again)
        assert models(tmp_path) == both


def test_a_plain_replay_with_its_model_kept_refuses_what_it_refused(worker, tmp_path):
    doc = CASES["a body in its enclosure"]()
    faces = [f["reference"] for f in json.loads(run(worker, doc, cache=tmp_path))["bodies"][0]["face_table"]]
    fixed = {"id": "bc91", "kind": "fixed_temperature", "kelvin": 350.0, "faces": faces[:1], "unresolved": []}
    gone = {"face": "body3/gone", "reason": "deleted", "candidates": ["body3/nothing"]}
    for conditions in ([dict(fixed, faces=["body3/nothing"])], [fixed, dict(fixed, id="bc92")], [dict(fixed, kelvin=5000.0)],
                       [dict(fixed, faces=[], unresolved=[gone])]):
        bad = dict(doc, conditions=conditions)
        want = run(worker, bad)
        assert not json.loads(want)["ok"], conditions
        assert run(worker, bad, cache=tmp_path) == want


def overlapping():
    two = E.doc([E.rect("s1", "XY", 0, 0, 10, 10, "a"), E.ext("e2", "s1", "body3", "new", 5),
                 E.rect("s4", "XY", 5, 5, 10, 10, "b"), E.ext("e5", "s4", "body6", "new", 5)])
    return dict(two, version=16, materials=[], bodies=[], interfaces=[], files=[], studies=[])


def test_a_model_that_cannot_be_meshed_is_drawn_from_the_cache_and_refused_by_the_replay(worker, tmp_path):
    doc = overlapping()
    for _ in range(2):
        assert run(worker, doc, cache=tmp_path) == run(worker, doc)
        assert len(models(tmp_path)) == 1
    before = models(tmp_path)
    reply = ask(worker, doc, "--h-mm=4", cache=tmp_path)
    assert json.loads(reply)["params"]["reason"] == "overlap" and reply == ask(worker, doc, "--h-mm=4")
    assert models(tmp_path) == before


def test_an_edit_of_an_assembly_that_changes_no_geometry_draws_the_kept_model(worker, tmp_path):
    doc = dict(copy.deepcopy(PAIR), conditions=[])
    want = run(worker, doc)
    assert run(worker, doc, cache=tmp_path) == want
    before = models(tmp_path)
    face = json.loads(want)["bodies"][1]["face_table"][0]["reference"]
    fixed = {"id": "bc91", "kind": "fixed_temperature", "kelvin": 351.0, "faces": [face], "unresolved": []}
    named = copy.deepcopy(doc)
    named["instances"][1]["name"], named["parts"][0]["name"] = "upper", "sheet"
    for edit in (dict(doc, conditions=[fixed]), dict(doc, materials=doc["materials"][:1], bodies=[], interfaces=[]), named):
        for options in ((), ("--face-geometry",)):
            assert run(worker, edit, *options, cache=tmp_path) == run(worker, edit, *options)
            assert models(tmp_path) == before
    moved = copy.deepcopy(doc)
    moved["instances"][1]["placement"] = {"translation": [0, 0.5, 5]}
    for again in (moved, doc, moved):
        assert run(worker, again, cache=tmp_path) == run(worker, again)
    assert len(models(tmp_path)) == 2 and before.items() <= models(tmp_path).items()


def assembly(placement, *constraints, fixed=("inst1",)):
    """Two instances of a sheet 5 mm thick, the second placed as given."""
    doc = dict(copy.deepcopy(PAIR), conditions=[], materials=[], bodies=[], interfaces=[], studies=[], version=16)
    doc["instances"][1]["placement"] = placement
    doc["constraints"] = [{"id": f"ac{80 + k}", "kind": "fixed", "instance": i} for k, i in enumerate(fixed)] + list(constraints)
    return doc


def mate(**more):
    return dict({"id": "ac90", "kind": "mate", "faces": ["inst1:body3/extrude2/sketch1/end", "inst2:body3/extrude2/sketch1/start"]}, **more)


UNSUITED = {
    "not determined": (lambda: assembly({"translation": [0, 0, 5]}), "CAD_ASSEMBLY"),
    "overlapping": (lambda: assembly({"translation": [0, 0, 4]}, fixed=("inst1", "inst2")), "CAD_MESH_UNSUPPORTED"),
    "a mate not kept": (lambda: assembly({"translation": [0, 0, 5.5]}, mate(offset=0.25), fixed=("inst1", "inst2")), "CAD_ASSEMBLY"),
    "a mate beside its partner": (lambda: assembly({"translation": [900, 0, 5]}, mate(), fixed=("inst1", "inst2")), "CAD_ASSEMBLY"),
}


@pytest.mark.parametrize("why", UNSUITED)
def test_an_assembly_that_does_not_suit_meshing_is_drawn_from_the_cache_and_refused_the_same(worker, tmp_path, why):
    make, code = UNSUITED[why]
    doc = make()
    want = run(worker, doc)
    assert json.loads(want)["ok"], want[:300]
    assert run(worker, doc, cache=tmp_path) == want
    before = models(tmp_path)
    assert len(before) == 1
    for h in (4, 3, 4):
        refused = ask(worker, doc, f"--h-mm={h}")
        assert json.loads(refused)["code"].startswith(code), refused[:300]
        assert ask(worker, doc, f"--h-mm={h}", cache=tmp_path) == refused
    assert run(worker, doc, cache=tmp_path) == want
    assert models(tmp_path) == before


def test_a_model_with_too_many_curved_faces_to_mesh_in_time_is_refused_with_its_model_kept(worker, tmp_path):
    """The limit on the replay for meshing (version 9 section 7) is not the plain replay's, which keeps the model."""
    doc = T.model(True)
    assert json.loads(run(worker, doc, cache=tmp_path))["ok"] and len(models(tmp_path)) == 1
    reply = ask(worker, doc, "--h-mm=10", cache=tmp_path)
    assert json.loads(reply)["params"] == T.TIME and reply == ask(worker, doc, "--h-mm=10")


def test_a_sampling_out_of_time_says_that_its_model_is_kept(worker, tmp_path):
    doc = CASES["a shaft through a plate"]()
    late = dict(OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S="0")
    timeout = {"reason": "timeout", "during": "sampling"}
    assert json.loads(ask(worker, doc, "--h-mm=2", **late))["params"] == timeout
    assert json.loads(ask(worker, doc, "--h-mm=2", cache=tmp_path, **late))["params"] == dict(timeout, model_kept=True)
    before = models(tmp_path)
    assert len(before) == 1
    # asked again without more to keep, it says nothing of it; with the time, it answers as without a cache
    assert json.loads(ask(worker, doc, "--h-mm=2", cache=tmp_path, **late))["params"] == timeout
    assert ask(worker, doc, "--h-mm=2", cache=tmp_path) == ask(worker, doc, "--h-mm=2")
    assert models(tmp_path) == before


def test_a_request_stopped_while_it_samples_leaves_its_model(worker, tmp_path, monkeypatch):
    """The model of a request for meshing is kept before the sampling, so that one which the server stops there is not all
    lost: asked again, the request starts from the model. The refusal says so."""
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path))
    doc = CASES["a shaft through a plate"]()
    monkeypatch.setattr(cad_replay, "plc_time_limit", lambda doc: 3)
    # some 25 s of sampling
    stopped = cad_replay.replay(doc, for_mesh=True, h_mm=0.05)
    assert stopped["code"] == "CAD_WORKER" and stopped["params"] == {"reason": "timeout", "during": "sampling", "model_kept": True}
    before = models(tmp_path)
    assert len(before) == 1 and not list(tmp_path.glob("*.plc.json"))
    assert run(worker, doc, cache=tmp_path) == run(worker, doc)
    assert models(tmp_path) == before
    # the model was there before this request, which adds nothing that the server knows of
    assert cad_replay.replay(doc, for_mesh=True, h_mm=0.05)["params"] == {"reason": "timeout"}
    assert ask(worker, doc, "--h-mm=2", cache=tmp_path) == ask(worker, doc, "--h-mm=2")


def test_a_model_past_the_budget_is_not_kept_before_the_sampling(worker, tmp_path):
    doc = CASES["a shaft through a plate"]()
    assert ask(worker, doc, "--h-mm=2", cache=tmp_path, budget=1e-9) == ask(worker, doc, "--h-mm=2")
    assert not models(tmp_path)


def test_the_sizes_and_the_conditions_of_the_faces_are_the_requests_own(worker, tmp_path):
    sized = lambda *sizes: F.document(*F.shaft(), sizes=sizes)                                      # noqa: E731
    bar, end = "body67/extrude66/sketch60/side/crim", "body3/extrude2/sketch1/end"
    ask(worker, sized(), "--h-mm=8", cache=tmp_path)
    before = models(tmp_path)
    for doc in (sized((1.5, [F.WALL])), sized((0.75, [bar])), sized((1.5, [end])), sized((2, [F.WALL]), (1, [end])),
                # far too small: refused, naming the condition of this document
                sized((1, [end]), (F.R / 1000, [bar])), sized((F.R / 1000, [bar])),
                # a face the model does not have
                dict(sized(), conditions=[{"id": "c1", "kind": "mesh_size", "size": 1.0, "faces": ["body3/nothing"], "unresolved": []}])):
        want = ask(worker, doc, "--h-mm=8")
        assert ask(worker, doc, "--h-mm=8", cache=tmp_path) == want
        assert json.loads(want).get("code") != "CAD_REF_UNRESOLVED" or doc["conditions"][0]["faces"] == ["body3/nothing"]
        if json.loads(want)["ok"]:
            assert models(tmp_path) == before
        before = models(tmp_path)
    assert len(before) == 1
    fixed = dict(sized((1.2, [F.WALL])))
    fixed["conditions"] = fixed["conditions"] + [{"id": "c7", "kind": "fixed_temperature", "kelvin": 321.5, "faces": [end], "unresolved": []}]
    got = ask(worker, fixed, "--h-mm=8", cache=tmp_path)
    assert got == ask(worker, fixed, "--h-mm=8") and b"321.5 K" in got
    assert b"321.5" not in ask(worker, sized((1.1, [F.WALL])), "--h-mm=8", cache=tmp_path)
    assert models(tmp_path) == before


def test_a_model_whose_faces_cannot_be_sampled_at_one_size_is_kept_for_another(worker, tmp_path):
    doc = F.document(sizes=[(F.R / 1000, [F.WALL])])
    assert json.loads(ask(worker, doc, "--h-mm=8", cache=tmp_path))["params"]["reason"] == "triangles"
    before = models(tmp_path)
    assert len(before) == 1
    assert ask(worker, F.document(), "--h-mm=8", cache=tmp_path) == ask(worker, F.document(), "--h-mm=8")
    assert models(tmp_path) == before


def test_what_is_refused_before_the_sampling_keeps_no_model(worker, tmp_path):
    doc = overlapping()
    for h in (4, 3):
        reply = ask(worker, doc, f"--h-mm={h}", cache=tmp_path)
        assert json.loads(reply)["params"]["reason"] == "overlap" and reply == ask(worker, doc, f"--h-mm={h}")
    assert not models(tmp_path)


def test_a_change_of_the_geometry_is_another_model(worker, tmp_path):
    doc = CASES["a body in its enclosure"]()
    ask(worker, doc, "--h-mm=4", cache=tmp_path)
    other = copy.deepcopy(doc)
    extrude = next(c for c in other["commands"] if c["op"] == "extrude")
    extrude["depth"] *= 1.0000000000000002
    assert ask(worker, other, "--h-mm=3", cache=tmp_path) == ask(worker, other, "--h-mm=3")
    assert len(models(tmp_path)) == 2
    # what no replay reads is not: the name, a material on a body, a condition, a study
    face = json.loads(ask(worker, doc, "--h-mm=4"))["bodies"][0]["face_table"][0]["reference"]
    same = dict(copy.deepcopy(doc), name="q", materials=[{"id": "mat90", "name": "m", "thermal_conductivity": 1.0}],
                bodies=[{"body": "body3", "material": "mat90"}],
                conditions=[{"id": "bc91", "kind": "fixed_temperature", "kelvin": 350.0, "faces": [face], "unresolved": []}],
                studies=[{"id": "study92", "name": "Study", "kind": "structural"}])
    before = models(tmp_path)
    for change in ("name", "materials", "bodies", "conditions", "studies"):
        one = dict(copy.deepcopy(doc), **{k: same[k] for k in {change, *(("materials",) if change == "bodies" else ())}})
        want = ask(worker, one, "--h-mm=3")
        assert json.loads(want)["ok"], (change, want[:300])
        assert ask(worker, one, "--h-mm=3", cache=tmp_path) == want, change
        assert models(tmp_path) == before, change


@pytest.mark.parametrize("case", ["a body in its enclosure", "an assembly"])
def test_a_document_that_is_refused_is_refused_the_same_with_its_model_kept(worker, tmp_path, case):
    doc = dict(CASES[case](), conditions=[])
    ask(worker, doc, "--h-mm=4", cache=tmp_path)
    (path,) = tmp_path.glob("*.model.json")
    whole = path.read_bytes()
    face = json.loads(ask(worker, doc, "--h-mm=4"))["bodies"][0]["face_table"][0]["reference"]
    fixed = {"id": "bc91", "kind": "fixed_temperature", "kelvin": 350.0, "faces": [face], "unresolved": []}
    open_item = {"face": "body3/gone", "reason": "deleted", "candidates": []}
    for conditions in ([dict(fixed, faces=["body3/nothing"])], [dict(fixed, kelvin=5000.0)], [fixed, dict(fixed, id="bc92")],
                       [dict(fixed, unresolved=[open_item])], [dict(fixed, kind="heat_flux", flux=1.0)],
                       [{"id": "bc91", "kind": "heat_flux", "flux": 1.0, "faces": ["body3/nothing"], "unresolved": []}]):
        for h in (4, 3):
            bad = dict(doc, conditions=conditions)
            want = ask(worker, bad, f"--h-mm={h}")
            assert not json.loads(want)["ok"], conditions
            assert ask(worker, bad, f"--h-mm={h}", cache=tmp_path) == want
    for options in (["--h-mm=0"], ["--h-mm=3", "--curve-tolerance-mm=5"], ["--h-mm=3", "--nothing"]):
        want = ask(worker, doc, *options)
        assert not json.loads(want)["ok"] and ask(worker, doc, *options, cache=tmp_path) == want
    # a condition on no face of the model goes to the replay, which makes the same model again before it refuses
    assert path.read_bytes() == whole and len(models(tmp_path)) == 1


@pytest.mark.parametrize("damage", ["cut", "empty", "changed", "version", "text"])
def test_a_damaged_or_foreign_entry_is_made_again(worker, tmp_path, damage):
    doc = CASES["a shaft through a plate"]()
    ask(worker, doc, "--h-mm=4", cache=tmp_path)
    (path,) = tmp_path.glob("*.model.json")
    whole = path.read_bytes()
    sum_at = whole.index(b"\n") + 1
    text = whole[sum_at + 64:].replace(b'"assembly":false', b'"assembly":0', 1)
    bad = {"cut": whole[:-100], "empty": b"", "changed": whole.replace(b'"contacts":[{"a":0', b'"contacts":[{"a":1', 1),
           "version": whole.replace(b"model 1", b"model 0", 1),
           # a sum that is right over a text that is no entry
           "text": whole[:sum_at] + hashlib.sha256(text).hexdigest().encode() + text}[damage]
    assert bad != whole
    path.write_bytes(bad)
    assert ask(worker, doc, "--h-mm=3", cache=tmp_path) == ask(worker, doc, "--h-mm=3")
    assert path.read_bytes() == whole
    assert not list(tmp_path.glob("*.tmp"))


def test_an_entry_of_another_worker_is_not_read(worker, tmp_path):
    """An entry's name is a hash that holds the worker's sources, so another worker looks for another file."""
    doc = CASES["a shaft through a plate"]()
    ask(worker, doc, "--h-mm=4", cache=tmp_path)
    (path,) = tmp_path.glob("*.model.json")
    path.rename(path.with_name("0" * 64 + ".model.json"))
    before = models(tmp_path)
    assert ask(worker, doc, "--h-mm=3", cache=tmp_path) == ask(worker, doc, "--h-mm=3")
    assert path.exists() and before.items() <= models(tmp_path).items()


def test_a_request_stopped_or_over_its_budget_leaves_nothing(worker, tmp_path):
    doc = CASES["a sphere in a sphere"]()
    assert json.loads(ask(worker, doc, "--h-mm=4", cache=tmp_path, budget=1e-6))["ok"]
    assert not list(tmp_path.iterdir())
    raw, _ = cad_replay._encoded(doc)
    for wait in (0.02, 0.1, 0.3):
        env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD")}
        run = subprocess.Popen([worker, "--plc", "--h-mm=0.4"], stdin=subprocess.PIPE, stdout=subprocess.DEVNULL,
                               env=dict(env, OPENPHYSICS_CAD_STEP_CACHE=str(tmp_path)))
        run.stdin.write(raw)
        run.stdin.close()
        time.sleep(wait)
        stopped = run.poll() is None
        run.send_signal(signal.SIGKILL if hasattr(signal, "SIGKILL") else signal.SIGTERM)
        run.wait()
        if not stopped:                                                 # a machine fast enough to end first keeps its entries
            break
        assert not list(tmp_path.iterdir()), wait
    assert stopped or wait > 0.02


def test_the_server_s_mark_of_the_imports_does_not_name_the_model(worker, tmp_path):
    doc = CASES["an import"]()
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD")}
    mark = "a" * 64 + ".imports.json"
    env.update(OPENPHYSICS_CAD_STEP_CACHE=str(tmp_path), OPENPHYSICS_CAD_STEP_CACHE_MARK=mark)
    subprocess.run([worker, "--plc", "--h-mm=4"], input=cad_replay._encoded(doc)[0], capture_output=True, check=True, env=env)
    named = json.loads((tmp_path / mark).read_text())
    assert named and len(models(tmp_path)) == 1 and not [n for n in named if n.endswith((".model.json", ".plc.json"))]
