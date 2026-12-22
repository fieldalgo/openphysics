# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases RC1 to RC11 of CAD stage 7c (docs/packages/simcase/cad_stage7c.md section 1.7): the
contact pairs of an assembly before and after a part is replaced or a STEP file imported again, run through
the pinned worker (protocol 10 patches), Studio's own modules (replaceCadInstancePart, editCadPart with
replaceCadFile, applyCadContactMatch, cadContactFlags, setInterfaceState, the session's warning) and the
server's steady heat route, and judged against closed forms written here.

RC10's edges are tested on hand-made patches in studio_cad_7c_contact_match.cjs. The centroid's edge and the
area's x0.5 edge are tested here again on the worker's patches. The normal's edge and the area's x2 edge use
hand-made patches only: both faces of a contact turn together, and a patch cannot outgrow the smaller face.

Needs the CAD worker, the compiled mesher (runs) and Node; without the worker or the mesher the
tests are skipped, and a skip is not a pass.
"""
import json
import math
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker




def static_dir():
    """Studio's static modules, from the imported package (installed or this checkout's)."""
    from simcase import studio
    return Path(studio.__file__).parent / "static"


@pytest.fixture
def worker():
    if not cad_worker.worker_path():
        pytest.skip("The pinned CAD worker is required")


@pytest.fixture
def native(worker):
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("The compiled mesher is required")


# ---- Studio's modules ------------------------------------------------------------------------------------

STUDIO = """
import * as A from '%(assembly)s';
import * as F from '%(features)s';
import * as P from '%(physics)s';
import * as C from '%(contacts)s';
import {readCadDocument} from '%(schema)s';
let text = '';
for await (const chunk of process.stdin) text += chunk;
const {fn, args: raw} = JSON.parse(text);
// the documents written here at version 13, read as the current version (upgraded where it is newer)
const current = d => d && typeof d === 'object' && d.format === 'openphysics-cad' ? readCadDocument(d) : d;
const args = Object.fromEntries(Object.entries(raw).map(([k, v]) => [k, current(v)]));
const calls = {
  // the operation's notice lives beside its document (a WeakMap): returned here, since JSON drops it
  replace: ({doc, instance, part}) => {const d = A.replaceCadInstancePart(doc, instance, part); return {doc: d, notice: P.cadOperationNotice(d) ?? {}};},
  duplicate: ({doc, part}) => A.duplicateCadPart(doc, part),
  replaceFile: ({doc, part, file, name, text, listed}) => A.editCadPart(doc, part, d => F.replaceCadFile(d, file, {name, text, listed})),
  // a part document's file; a refusal comes back as {refused: {code, params}}
  replacePartFile: ({doc, file, name, text, listed}) => {
    try { const d = F.replaceCadFile(doc, file, {name, text, listed}); return {doc: d, notice: P.cadOperationNotice(d) ?? {}}; }
    catch (e) { return {refused: {code: e.code, params: e.params}}; }
  },
  // an assembly's part definition file (editCadPart with replaceCadFile, and the remap's effects)
  replaceAssemblyFile: ({doc, part, file, name, text, listed}) => {
    try { const d = A.replaceCadPartFile(doc, part, file, {name, text, listed}); return {doc: d, notice: P.cadOperationNotice(d) ?? {}}; }
    catch (e) { return {refused: {code: e.code, params: e.params}}; }
  },
  match: ({before, after, rb, ra, scope}) => {
    const r = A.applyCadContactMatch(before, after, rb, ra, {scope: scope ? new Set(scope) : null});
    return {doc: r.doc, contacts: r.contacts, notice: P.cadOperationNotice(r.doc) ?? {}};
  },
  session: ({rows, doc, dropped, reply}) => {
    const s = C.createCadContactSession();
    s.afterMatch(rows, doc, dropped); s.refresh(doc, reply);
    return {flags: s.flags(), warning: C.cadContactWarning(s.flags())};
  },
  reopen: ({doc, reply}) => {
    const s = C.createCadContactSession();
    s.reopen(doc, reply);
    return {flags: s.flags(), warning: C.cadContactWarning(s.flags())};
  },
  setState: ({doc, a, b, state}) => P.setInterfaceState(doc, a, b, state),
  resolve: ({doc, id, index, faces}) => P.resolveConditionItem(doc, id, index, faces),
};
process.stdout.write(JSON.stringify(calls[fn](args)));
"""


def studio(fn, **args):
    exe = shutil.which("node")
    assert exe is not None, "Node is needed to call Studio's modules"
    script = STUDIO % {name: (static_dir() / f"workspace-cad-{name}.mjs").as_uri()
                       for name in ("assembly", "features", "physics", "contacts", "schema")}
    out = subprocess.run([exe, "--input-type=module", "-e", script], input=json.dumps(dict(fn=fn, args=args)),
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    return json.loads(out.stdout)


def replay(doc):
    from simcase.studio import cad_replay
    reply = cad_replay.replay(doc)
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    assert reply["protocol"] == 10
    return reply


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def steady(doc, h_mm=2.5, unconfirmed=None):
    """The steady heat route as Studio calls it (POST /api/model3d/cad/heat)."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    body = {"doc": doc, "h_mm": h_mm, **({"unconfirmed_contacts": unconfirmed} if unconfirmed else {})}
    out = TestClient(app).post("/api/model3d/cad/heat", json=body).json()
    assert out.get("ok"), {k: out.get(k) for k in ("code", "path", "params", "refused")}
    return out["record"]


# ---- documents -------------------------------------------------------------------------------------------

def k(id, kind, **f):
    return dict(id=id, kind=kind, **f)


def rect(x0, y0, w, d, sid="sketch1", p=""):
    pts = [(p + "a", x0, y0), (p + "b", x0 + w, y0), (p + "c", x0 + w, y0 + d), (p + "d", x0, y0 + d)]
    names = [p + n for n in ("bottom", "right", "top", "left")]
    lines = [(names[0], p + "a", p + "b"), (names[1], p + "b", p + "c"), (names[2], p + "c", p + "d"), (names[3], p + "d", p + "a")]
    return dict(op="sketch", id=sid, plane="XY", points=[dict(id=i, xy=[x, y]) for i, x, y in pts],
                lines=[dict(id=i, start=s, end=e) for i, s, e in lines], arcs=[], circles=[],
                constraints=[k(p + "ax", "coordinate", point=p + "a", axis="x", value=x0),
                             k(p + "ay", "coordinate", point=p + "a", axis="y", value=y0),
                             k(p + "h1", "horizontal", line=names[0]), k(p + "v1", "vertical", line=names[1]),
                             k(p + "h2", "horizontal", line=names[2]), k(p + "v2", "vertical", line=names[3]),
                             k(p + "width", "length", line=names[0], value=w), k(p + "depth", "length", line=names[1], value=d)])


def box_part(pid, w=10, d=10, h=10, x0=0, y0=0, body="body3", z0=0, more=()):
    """A part definition: a w x d x h box with its corner at (x0, y0, z0), body `body`; `more` adds boxes
    [(x0, y0, w, d, h, z0, body)] as further extrusions."""
    workplanes, commands = [], []
    for n, (bx, by, bw, bd, bh, bz, bb) in enumerate([(x0, y0, w, d, h, z0, body), *more]):
        s, e = f"sketch{10 * n + 1}", f"extrude{10 * n + 2}"
        sketch = rect(bx, by, bw, bd, s, p=f"s{n}" if n else "")
        if bz:
            workplanes.append(dict(id=f"wp{10 * n + 3}", origin=[0, 0, bz], x_axis=[1, 0, 0], normal=[0, 0, 1]))
            sketch["plane"] = f"wp{10 * n + 3}"
        commands += [sketch, dict(op="extrude", id=e, sketch=s, body=bb, operation="new", depth=bh, flip=False)]
    return dict(id=pid, name=pid, next_id=100, files=[], workplanes=workplanes, commands=commands)


def face(inst, side, body="body3", ext="extrude2", sk="sketch1"):
    return f"{inst}:{body}/{ext}/{sk}/{side}"


def wall(interface="separated", k2=10.0, parts=()):
    """inst2 (10 mm cube at the origin) and inst3 (the same part at x = 10): touching over the plane x = 10,
    100 mm², held at 300 K on inst2's left side and 400 K on inst3's right side."""
    doc = dict(format="openphysics-cad", version=13, kind="assembly", name="Wall", unit="mm", next_id=200,
               parts=[box_part("partdef1"), *parts],
               instances=[dict(id="inst2", part="partdef1"), dict(id="inst3", part="partdef1", placement=dict(translation=[10, 0, 0]))],
               constraints=[k("ac90", "fixed", instance="inst2"), k("ac91", "fixed", instance="inst3")],
               materials=[dict(id="mat5", name="A", thermal_conductivity=10.0), dict(id="mat6", name="B", thermal_conductivity=k2)],
               bodies=[dict(body="inst2:body3", material="mat5"), dict(body="inst3:body3", material="mat6")],
               interfaces=[dict(bodies=["inst2:body3", "inst3:body3"], state="separated")] if interface == "separated" else [],
               conditions=[k("bc7", "fixed_temperature", kelvin=300, faces=[face("inst2", "side/left")], unresolved=[]),
                           k("bc8", "fixed_temperature", kelvin=400, faces=[face("inst3", "side/right")], unresolved=[])],
               studies=[])
    return doc


def replace(before, part, instance="inst3"):
    """replaceCadInstancePart and section 1.3 applied from the replies before and after, as Studio's edit
    does in one history entry: (document, notice rows, dropped entries, reply before, reply after)."""
    rb = replay(before)
    made = studio("replace", doc=before, instance=instance, part=part)
    after = made["doc"]
    ra = replay(after)
    out = studio("match", before=before, after=after, rb=rb, ra=ra, scope=[instance])
    # the notice after section 1.3 (the match's), whose `interfaces` are the entries dropped for good
    return out["doc"], out["contacts"], out["notice"].get("interfaces", []), rb, ra


def rows(contacts):
    return [(c["before"], c["after"], c["status"], c["state"]) for c in contacts]


T23 = "~inst2:body3|inst3:body3"


# ---- RC1 to RC8: one replacement each ------------------------------------------------------------------------

def test_rc1_the_duplicate_part_keeps_every_pair_and_the_run(native):
    before = wall()
    dup = studio("duplicate", doc=before, part="partdef1")
    doc0, copy_id = dup["doc"], dup["id"]
    first = steady(doc0)
    doc, contacts, dropped, rb, ra = replace(doc0, copy_id)
    assert rows(contacts) == [(T23, T23, "kept", "separated")] and dropped == []
    assert doc["interfaces"] == doc0["interfaces"]
    # the condition on inst3's face is unresolved by the replacement (version 13 section 6); the user puts it
    # back on the same face of the copy
    c = next(x for x in doc["conditions"] if x["id"] == "bc8")
    assert c["faces"] == [] and c["unresolved"][0]["reason"] == "replaced"
    doc = studio("resolve", doc=doc, id="bc8", index=0, faces=[face("inst3", "side/right")])
    second = steady(doc)
    from simcase.studio.cad_export import js_json
    # section 1.7 (2a6e371c9): every key but run, measured and document bit for bit; the document equal but for
    # the replaced part definition's entry and the IDs it carries (here inst3's `part`, now the copy's ID).
    # The record's `instances` carries that ID as well (version 13 section 10): it is held to the same rule.
    swap = lambda doc: {**doc, "instances": [{**i, "part": copy_id} if i["id"] == "inst3" else i for i in doc["instances"]]}
    assert js_json(second["document"]) == js_json(swap(first["document"]))
    assert second["instances"] == [{**i, "part": copy_id} if i["instance"] == "inst3" else i for i in first["instances"]]
    differ = [key for key in sorted(set(first) | set(second))
              if key not in ("run", "measured", "document", "instances") and js_json(first.get(key)) != js_json(second.get(key))]
    assert list(first) == list(second) and differ == [], differ
    assert {"mesh_key", "mesh", "values", "field", "surface", "versions"} <= set(first)


def test_rc2_a_part_1_mm_shorter_keeps_the_pair_and_its_separated_state(worker):
    # 1 mm shorter along y, in the contact's plane, about the patch's middle: the patch is y 0.5..9.5, its area
    # 90 mm² instead of 100 and its centroid unchanged (a shift along the length would move it past the
    # tolerance and make the pair changed)
    before = wall(parts=[box_part("partdef20", d=9, y0=0.5)])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert rows(contacts) == [(T23, T23, "kept", "separated")]
    assert contacts[0]["area_before_mm2"] == pytest.approx(100, rel=1e-12)
    assert contacts[0]["area_after_mm2"] == pytest.approx(90, rel=1e-12)
    (p,) = ra["contacts"][0]["patches"]
    assert p["centroid_mm"] == pytest.approx([10, 5, 5], abs=1e-12)
    assert doc["interfaces"] == [dict(bodies=["inst2:body3", "inst3:body3"], state="separated")]


def test_rc3_a_touching_body_of_another_id_is_remapped_with_its_state(worker):
    before = wall(parts=[box_part("partdef20", body="body9")])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert rows(contacts) == [(T23, "~inst2:body3|inst3:body9", "remapped", "separated")]
    assert doc["interfaces"] == [dict(bodies=["inst2:body3", "inst3:body9"], state="separated")]
    # version 13 drops the old entry (body3 no longer exists); section 1.3 carried it, so the notice does not
    # list it as dropped
    assert dropped == []


def test_rc5_the_same_body_touching_on_another_face_is_changed(worker):
    # the new part's box lies at y 10..20 of inst3's frame: at x 0..10 in the assembly, on inst2's top side
    before = wall(parts=[box_part("partdef20", x0=-10, y0=10)])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert rows(contacts) == [(T23, T23, "changed", "separated")]
    assert doc["interfaces"] == before["interfaces"]
    (p,) = ra["contacts"][0]["patches"]
    assert p["centroid_mm"] == pytest.approx([5, 10, 5], abs=1e-12) and p["normal"] == pytest.approx([0, 1, 0], abs=1e-15)
    s = studio("session", rows=contacts, doc=doc, dropped=dropped, reply=ra)
    assert s["warning"] == {"code": "CAD_CONTACT_UNCONFIRMED", "params": {"pairs": [{"contact": T23, "status": "changed", "state": "separated"}]}}


def test_rc6_an_instance_moved_off_the_contact_is_gone_and_its_entry_has_no_effect(worker):
    before = wall(parts=[box_part("partdef20", x0=5)])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert rows(contacts) == [(T23, None, "gone", "none")] and ra["contacts"] == []
    assert doc["interfaces"] == before["interfaces"] and dropped == []


def test_rc7_a_new_touching_pair_appears_bonded(worker):
    # body3 as before, and body9 at y 10..20 of inst3's frame: on inst2's top side
    before = wall(parts=[box_part("partdef20", more=[(-10, 10, 10, 10, 10, 0, "body9")])])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert rows(contacts) == [(T23, T23, "kept", "separated"), (None, "~inst2:body3|inst3:body9", "appeared", "bonded")]
    assert doc["interfaces"] == before["interfaces"]


def step_text(part):
    """The STEP text the worker writes for a part definition (as a part document), and its first solid."""
    exe = cad_worker.worker_path()
    d = dict(format="openphysics-cad", version=13, name="Slab", unit="mm", next_id=part["next_id"], files=[],
             workplanes=part["workplanes"], commands=part["commands"], materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
    out = json.loads(subprocess.run([exe, "--step-export"], input=json.dumps(d), capture_output=True, text=True, check=True).stdout)
    assert out["ok"], out
    listed = json.loads(subprocess.run([exe, "--step-list"], input=json.dumps(dict(protocol=8, text=out["text"])),
                                       capture_output=True, text=True, check=True).stdout)
    assert listed["ok"], listed
    solid = listed["solids"][0]
    return out["text"], solid["item"], solid["occurrence"]


def step_list(text):
    from simcase.studio import cad_replay
    out = cad_replay.step_list("file.step", text)
    assert out.get("ok"), out
    return out


def test_rc8_replacing_a_step_file_by_the_same_text_keeps_every_pair(worker):
    from simcase.studio.cad_export import js_json  # noqa: F401  (the server's package is importable)
    import hashlib
    text, item, occurrence = step_text(box_part("p"))
    digest = dict(sha256=hashlib.sha256(text.encode()).hexdigest(), bytes=len(text.encode()))
    part = dict(id="partdef1", name="Imported", next_id=10, files=[dict(id="file2", name="slab.step", **digest, text=text)],
                workplanes=[], commands=[dict(op="import", id="import3", file="file2", body="body4", item=item, occurrence=occurrence)])
    before = wall()
    before["parts"] = [part]
    before["bodies"] = [dict(body="inst2:body4", material="mat5"), dict(body="inst3:body4", material="mat6")]
    before["interfaces"] = [dict(bodies=["inst2:body4", "inst3:body4"], state="separated")]
    before["conditions"] = []
    rb = replay(before)
    listed = dict(before=step_list(text), after=step_list(text))
    after = studio("replaceFile", doc=before, part="partdef1", file="file2", name="slab-again.step", text=text, listed=listed)
    assert after["parts"][0]["files"][0] == dict(id="file2", name="slab-again.step", **digest, text=text)
    ra = replay(after)
    out = studio("match", before=before, after=after, rb=rb, ra=ra, scope=["inst2", "inst3"])
    assert rows(out["contacts"]) == [("~inst2:body4|inst3:body4", "~inst2:body4|inst3:body4", "kept", "separated")]
    assert out["doc"]["interfaces"] == before["interfaces"]


# ---- RC4 and RC11: ambiguity, the warning, the record, and a reopen ---------------------------------------

def plate_doc():
    """inst2: a 500 x 500 x 20 mm plate (diagonal 707.4 mm, so the centroid tolerance is 0.707 mm); inst3:
    a 2 x 1.5 x 2 mm block on it at (250, 250, 20), touching over 3 mm², with a separated entry. The plate's
    bottom is held at 300 K."""
    small = box_part("partdef1", w=2, d=1.5, h=2, x0=-1, y0=-0.75)
    doc = wall()
    doc["parts"] = [box_part("partdef9", w=500, d=500, h=20), small,
                    # the replacement: body3 lifted onto two 2 x 1 halves body5 (y -1..0) and body9 (y 0..1),
                    # whose patches lie 0.5 mm either side of the patch before: two candidates
                    box_part("partdef20", w=2, d=2, h=2, x0=-1, y0=-1, z0=2,
                             more=[(-1, -1, 2, 1, 2, 0, "body5"), (-1, 0, 2, 1, 2, 0, "body9")])]
    doc["instances"] = [dict(id="inst2", part="partdef9"), dict(id="inst3", part="partdef1", placement=dict(translation=[250, 250, 20]))]
    fine = dict(material="mat6", mesh_size=0.5)
    doc["bodies"] = [dict(body="partdef9:body3", material="mat5"), dict(body="partdef1:body3", **fine),
                     dict(body="partdef20:body3", **fine), dict(body="partdef20:body5", **fine),
                     dict(body="partdef20:body9", **fine)]
    doc["conditions"] = [k("bc7", "fixed_temperature", kelvin=300, faces=[face("inst2", "start")], unresolved=[])]
    return doc


def test_rc4_symmetric_candidates_are_ambiguous_warned_and_recorded(native):
    before = plate_doc()
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    amb = [c for c in contacts if c["status"] == "ambiguous"]
    assert [(c["before"], c["after"], c["state"]) for c in amb] == [
        (T23, "~inst2:body3|inst3:body5", "bonded"), (T23, "~inst2:body3|inst3:body9", "bonded")]
    # nothing carried: the old entry stays as it was (its bodies exist and no longer touch)
    assert doc["interfaces"] == before["interfaces"] and dropped == []
    s = studio("session", rows=contacts, doc=doc, dropped=dropped, reply=ra)
    pairs = [{"contact": "~inst2:body3|inst3:body5", "status": "ambiguous", "state": "bonded"},
             {"contact": "~inst2:body3|inst3:body9", "status": "ambiguous", "state": "bonded"}]
    assert s["warning"] == {"code": "CAD_CONTACT_UNCONFIRMED", "params": {"pairs": pairs}}
    record = steady(doc, h_mm=25, unconfirmed=pairs)
    keys = list(record)
    assert keys[keys.index("versions") + 1] == "unconfirmed_contacts" and record["unconfirmed_contacts"] == pairs


def test_rc11_the_ambiguous_replacement_saved_unconfirmed_is_inert_after_a_reopen(worker):
    before = plate_doc()
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    saved = json.loads(json.dumps(doc))                 # saved without confirming: the flags are not stored
    reopened = replay(saved)
    s = studio("reopen", doc=saved, reply=reopened)
    assert s["flags"] == [{"contact": T23, "status": "inert", "state": "none"}]
    assert s["warning"]["params"]["pairs"] == s["flags"]
    removed = studio("setState", doc=saved, a="inst2:body3", b="inst3:body3", state="bonded")
    assert removed["interfaces"] == []
    assert studio("reopen", doc=removed, reply=replay(removed))["flags"] == []


# ---- RC9: a wall through RC3's replacement, bonded and separated --------------------------------------------

def held_rates(record):
    c = record["values"]["conditions_w"]
    return c["bc7"], c["bc8"]


@pytest.mark.parametrize("state", ["bonded", "separated"])
def test_rc9_a_wall_through_the_replacement(native, state):
    # k1 = 10 W/(m K), k2 = 2 W/(m K), t = 10 mm each, A = 100 mm²: R = t/(k1 A) + t/(k2 A) = 10 + 50 K/W
    renamed = box_part("partdef20", body="body9")
    before = wall(interface=state, k2=2.0, parts=[renamed])
    before["bodies"].append(dict(body="partdef20:body9", material="mat6"))
    first = steady(before)
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    assert [(c["status"], c["state"]) for c in contacts] == [("remapped", state)]
    c = next(x for x in doc["conditions"] if x["id"] == "bc8")
    want = face("inst3", "side/right", body="body9")
    assert c["faces"] == [] and c["unresolved"][0]["reason"] == "replaced"
    doc = studio("resolve", doc=doc, id="bc8", index=0, faces=[want])
    second = steady(doc)
    tag = "~inst2:body3|inst3:body9"
    assert second["values"]["interfaces"][tag]["state"] == state
    if state == "bonded":
        r_closed = 0.01 / (10.0 * 1e-4) + 0.01 / (2.0 * 1e-4)
        for record in (first, second):
            q_cold, q_hot = held_rates(record)
            # outward rates: the cold side's held face (bc7, 300 K) gives the heat out (positive), the hot
            # side's (bc8, 400 K) takes it in (negative)
            assert q_cold == pytest.approx(-q_hot, rel=1e-9)
            assert 100.0 / q_cold == pytest.approx(r_closed, rel=1e-9)
        assert 100.0 / held_rates(second)[0] == pytest.approx(100.0 / held_rates(first)[0], rel=1e-9)
    else:
        # no heat passes (version 6 section 5): the interface's rate is 0, the held faces' rates are rounding
        # (at most 1e-12 of the closed-form ΔT/R = 100 K / 60 K/W)
        for record in (first, second):
            assert record["values"]["interfaces"][next(iter(record["values"]["interfaces"]))]["w"] == 0.0
            assert all(abs(w) <= 1e-12 * 100.0 / 60.0 for w in held_rates(record))
        assert doc["interfaces"] == [dict(bodies=["inst2:body3", "inst3:body9"], state="separated")]


# ---- RC10 on the worker's patches: the centroid's and the area's edges ---------------------------------------

D_CUBE = math.sqrt(300.0)          # the 10 mm cubes' diagonal: the centroid tolerance is 1e-3 x 17.32 mm


@pytest.mark.parametrize("inside", [True, False])
def test_rc10_centroid_edge_on_the_worker(worker, inside):
    # inst3's box slid by s along y: the patch is y s..10, its centroid moved by s / 2
    tol = 1e-3 * D_CUBE
    s = 2 * tol * (1 - 1e-3 if inside else 1 + 1e-3)
    before = wall(parts=[box_part("partdef20", y0=s)])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    (p,) = ra["contacts"][0]["patches"]
    assert p["centroid_mm"][1] == pytest.approx(5 + s / 2, abs=1e-12)
    assert rows(contacts)[0][2] == ("kept" if inside else "changed")


@pytest.mark.parametrize("inside", [True, False])
def test_rc10_area_edge_on_the_worker(worker, inside):
    # the x0.5 edge: inst3's box narrowed in z about its middle, the patch keeps its centroid and its area is
    # 10 (10 - 2a)
    a = 2.5 * (1 - 1e-3 if inside else 1 + 1e-3)
    before = wall(parts=[box_part("partdef20", h=10 - 2 * a, z0=a)])
    doc, contacts, dropped, rb, ra = replace(before, "partdef20")
    (p,) = ra["contacts"][0]["patches"]
    assert p["area_mm2"] == pytest.approx(10 * (10 - 2 * a), rel=1e-12)
    assert p["centroid_mm"] == pytest.approx([10, 5, 5], abs=1e-12)
    assert rows(contacts)[0][2] == ("kept" if inside else "changed")


# ---- RC12 and RC12b: a replacement file must still give each import its solid ------------------------------

def two_boxes(swap=False, h=10):
    """The STEP text of two boxes, body3 at x 0..10 and body6 at x 10..20 (both h tall), written in that order
    or the other (the same parts, numbered anew), and its solid list."""
    from simcase.studio import cad_replay
    a, b = (0, 0, 10, 10, h, 0, "body3"), (10, 0, 10, 10, h, 0, "body6")
    first, second = (b, a) if swap else (a, b)
    p = box_part("p", w=first[2], d=first[3], h=first[4], x0=first[0], y0=first[1], body=first[6], more=[second])
    doc = dict(format="openphysics-cad", version=13, name="Boxes", unit="mm", next_id=100, files=[], workplanes=p["workplanes"],
               commands=p["commands"], materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
    out = cad_replay.step_export(doc)
    assert out.get("ok"), out
    return out["text"], step_list(out["text"])


def imported(text, listed):
    """A part document importing both solids of `text` (body3 from the first, body5 from the second listed),
    with a separated interface between them."""
    import hashlib
    raw = text.encode()
    a, b = listed["solids"]
    return dict(format="openphysics-cad", version=13, name="Imported", unit="mm", next_id=20,
                files=[dict(id="file1", name="boxes.step", sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw), text=text)],
                workplanes=[], commands=[dict(op="import", id="import2", file="file1", body="body3", item=a["item"], occurrence=a["occurrence"]),
                                         dict(op="import", id="import4", file="file1", body="body5", item=b["item"], occurrence=b["occurrence"])],
                materials=[], bodies=[], interfaces=[dict(bodies=["body3", "body5"], state="separated")], conditions=[], studies=[])


def renumbered(text, by=1000):
    """The same file written again with every entity numbered `by` higher, as a writer that numbers anew
    gives it (STEP instance names are file-local, ISO 10303-21)."""
    import re
    head, data, tail = text.partition("DATA;")
    return head + data + re.sub(r"#(\d+)", lambda m: "#%d" % (int(m.group(1)) + by), tail)


def test_rc12_a_renumbered_file_is_remapped_and_its_faces_go_unresolved(worker):
    import hashlib
    text, item, occurrence = step_text(box_part("p"))
    again = renumbered(text)
    listed = dict(before=step_list(text), after=step_list(again))
    assert [s["item"] for s in listed["after"]["solids"]] == [item + 1000]
    digest = dict(sha256=hashlib.sha256(text.encode()).hexdigest(), bytes=len(text.encode()))
    before = wall()
    before["parts"] = [dict(id="partdef1", name="Imported", next_id=10, files=[dict(id="file2", name="slab.step", **digest, text=text)],
                            workplanes=[], commands=[dict(op="import", id="import3", file="file2", body="body4", item=item, occurrence=occurrence)])]
    before["bodies"] = [dict(body="inst2:body4", material="mat5"), dict(body="inst3:body4", material="mat6")]
    before["interfaces"] = [dict(bodies=["inst2:body4", "inst3:body4"], state="separated")]
    before["conditions"] = []
    rb = replay(before)
    ref = next(f["reference"] for b in rb["bodies"] if b["id"] == "inst3:body4" for f in b["face_table"] if f.get("reference"))
    before["conditions"] = [k("bc8", "fixed_temperature", kelvin=400, faces=[ref], unresolved=[])]
    rb = replay(before)
    out = studio("replaceAssemblyFile", doc=before, part="partdef1", file="file2", name="slab-again.step", text=again, listed=listed)
    after = out["doc"]
    assert after["parts"][0]["commands"][0]["item"] == item + 1000
    assert out["notice"]["remapped"] == [{"import": "import3", "from": item, "to": item + 1000}]
    # every face reference of the remapped import goes unresolved, for the user to pick again
    assert after["conditions"][0]["faces"] == []
    assert after["conditions"][0]["unresolved"] == [{"face": ref, "reason": "deleted", "candidates": []}]
    ra = replay(after)
    m = studio("match", before=before, after=after, rb=rb, ra=ra, scope=["inst2", "inst3"])
    assert rows(m["contacts"]) == [("~inst2:body4|inst3:body4", "~inst2:body4|inst3:body4", "kept", "separated")]
    # the user picks the face again: the same face under its new number
    new_refs = [f["reference"] for b in ra["bodies"] if b["id"] == "inst3:body4" for f in b["face_table"] if f.get("reference")]
    assert ref not in new_refs and len(new_refs) == len([f for b in rb["bodies"] if b["id"] == "inst3:body4" for f in b["face_table"]])
    picked = studio("resolve", doc=after, id="bc8", index=0, faces=[new_refs[0]])
    assert picked["conditions"][0]["faces"] == [new_refs[0]] and picked["conditions"][0]["unresolved"] == []
    replay(picked)


def test_rc12_the_same_boxes_written_in_the_other_order_are_remapped(worker):
    text, listed = two_boxes()
    again, relisted = two_boxes(swap=True)          # 204/362 -> 207/362 on the pinned writer
    doc = imported(text, listed)
    out = studio("replacePartFile", doc=doc, file="file1", name="boxes-again.step", text=again, listed=dict(before=listed, after=relisted))
    # each import goes to the solid of the new file with its old volume and centroid
    want = {}
    for c in doc["commands"]:
        was = next(s for s in listed["solids"] if s["item"] == c["item"])["measure"]
        now = next(s for s in relisted["solids"] if s["measure"]["volume"] == pytest.approx(was["volume"], rel=1e-12)
                   and s["measure"]["centroid"] == pytest.approx(was["centroid"], abs=1e-9))
        want[c["id"]] = now["item"]
    assert [c["item"] for c in out["doc"]["commands"]] == [want["import2"], want["import4"]]
    assert out["notice"]["remapped"] == [{"import": c["id"], "from": c["item"], "to": want[c["id"]]}
                                         for c in doc["commands"] if c["item"] != want[c["id"]]]
    rb, ra = replay(doc), replay(out["doc"])
    m = studio("match", before=doc, after=out["doc"], rb=rb, ra=ra, scope=None)
    assert rows(m["contacts"]) == [("~body3|body5", "~body3|body5", "kept", "separated")]


def test_a_solid_at_the_number_with_another_face_count_is_remapped_to_itself(worker):
    """The same product names at the import's number, but a hole added (7 faces instead of 6) and no other
    candidate: another solid by section 1.4, renumbered, and its one candidate is itself. It is remapped
    from N to N, so that its faces, which may be numbered anew, keep no condition by number."""
    import hashlib
    k_ = k
    box = box_part("p")["commands"]
    hole = {"op": "sketch", "id": "sketch20", "plane": "XY", "points": [{"id": "hc", "xy": [5.1, 5]}], "lines": [], "arcs": [],
            "circles": [{"id": "hr", "center": "hc", "r": 2.2}],
            "constraints": [k_("hx", "coordinate", point="hc", axis="x", value=5), k_("hy", "coordinate", point="hc", axis="y", value=5),
                            k_("hrr", "radius", curve="hr", value=2)]}
    cut = {"op": "extrude", "id": "extrude21", "sketch": "sketch20", "body": "body3", "operation": "cut", "depth": 10, "flip": False}
    from simcase.studio import cad_replay
    def written(cmds):
        d = dict(format="openphysics-cad", version=13, name="Slab", unit="mm", next_id=100, files=[], workplanes=[], commands=cmds,
                 materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
        out = cad_replay.step_export(d)
        assert out.get("ok"), out
        return out["text"]
    holed = written(box + [hole, cut])
    new = step_list(holed)
    (solid,) = new["solids"]
    plain = written(box)
    # the plain box numbered so that its solid sits at the holed one's number
    plain = renumbered(plain, solid["item"] - step_list(plain)["solids"][0]["item"])
    old = step_list(plain)
    assert old["solids"][0]["item"] == solid["item"] and old["solids"][0]["faces"] == 6 and solid["faces"] == 7
    raw = plain.encode()
    doc = dict(format="openphysics-cad", version=13, name="Slab", unit="mm", next_id=20,
               files=[dict(id="file1", name="slab.step", sha256=hashlib.sha256(raw).hexdigest(), bytes=len(raw), text=plain)], workplanes=[],
               commands=[dict(op="import", id="import2", file="file1", body="body3", item=solid["item"], occurrence=solid["occurrence"])],
               materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
    rb = replay(doc)
    refs = [f["reference"] for f in rb["bodies"][0]["face_table"] if f.get("reference")]
    doc["conditions"] = [k("bc5", "fixed_temperature", kelvin=300, faces=refs, unresolved=[])]
    replay(doc)
    out = studio("replacePartFile", doc=doc, file="file1", name="slab-holed.step", text=holed, listed=dict(before=old, after=new))
    after = out["doc"]
    assert out["notice"]["remapped"] == [{"import": "import2", "from": solid["item"], "to": solid["item"]}]
    assert after["commands"][0]["item"] == solid["item"]
    # no condition stays on a face by its number
    c = after["conditions"][0]
    assert c["faces"] == [] and [u["face"] for u in c["unresolved"]] == refs and all(u["reason"] == "deleted" for u in c["unresolved"])
    new_refs = [f["reference"] for f in replay(after)["bodies"][0]["face_table"] if f.get("reference")]
    assert len(new_refs) == 7 and set(refs) & set(new_refs), "numbers are reused: by number alone a condition would land on them"


def test_rc13_two_candidates_one_meeting_the_old_solid_is_taken(worker):
    text, listed = two_boxes()
    again = renumbered(text)
    relisted = step_list(again)
    assert len([s for s in relisted["solids"] if s["names"] == listed["solids"][0]["names"]]) == 2
    doc = imported(text, listed)
    out = studio("replacePartFile", doc=doc, file="file1", name="boxes-again.step", text=again, listed=dict(before=listed, after=relisted))
    a, b = listed["solids"]
    assert out["notice"]["remapped"] == [{"import": "import2", "from": a["item"], "to": a["item"] + 1000},
                                          {"import": "import4", "from": b["item"], "to": b["item"] + 1000}]
    assert [c["item"] for c in out["doc"]["commands"]] == [a["item"] + 1000, b["item"] + 1000]
    rb, ra = replay(doc), replay(out["doc"])
    m = studio("match", before=doc, after=out["doc"], rb=rb, ra=ra, scope=None)
    assert rows(m["contacts"]) == [("~body3|body5", "~body3|body5", "kept", "separated")]


def test_rc13b_two_candidates_neither_meeting_is_refused_naming_both(worker):
    text, listed = two_boxes()
    taller, _ = two_boxes(h=12)
    again = renumbered(taller)
    relisted = step_list(again)
    doc = imported(text, listed)
    out = studio("replacePartFile", doc=doc, file="file1", name="boxes-again.step", text=again, listed=dict(before=listed, after=relisted))
    p = out["refused"]["params"]
    assert out["refused"]["code"] == "CAD_IMPORT" and p["reason"] == "item" and p["import"] == "import2"
    assert p["candidates"] == [{"item": s["item"], "occurrence": s["occurrence"]} for s in relisted["solids"]]
    assert len(p["candidates"]) == 2


def test_rc12b_the_same_solids_at_a_changed_size_are_allowed_and_matched(worker):
    text, listed = two_boxes()
    taller, relisted = two_boxes(h=12)               # both 12 mm tall: the same numbers, names and face counts
    assert [s["item"] for s in listed["solids"]] == [s["item"] for s in relisted["solids"]]
    assert [s["measure"]["volume"] for s in relisted["solids"]] == pytest.approx([1200, 1200], rel=1e-12)
    before = imported(text, listed)
    rb = replay(before)
    out = studio("replacePartFile", doc=before, file="file1", name="boxes-taller.step", text=taller,
                 listed=dict(before=listed, after=relisted))
    after = out["doc"]
    # version 16 section 4.3: the imports, made before version 16, take the solids' names from the new file; nothing else changes
    names = [s["name"] for s in relisted["solids"]]
    assert names == ["body3", "body6"]
    assert after["commands"] == [dict(c, name=n) for c, n in zip(before["commands"], names)] and after["files"][0]["id"] == "file1"
    assert out["notice"]["filled"] == [{"import": "import2", "keys": ["name"]}, {"import": "import4", "keys": ["name"]}]
    ra = replay(after)
    m = studio("match", before=before, after=after, rb=rb, ra=ra, scope=None)
    # the patch grew to 120 mm² and its centroid rose 1 mm, past the centroid tolerance: changed (section 1.3)
    assert rows(m["contacts"]) == [("~body3|body5", "~body3|body5", "changed", "separated")]
    assert m["contacts"][0]["area_after_mm2"] == pytest.approx(120, rel=1e-12)
    assert m["doc"]["interfaces"] == before["interfaces"]
