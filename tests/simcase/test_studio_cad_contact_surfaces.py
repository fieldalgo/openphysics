# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The exact surfaces of a pair in contact (worker protocol 12, cad_document_v17.md section 11).

A `contacts` entry whose pair the document's interfaces set to `contact` carries `surfaces`, one [first body's,
second body's] per pair of `faces`: a cylinder, cone, sphere or torus with its values as the kernel holds them, in
the bodies' place (an assembly's instance turned and moved), and `outward`, +1 where the body's outward normal points
along the surface's own normal (away from the axis, the centre, the tube's centre circle), -1 for a hole; a plane or
a free-form face gives its kind alone. Checked here against the PLC the same reply carries:

- every vertex of the contact area's facets lies on its face's surface as written, within 1e-9 mm;
- a contact facet is written in the first body's outward sense, so its normal agrees with the first body's
  `outward` times the surface's own normal and disagrees with the second body's;
- for a pin, a cone, a ball in its seat, a ring in its groove (the torus seen from outside its tube and from
  inside), the pin turned and moved as an assembly's instance, and the pin imported from a STEP file;
- a pair that is not in contact (no interface, or `separated`) gives what it gave before, and the reply of a pair in
  contact differs from it only by `surfaces`; the worker keeps and gives back each state's reply apart, to the byte;
- a torus the kernel fits loosely to a spline face (the band of test_studio_cad_spline_torus.py, 0.028 mm off it) is
  sampled on its spline at a curve tolerance below that: its contact points lie 0.028 mm off the torus the reply gives
  (the PLC's `curved` says `projection`); above it, on the torus.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
import math
import os
import subprocess

import numpy as np
import pytest

import cad_contact_shapes as C
import cad_enclosure_docs as E
import cad_worker
import test_studio_cad_spline_torus as band_case

#: the pin, turned and moved as an assembly's instance
TURN = {"translation": [3.0, -2.0, 7.0], "rotation": {"axis": [1.0, 2.0, 3.0], "angle": 37.0}}


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def plc(worker, doc, *options, env=None):
    env = {k: v for k, v in (env or os.environ).items() if env is not None or not k.startswith("OPENPHYSICS_CAD_STEP_CACHE")}
    out = subprocess.run([worker, "--plc", *options], input=json.dumps(doc).encode(), capture_output=True, timeout=600,
                         check=True, env=env)
    reply = json.loads(out.stdout)
    assert reply.get("ok"), reply
    return reply, out.stdout


def on(s, points):
    """The signed distance (mm) of `points` (n x 3) from surface `s` as the reply writes it, and its own unit normal
    there (away from the axis, the centre or the tube's centre circle)."""
    with np.errstate(invalid="ignore", divide="ignore"):    # a point on the axis (a plane facet's) has no normal
        return _on(s, points)


def _on(s, points):
    p = np.asarray(points, dtype=float)
    kind = s["kind"]
    if kind == "cylinder":
        a = np.asarray(s["axis"])
        w = p - s["origin_mm"]
        r = w - np.outer(w @ a, a)
        length = np.linalg.norm(r, axis=1)
        return length - s["radius_mm"], r / length[:, None]
    if kind == "sphere":
        w = p - s["center_mm"]
        length = np.linalg.norm(w, axis=1)
        return length - s["radius_mm"], w / length[:, None]
    if kind == "cone":
        a, t = np.asarray(s["axis"]), s["half_angle_rad"]
        w = p - s["apex_mm"]
        z = w @ a
        r = w - np.outer(z, a)
        length = np.linalg.norm(r, axis=1)
        return length * math.cos(t) - z * math.sin(t), r / length[:, None] * math.cos(t) - np.outer(np.ones(len(p)), a) * math.sin(t)
    if kind == "torus":
        a = np.asarray(s["axis"])
        w = p - s["center_mm"]
        r = w - np.outer(w @ a, a)
        ring = np.asarray(s["center_mm"]) + r / np.linalg.norm(r, axis=1)[:, None] * s["major_mm"]
        q = p - ring
        length = np.linalg.norm(q, axis=1)
        return length - s["minor_mm"], q / length[:, None]
    raise AssertionError(f"no closed form for {kind}")


def contact_facets(reply, tag):
    """The contact area's facets as triangles (their outer loops: the facets of a curved surface are triangles)."""
    vertices = np.asarray(reply["plc"]["vertices_mm"], dtype=float)
    return [vertices[f[0]] for f, t in zip(reply["plc"]["facets"], reply["plc"]["tags"]) if t == tag]


def checked(reply):
    """For each curved surface of each pair in contact: (face, surface, triangles on it, largest distance), after the
    orientation of every one of those triangles is checked against both sides' `outward`."""
    found = []
    for c in reply["contacts"]:
        if "surfaces" not in c:
            continue
        assert len(c["surfaces"]) == len(c["faces"]), c
        triangles = contact_facets(reply, c["tag"])
        for pair, sides in zip(c["faces"], c["surfaces"]):
            for k, (face, s) in enumerate(zip(pair, sides)):
                if s["kind"] in ("plane", "bspline", "other"):
                    assert set(s) == {"kind"}, s
                    continue
                assert s["outward"] in (1, -1), s
                near = [t for t in triangles if np.abs(on(s, t)[0]).max() < 1e-6]
                assert near, (face, s)
                for t in near:
                    normal = np.cross(t[1] - t[0], t[2] - t[0])
                    own = on(s, t.mean(axis=0)[None])[1][0]
                    # the facet is written in the first body's outward sense
                    assert np.sign(normal @ own) * s["outward"] == (1 if k == 0 else -1), (face, s)
                found.append((face, s, len(near), max(np.abs(on(s, t)[0]).max() for t in near)))
    return found


def assembly(doc, placement):
    """A part document with a pair in contact, as the one part definition of an assembly with one instance at `placement`."""
    part = {"id": "partdef1", "name": "Part", "next_id": doc["next_id"], "files": doc["files"], "workplanes": doc["workplanes"],
            "commands": doc["commands"]}
    (pair,) = doc["interfaces"]
    return {"format": "openphysics-cad", "version": 17, "kind": "assembly", "name": "Turned", "unit": doc["unit"],
            "next_id": doc["next_id"] + 900, "parts": [part], "instances": [{"id": "inst1", "part": "partdef1", "placement": placement}],
            "constraints": [{"id": f"ac{doc['next_id'] + 901}", "kind": "fixed", "instance": "inst1"}], "materials": [], "bodies": [],
            "interfaces": [{"bodies": [f"inst1:{b}" for b in pair["bodies"]], "state": "contact"}], "conditions": [], "studies": []}


def imported(worker, doc):
    """The two bodies of a part document written to a STEP file by the worker and imported from it again, in contact."""
    plain = {k: doc[k] for k in ("format", "version", "name", "unit", "next_id", "files", "workplanes", "commands")}
    plain.update(materials=[], bodies=[], interfaces=[], conditions=[], studies=[])
    out = json.loads(subprocess.run([worker, "--step-export"], input=json.dumps(plain).encode(), capture_output=True, check=True).stdout)
    assert out["ok"], out
    listed = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": out["text"]}).encode(),
                                       capture_output=True, check=True).stdout)
    assert listed["ok"] and len(listed["solids"]) == 2, listed
    text = out["text"]
    import hashlib
    file = {"id": "file1", "name": "pin.step", "sha256": hashlib.sha256(text.encode()).hexdigest(), "bytes": len(text.encode()),
            "text": text}
    commands = [{"op": "import", "id": f"import{10 * k + 2}", "file": "file1", "body": f"body{10 * k + 3}", "item": s["item"],
                 "occurrence": s["occurrence"]} for k, s in enumerate(listed["solids"])]
    return {"format": "openphysics-cad", "version": 17, "name": "imported", "unit": "mm", "next_id": 60, "workplanes": [],
            "commands": commands, "materials": [], "bodies": [], "interfaces": [{"bodies": ["body3", "body13"], "state": "contact"}],
            "conditions": [], "studies": [], "files": [file]}


def case(worker, name):
    if name == "turned pin":
        return assembly(C.pin(1)[0], TURN)
    if name == "imported pin":
        return imported(worker, C.pin(1)[0])
    return getattr(C, name)(1)[0]


# (case, the curved surface kinds of its contact as [first body's, second body's], the first body's outward)
CASES = [("pin", ["cylinder", "cylinder"], -1), ("cone", ["cone", "cone"], -1), ("ball_seat", ["sphere", "sphere"], -1),
         ("torus_in_groove", ["torus", "torus"], -1), ("turned pin", ["cylinder", "cylinder"], -1),
         ("imported pin", ["cylinder", "cylinder"], None)]


@pytest.mark.parametrize("name,kinds,outward", CASES, ids=[c[0] for c in CASES])
def test_the_contact_points_lie_on_the_surfaces_and_face_their_bodies_outward(worker, name, kinds, outward):
    reply, _ = plc(worker, case(worker, name), "--h-mm=2.0")
    assert reply["protocol"] == 12
    found = checked(reply)
    curved = [(face, s) for face, s, n, d in found]
    assert [s["kind"] for _, s in curved] == kinds, curved
    # one side a hole (-1), the other a solid (+1): the groove's torus seen from outside its tube, the ring's from inside
    assert sorted(s["outward"] for _, s in curved) == [-1, 1], curved
    if outward is not None:
        assert curved[0][1]["outward"] == outward, curved
    for face, s, n, d in found:
        assert d <= 1e-9, (name, face, d)


def test_the_turned_instance_gives_its_surface_where_it_stands():
    """The turned pin's cylinder axis is the part's axis turned by the instance's rotation, its origin moved with it."""
    a = np.asarray(TURN["rotation"]["axis"]) / np.linalg.norm(TURN["rotation"]["axis"])
    angle = math.radians(TURN["rotation"]["angle"])
    turn = math.cos(angle) * np.eye(3) + math.sin(angle) * np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]]) \
        + (1 - math.cos(angle)) * np.outer(a, a)
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    plain, _ = plc(path, C.pin(1)[0], "--h-mm=2.0")
    moved, _ = plc(path, assembly(C.pin(1)[0], TURN), "--h-mm=2.0")
    (s0,) = [s for c in plain["contacts"] for pair in c["surfaces"] for s in pair if s["kind"] == "cylinder"][:1]
    (s1,) = [s for c in moved["contacts"] for pair in c["surfaces"] for s in pair if s["kind"] == "cylinder"][:1]
    axis = turn @ s0["axis"]
    assert abs(abs(np.dot(axis, s1["axis"])) - 1) < 1e-12
    # the moved origin lies on the moved axis line through the turned original origin
    o = turn @ s0["origin_mm"] + TURN["translation"]
    off = np.asarray(s1["origin_mm"]) - o
    assert np.linalg.norm(off - np.dot(off, axis) * axis) < 1e-9
    assert s1["radius_mm"] == pytest.approx(s0["radius_mm"], abs=1e-12)


def test_a_free_form_face_gives_its_kind_alone(worker):
    reply, _ = plc(worker, C.free_form(1)[0], "--h-mm=2.0")
    (c,) = [c for c in reply["contacts"] if "surfaces" in c]
    kinds = sorted(s["kind"] for pair in c["surfaces"] for s in pair)
    assert "bspline" in kinds, kinds
    assert all(set(s) == {"kind"} for pair in c["surfaces"] for s in pair if s["kind"] in ("plane", "bspline", "other"))
    checked(reply)


def test_a_pair_not_in_contact_gives_what_it_gave_before(worker):
    """No interface, or a separated pair: no `surfaces`; in contact, the same reply with `surfaces` added."""
    doc = C.pin(1)[0]
    contact, _ = plc(worker, doc, "--h-mm=2.0")
    for interfaces in ([], [dict(doc["interfaces"][0], state="separated")]):
        other, _ = plc(worker, dict(doc, interfaces=interfaces), "--h-mm=2.0")
        assert not any("surfaces" in c for c in other["contacts"])
        stripped = copy.deepcopy(contact)
        for c in stripped["contacts"]:
            c.pop("surfaces", None)
        assert json.dumps(stripped, sort_keys=True) == json.dumps(other, sort_keys=True)


def test_a_kept_reply_is_kept_apart_by_the_pairs_in_contact_and_given_back_to_the_byte(worker, tmp_path):
    """The worker keeps a `--plc` reply under the geometry, the request and, for a document with pairs in contact, those
    pairs (in name order): a document in contact keeps its own reply and takes it back unchanged, and a document whose
    pair is not in contact (no interface, or separated) neither takes it nor gives it its own."""
    env = dict(os.environ, OPENPHYSICS_CAD_STEP_CACHE=str(tmp_path), OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S="600")
    doc = C.pin(1)[0]
    plain, separated = dict(doc, interfaces=[]), dict(doc, interfaces=[dict(doc["interfaces"][0], state="separated")])
    _, fresh_plain = plc(worker, plain, "--h-mm=2.0")
    _, fresh_contact = plc(worker, doc, "--h-mm=2.0")
    entries = lambda: {p.name: p.stat().st_mtime_ns for p in tmp_path.rglob("*.plc.json")}

    _, got = plc(worker, plain, "--h-mm=2.0", env=env)
    assert got == fresh_plain and len(entries()) == 1
    _, got = plc(worker, doc, "--h-mm=2.0", env=env)
    assert got == fresh_contact and len(entries()) == 2        # its own entry, beside the plain one
    kept = entries()
    for d, fresh in ((doc, fresh_contact), (plain, fresh_plain), (separated, fresh_plain), (doc, fresh_contact)):
        _, got = plc(worker, d, "--h-mm=2.0", env=env)
        assert got == fresh
        assert entries() == kept                               # taken back: nothing written, nothing added


def test_a_loosely_fitted_torus_gives_its_torus_and_how_far_its_points_lie_off_it(worker):
    """The band's torus lies about 0.028 mm off the spline face (test_studio_cad_spline_torus.py); at a curve tolerance of
    0.02 mm the face is sampled on its spline (the PLC's `curved` entry for the contact says `projection`), so the
    contact points lie off the torus the reply gives by about that distance: measured 0.02803 mm, above the tolerance.
    A reader that puts points on the surface must take such a contact (sampling `projection`) from the PLC's points."""
    doc = band_case.band(20.014, band_case.enclosure)
    doc.update(version=17, interfaces=[{"bodies": ["body3", "body51"], "state": "contact"}])
    reply, _ = plc(worker, doc, "--h-mm=20", "--curve-tolerance-mm=0.02")
    (c,) = [c for c in reply["contacts"] if "surfaces" in c]
    tori = [s for pair in c["surfaces"] for s in pair if s["kind"] == "torus"]
    assert len(tori) == 2 and sorted(s["outward"] for s in tori) == [-1, 1], tori
    (curved,) = [k for k in reply["plc"]["curved"] if k["tag"] == c["tag"] and k["surface"] == "torus"]
    assert curved["sampling"] == "projection"
    triangles = [t for t in contact_facets(reply, c["tag"]) if np.abs(on(tori[0], t)[0]).max() < 0.1]
    off = max(np.abs(on(tori[0], t)[0]).max() for t in triangles)
    print(f"loosely fitted torus: {len(triangles)} contact triangles, points up to {off:.5f} mm off the torus")
    assert 0.02 < off < 0.03, off


def test_a_torus_sampled_on_its_torus_holds_its_points_on_it(worker):
    """The same band at a curve tolerance above the fit's distance (0.03 mm) is sampled on its torus: the points lie on
    the torus the reply gives."""
    doc = band_case.band(20.014, band_case.enclosure)
    doc.update(version=17, interfaces=[{"bodies": ["body3", "body51"], "state": "contact"}])
    reply, _ = plc(worker, doc, "--h-mm=20", "--curve-tolerance-mm=0.03")
    (c,) = [c for c in reply["contacts"] if "surfaces" in c]
    (curved,) = [k for k in reply["plc"]["curved"] if k["tag"] == c["tag"] and k["surface"] == "torus"]
    assert curved["sampling"] == "lattice"
    found = checked(reply)
    assert [s["kind"] for _, s, _, _ in found] == ["torus", "torus"]
    assert max(d for _, _, _, d in found) <= 1e-9



@pytest.mark.parametrize("tolerance, sampling", [(0.02, "projection"), (0.03, "lattice")])
def test_the_server_allows_a_contact_face_the_curve_tolerance_off_the_workers_torus(worker, tolerance, sampling):
    """Section 11.5 on the band: the server allows each curved contact face's points the curve tolerance in effect off
    the worker's surface. Its points lie 0.028 mm off the torus whether the face is sampled on its spline (at 0.02
    mm) or on the torus (at 0.03 mm: its edges are still the spline's), so at 0.02 mm the faces take their facets'
    normals and at 0.03 mm the torus's."""
    from simcase.studio import cad_mesh, cad_structure
    doc = band_case.band(20.014, band_case.enclosure)
    doc.update(version=17, interfaces=[{"bodies": ["body3", "body51"], "state": "contact"}])
    prepared, refusal = cad_mesh.prepare(doc, 20.0, tolerance, contact_pairs=True)
    assert refusal is None, refusal
    solid = prepared["solid"]
    assert cad_mesh.resolved_curve_tolerance(prepared["settings"]) == tolerance
    (c,) = [c for c in solid["contacts"] if c.get("surfaces")]
    (curved,) = [k for k in solid["plc"]["curved"] if k["tag"] == c["tag"] and k["surface"] == "torus"]
    assert curved["sampling"] == sampling
    for side in c["bodies"]:
        tori = [f for f in cad_structure.contact_surface(solid, c["tag"], side, tolerance * 1e-3)["faces"]
                if f["surface"] == "torus"]
        assert len(tori) == 1 and tori[0]["allowance"] == tolerance * 1e-3
        off = cad_structure.surface_normals(tori[0]["exact"], np.array(tori[0]["points_m"]))[1].max()
        assert 0.02e-3 < off < 0.03e-3, off
        fn, reason = cad_structure.face_normals(tori[0])
        if tolerance < 0.028:
            assert fn is None and "off the worker's torus" in reason, reason
        else:
            assert reason is None, reason
