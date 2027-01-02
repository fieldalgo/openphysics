# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A pair in contact or separated whose triangles the mesh does not part (cad_document_v17.md section 16).

Where every node of one of the pair's triangles is held to both bodies through a bonded neighbour, both sides share
that triangle whole. Two layouts:

- the band: blocks p, q, r in a row, e and f beside all three and bonded to them, at h 12 mm, longer than every edge of
  the 10 x 5 mm p|q face, so its only nodes are its four corners, each on e or f, whichever way its diagonal runs:
  separated with every body listed, the whole face is glued and the heat, structural and modes records warn
  W-SEPARATED-COARSE (share 1); in contact with e and f left out of the study, the listed node split parts the face and
  the contact carries the load across it (1 MPa on 10 x 5 mm, 50 N);
- the L: blocks p and q separated on a 10 x 5 mm face, e an L bonded to both round their x = 10 side and their
  z = 5 top. Whether a corner triangle of the pair's face has every node on e depends on the way the mesh's diagonal
  runs there (on main it stopped at h 5, 4, 3, 2, 1.5 and 1 mm, not at 2.5); at h 2 mm it does, and the test checks it
  did (the run in this process), so that a change of the mesh cannot pass it unseen; the run solves, the share under
  10 %, without a warning.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import numpy as np
import pytest

import cad_enclosure_docs as D
import cad_worker
from simcase.studio import cad_heat, cad_replay, cad_study

MAT = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=500.0,
           young_modulus=2.0e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture(scope="module")
def native():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")


def _replayed(cmds, workplanes=()):
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(cmds, list(workplanes)))
    assert refusal is None, refusal
    got = cad_replay.replay(dict(doc, version=17))
    assert got["ok"], got

    def face(body, axis, value):
        return [f["reference"] for b in got["bodies"] if b["id"] == body for f in b["face_table"]
                if f["surface"] == "plane" and f["reference"] and abs(f["centroid_mm"][axis] - value) < 1e-9]
    return doc, face


def l_layout(kind, order=1):
    """The L: p body3, q body6 separated, e body9; p's bottom at 300 K and e's top at 350 K (heat), else e's bottom
    held, with 1 MPa on q's far face (structural) or three modes."""
    cmds = [D.rect("s1", "XY", 0, 0, 10, 5, "a"), D.ext("e2", "s1", "body3", "new", 5),
            D.rect("s3", "XY", 0, 5, 10, 10, "b"), D.ext("e4", "s3", "body6", "new", 5),
            D.rect("s5", "XY", 10, 0, 15, 10, "c"), D.ext("e6", "s5", "body9", "new", 5),
            D.rect("s7", "wp1", 0, 0, 15, 10, "d"), D.ext("e8", "s7", "body9", "join", 3)]
    doc, face = _replayed(cmds, [D.wp(1, 5)])
    doc = dict(doc, version=17, next_id=300, materials=[MAT],
               bodies=[dict(body=b, material="mat90") for b in ("body3", "body6", "body9")],
               interfaces=[{"bodies": ["body6", "body3"], "state": "separated"}])
    if kind == "heat":
        return dict(doc, conditions=[
            dict(id="bc80", kind="fixed_temperature", kelvin=300.0, faces=face("body3", 2, 0.0), unresolved=[]),
            dict(id="bc81", kind="fixed_temperature", kelvin=350.0, faces=face("body9", 2, 8.0), unresolved=[])])
    conds = [dict(id="bc80", kind="fixed", faces=face("body9", 2, 0.0), unresolved=[])]
    if kind == "structural":
        conds.append(dict(id="bc82", kind="pressure", pa=1e6, faces=face("body6", 1, 10.0), unresolved=[]))
    study = dict(id="study99", name="S", kind=kind, **(dict(count=3) if kind == "modes" else {}), element_order=order)
    return dict(doc, conditions=conds, studies=[study])


def band(state, kind="structural", listed=True, held=True, order=1):
    """The band: p body3, q body6, r body9 in a row, e body12 and f body15 beside them; (q, p) in ``state``, the rest
    bonded; p's y = 0 face held, symmetry on p, q and r's z = 0 faces, 1 MPa on r's far face, and with ``held`` dx = 0
    on q and r's tops (nothing else holds them along x); a thermo_structural study also holds r's far face and puts
    p's y = 0 face at 300 K and r's far face at 350 K, from a reference of 300 K."""
    boxes = {"body3": (0, 0, 10, 5), "body6": (0, 5, 10, 10), "body9": (0, 10, 10, 15), "body12": (10, 0, 15, 15),
             "body15": (-5, 0, 0, 15)}
    cmds = []
    for k, (b, (x0, y0, x1, y1)) in enumerate(boxes.items()):
        cmds += [D.rect(f"s{100 + 2 * k}", "XY", x0, y0, x1, y1, f"k{k}"),
                 D.ext(f"e{101 + 2 * k}", f"s{100 + 2 * k}", b, "new", 5)]
    doc, face = _replayed(cmds)
    p, q, r = "body3", "body6", "body9"
    doc = dict(doc, version=17, next_id=300, materials=[MAT], bodies=[dict(body=b, material="mat90") for b in boxes],
               interfaces=[{"bodies": [q, p], "state": state}])
    if kind == "heat":
        return dict(doc, conditions=[
            dict(id="bc80", kind="fixed_temperature", kelvin=300.0, faces=face(p, 1, 0.0), unresolved=[]),
            dict(id="bc81", kind="fixed_temperature", kelvin=350.0, faces=face(r, 1, 15.0), unresolved=[])])
    conds = [dict(id="bc80", kind="fixed", faces=face(p, 1, 0.0), unresolved=[]),
             dict(id="bc81", kind="symmetry", faces=face(p, 2, 0.0) + face(q, 2, 0.0) + face(r, 2, 0.0), unresolved=[])]
    if kind == "structural":
        conds.append(dict(id="bc82", kind="pressure", pa=1e6, faces=face(r, 1, 15.0), unresolved=[]))
    if kind == "thermo_structural":
        conds += [dict(id="bc86", kind="fixed", faces=face(r, 1, 15.0), unresolved=[]),
                  dict(id="bc84", kind="fixed_temperature", kelvin=300.0, faces=face(p, 1, 0.0), unresolved=[]),
                  dict(id="bc85", kind="fixed_temperature", kelvin=350.0, faces=face(r, 1, 15.0), unresolved=[])]
    if held:
        conds.append(dict(id="bc83", kind="displacement", dx=0, faces=face(q, 2, 5.0) + face(r, 2, 5.0), unresolved=[]))
    study = dict(id="study99", name="S", kind=kind, **(dict(count=3) if kind == "modes" else {}),
                 **(dict(reference_kelvin=300.0) if kind == "thermo_structural" else {}), element_order=order,
                 **(dict(bodies=[p, q, r]) if listed else {}))
    return dict(doc, conditions=conds, studies=[study])


def _run(doc, h):
    if doc.get("studies"):
        return cad_study.run(doc, "study99", h, jobs=Jobs(), reuse=False)
    return cad_heat.run(doc, h_mm=h, jobs=Jobs(), reuse=False)


def _coarse(out):
    return [w for w in out["record"]["values"].get("warnings", []) if w["code"] == "W-SEPARATED-COARSE"]


def test_the_glued_triangles_leave_the_pairs_outer_faces_and_give_their_share():
    """A triangle both sides of a pair share whole is not an outer face of either; ``glued`` is its share of the
    pair's area on the first side named; triangles of one side only, and other pairs, stay."""
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0]], dtype=float)
    traces = {"~a|b@a": np.array([[0, 1, 2], [1, 3, 2]]), "~a|b@b": np.array([[0, 2, 1], [1, 4, 3]]),
              "~a|c@a": np.array([[0, 1, 2]])}
    out, glued = cad_study._apart_of(traces, nodes)
    np.testing.assert_array_equal(out["~a|b@a"], [[1, 3, 2]])
    np.testing.assert_array_equal(out["~a|b@b"], [[1, 4, 3]])
    np.testing.assert_array_equal(out["~a|c@a"], [[0, 1, 2]])
    assert glued == {"~a|b": 0.5}
    assert cad_study._apart_of({"~a|b@a": traces["~a|b@a"]}, nodes) == ({"~a|b@a": traces["~a|b@a"]}, {})


def test_the_warning_comes_above_a_tenth_and_not_for_a_pair_in_contact():
    """W-SEPARATED-COARSE above 10 % of a pair's area, from the listed meshes where a run built one, else from every
    mesh, the largest share of a pair; never for a pair solved in contact."""
    seen = cad_study.glued_seen()
    seen.clear()
    seen += [(False, {"~a|b": 0.5, "~c|d": 0.05}), (False, {"~c|d": 0.2})]
    got = cad_study.separated_warnings()
    assert [w["params"] for w in got] == [dict(pair="~a|b", share=0.5), dict(pair="~c|d", share=0.2)]
    assert got[0]["message"].startswith("separated pair ~a|b: 50% of its area")
    assert cad_study.separated_warnings(["~a|b"]) == got[1:]
    seen.append((True, {"~c|d": 0.05}))
    assert cad_study.separated_warnings() == []
    seen.clear()
    answer = dict(values=dict(warnings=[dict(code="W-P1-LOCKING", message="x")]))
    seen.append((False, {"~a|b": 1.0}))
    assert [w["code"] for w in cad_study.with_separated_warnings(answer)["values"]["warnings"]] == [
        "W-P1-LOCKING", "W-SEPARATED-COARSE"]
    seen.clear()
    assert cad_study.with_separated_warnings(dict(values={})) == dict(values={})


@pytest.fixture
def in_process(monkeypatch):
    """The study's solve child run in this process, so that its meshes' glued shares can be read here."""
    import json
    import types
    from simcase.studio import cad_memory
    real = cad_memory.popen

    def popen(args, limit, **kw):
        if cad_study.__spec__.name not in args:
            return real(args, limit, **kw)

        def communicate(data, timeout=None):
            return json.dumps(cad_study._reply(*json.loads(data))).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", popen)


@pytest.mark.parametrize("kind", ["structural", "modes"])
def test_an_l_neighbour_no_longer_stops_the_run(native, in_process, kind):
    """The L at h 2 mm: a corner triangle of the separated pair is shared whole (1.4 % of its area, checked); the run
    solves, where it stopped with a tetrahedral mesh contract violation, and gives no warning of it."""
    out = _run(l_layout(kind), 2.0)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "refused", "params")}
    shares = [g.get("~body3|body6", 0.0) for _, g in cad_study.glued_seen()]
    assert shares and 0.01 < max(shares) < 0.02, shares
    assert not _coarse(out)


@pytest.mark.parametrize("kind", ["heat", "structural", "modes"])
def test_a_separated_pair_the_mesh_joins_whole_is_solved_with_a_warning(native, kind):
    """The band at h 12 mm, every body listed, (q, p) separated: every triangle of the pair is shared (share 1),
    whichever way the diagonals run; the run, which stopped with a tetrahedral mesh contract violation, solves with
    W-SEPARATED-COARSE naming the pair, after the run's other warnings."""
    out = _run(band("separated", kind, listed=False, held=False) if kind != "structural"
               else band("separated", listed=False), 12.0)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "refused", "params")}
    (w,) = _coarse(out)
    assert w["params"] == dict(pair="~body3|body6", share=1.0)
    assert out["record"]["values"]["warnings"][-1] == w


@pytest.mark.parametrize("order", [1, 2])
def test_a_contact_joined_whole_through_left_out_bodies_carries_its_load(native, order):
    """The band at h 12 mm, (q, p) in contact, e and f left out: the listed node split parts the p|q face, and the
    contact carries the whole load across it, 1 MPa on 10 x 5 mm."""
    doc = band("contact")
    doc["studies"][0]["element_order"] = order
    out = _run(doc, 12.0)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "refused", "params")}
    contact = out["record"]["values"]["contacts"]["~body3|body6"]
    assert abs(contact["normal_force_n"] - 50.0) <= 1e-9 * 50.0
    assert not _coarse(out)


def test_the_same_contact_left_free_along_x_is_refused_as_free(native):
    """Without the tops held along x nothing holds q and r there (frictionless contact, symmetry across z only): the
    run is refused with contact_free, as at h 2 mm."""
    out = _run(band("contact", held=False), 12.0)
    assert out.get("code") == "CAD_STRUCTURE_ANCHOR", out
    assert out["params"]["reason"] == "contact_free" and out["params"]["bodies"] == ["body6", "body9"]


@pytest.mark.parametrize("order", [1, 2])
def test_the_heat_of_a_listed_thermo_structural_study_warns_from_the_whole_mesh(native, order):
    """Section 16, counted on the mesh each part solves on: with p, q and r listed the structure is solved on the
    listed mesh, which parts the p|q face (share 0), but the heat on the whole mesh, where at h 12 mm the face is glued
    whole (share 1). The record warns once for the pair, with the larger share; before, only the listed mesh was
    counted and no warning was given."""
    out = _run(band("separated", "thermo_structural", order=order), 12.0)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    got = _coarse(out)
    assert [w["params"]["pair"] for w in got] == ["~body3|body6"], got
    assert got[0]["params"]["share"] == pytest.approx(1.0, abs=1e-9)
