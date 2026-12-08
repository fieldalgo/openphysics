# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 4 and 5 condition input of the CAD heat route (cad_document_v4.md section 6, which
cad_document_v5.md section 8 keeps).

These checks need no worker: an unresolved or empty condition list is refused before any
geometry is built, and the face sets become the named-boundary input after it.
"""
import pytest

from simcase.studio import cad_heat

P = "body1/extrude1/sketch1/"


def doc(conditions, version=4):
    return dict(format="openphysics-cad", version=version, name="Plate", unit="mm", next_id=9,
                workplanes=[], commands=[], conditions=conditions)


def bc(id, kelvin, faces, unresolved=()):
    return dict(id=id, kind="fixed_temperature", kelvin=kelvin, faces=list(faces), unresolved=list(unresolved))


class NoJobs:
    def claim_slot(self, _):
        raise AssertionError("an unresolved document reached the solver")


@pytest.mark.parametrize("reason,candidates", [("split", [P + "side/part2", P + "side/part3"]),
                                               ("merge", [P + "side/bottom"]), ("deleted", [])])
def test_any_unresolved_item_refuses_before_meshing(monkeypatch, reason, candidates):
    def no_mesh(*_, **__):
        raise AssertionError("an unresolved document was meshed")
    monkeypatch.setattr(cad_heat.cad_mesh, "generate", no_mesh)
    item = dict(face=P + "side/bottom", reason=reason, candidates=candidates)
    d = doc([bc("bc1", 320, [P + "end"]), bc("bc2", 300, [], [item])])
    reply = cad_heat.run(d, 2, 10, jobs=NoJobs())
    assert reply["ok"] is False and reply["code"] == "CAD_UNRESOLVED"
    assert reply["condition"] == "bc2" and reply["face"] == P + "side/bottom"
    assert "bc2" in reply["refused"] and P + "side/bottom" in reply["refused"]
    assert cad_heat.unresolved_refusal(d) == {k: reply[k] for k in reply}


def test_unresolved_with_faces_still_refuses():
    item = dict(face=P + "side/part2", reason="merge", candidates=[P + "side/bottom"])
    assert cad_heat.unresolved_refusal(doc([bc("bc1", 300, [P + "start"], [item])]))["code"] == "CAD_UNRESOLVED"


def test_no_face_is_unanchored(monkeypatch):
    monkeypatch.setattr(cad_heat.cad_mesh, "generate", lambda *_, **__: pytest.fail("meshed"))
    assert cad_heat.run(doc([]), 2, 10, jobs=NoJobs())["code"] == "CAD_HEAT_ANCHOR"
    assert cad_heat.unresolved_refusal(doc([])) is None


def test_face_sets_become_named_boundaries():
    d = doc([bc("bc1", 300, [P + "side/part2", P + "side/part3"]), bc("bc2", 320.5, [P + "end"])])
    assert cad_heat.fixed_temperatures(d) == ({P + "side/part2": 300.0, P + "side/part3": 300.0, P + "end": 320.5}, None)


def test_a_face_in_two_conditions_is_refused():
    d = doc([bc("bc1", 300, [P + "end"]), bc("bc2", 300, [P + "start", P + "end"])])
    fixed, refusal = cad_heat.fixed_temperatures(d)
    assert fixed is None and refusal["code"] == "CAD_CONDITION_OVERLAP" and refusal["face"] == P + "end"


def test_version_5_conditions_are_read_as_version_4(monkeypatch):
    monkeypatch.setattr(cad_heat.cad_mesh, "generate", lambda *_, **__: pytest.fail("meshed"))
    item = dict(face=P + "side/bottom", reason="split", candidates=[])
    blocked = [bc("bc1", 320, [P + "end"]), bc("bc2", 300, [], [item])]
    assert cad_heat.unresolved_refusal(doc(blocked, 5)) == cad_heat.unresolved_refusal(doc(blocked))
    assert cad_heat.run(doc(blocked, 5), 2, 10, jobs=NoJobs())["code"] == "CAD_UNRESOLVED"
    assert cad_heat.run(doc([], 5), 2, 10, jobs=NoJobs())["code"] == "CAD_HEAT_ANCHOR"
    sets = [bc("bc1", 300, [P + "side/part2", P + "side/part3"]), bc("bc2", 320.5, [P + "end"])]
    assert cad_heat.fixed_temperatures(doc(sets, 5)) == cad_heat.fixed_temperatures(doc(sets))
    overlap = [bc("bc1", 300, [P + "end"]), bc("bc2", 300, [P + "start", P + "end"])]
    assert cad_heat.fixed_temperatures(doc(overlap, 5))[1]["code"] == "CAD_CONDITION_OVERLAP"


@pytest.mark.parametrize("bad", [None, [], "x", dict(version=4, conditions="x"), dict(version=4, conditions=[1, None])])
def test_malformed_input_is_left_to_validation(bad):
    assert cad_heat.unresolved_refusal(bad) is None


def test_version_3_keeps_its_code():
    v3 = dict(version=3, pending_temperatures=[dict(face="x", kelvin=300, reason="split", candidates=[])])
    assert cad_heat.run(v3, 2, 10, jobs=NoJobs())["code"] == "CAD_BOUNDARY_RESELECT"
    assert cad_heat.unresolved_refusal(v3) is None


def test_the_mesh_route_refuses_an_unresolved_condition(monkeypatch):
    from simcase.studio import cad_mesh
    monkeypatch.setattr(cad_mesh.cad_replay, "replay", lambda *_, **__: pytest.fail("replayed"))
    item = dict(face=P + "side/bottom", reason="deleted", candidates=[])
    reply = cad_mesh.generate(doc([bc("bc1", 300, [], [item])]), 2, jobs=NoJobs())
    assert reply["ok"] is False and reply["code"] == "CAD_UNRESOLVED" and reply["condition"] == "bc1"
