# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The estimate at two to four sizes in one request (``cad_study.estimate_sizes``, ``POST
/api/model3d/cad/estimate-sizes``): the worker replays the document once for every size (``h_list``), then each
size's estimate reads it from the worker's cache. The replay and the estimate are replaced here, so the order of the
calls and the answer's shape are what is tested; the timing (two sizes of NIST FTC-11 in about 6 s against about 11 s
one at a time) was measured with the worker."""
import pytest

from simcase.studio import cad_replay, cad_study


@pytest.fixture
def calls(monkeypatch):
    seen = []

    def replay(doc, **kw):
        seen.append(("replay", kw))
        return [dict(ok=True) for _ in kw["h_list"]]

    def estimate(doc, study=None, h_mm=None, curve_tolerance_mm=None):
        seen.append(("estimate", h_mm, study, curve_tolerance_mm))
        return dict(ok=True, tetrahedra=int(1000 / h_mm ** 3), time_s=1.0)

    monkeypatch.setattr(cad_replay, "replay", replay)
    monkeypatch.setattr(cad_study, "estimate", estimate)
    return seen


def test_one_replay_for_every_size_then_each_estimate_in_order(calls):
    out = cad_study.estimate_sizes({"version": 16}, "study9", [2, 4], 0.1)
    assert out == {"ok": True, "sizes": [dict(h_mm=2, ok=True, tetrahedra=125, time_s=1.0),
                                         dict(h_mm=4, ok=True, tetrahedra=15, time_s=1.0)]}
    assert calls == [("replay", dict(for_mesh=True, h_list=[2, 4], curve_tolerance_mm=0.1)),
                     ("estimate", 2, "study9", 0.1), ("estimate", 4, "study9", 0.1)]


@pytest.mark.parametrize("h_list", [None, [2], [1, 2, 3, 4, 5], [2, 0], [2, -1], [2, "4"], [2, True], [2, float("nan")], "2,4"])
def test_a_list_of_another_length_or_kind_is_refused_before_the_worker(calls, h_list):
    out = cad_study.estimate_sizes({"version": 16}, None, h_list)
    assert (out["code"], out["path"]) == ("CAD_SCHEMA", "/h_list")
    assert calls == []


def test_a_refusal_of_the_whole_replay_stands_for_every_size(monkeypatch):
    busy = dict(ok=False, code="CAD_BUSY", refused="The CAD worker is busy. Try again.")
    monkeypatch.setattr(cad_replay, "replay", lambda doc, **kw: [busy] * len(kw["h_list"]))
    monkeypatch.setattr(cad_study, "estimate", lambda *a, **k: pytest.fail("no estimate after a whole refusal"))
    assert cad_study.estimate_sizes({"version": 16}, None, [2, 4]) == busy


def test_a_size_refused_by_the_replay_is_still_estimated_for_its_own_words(monkeypatch):
    monkeypatch.setattr(cad_replay, "replay", lambda doc, **kw: [dict(ok=True), dict(ok=False, code="CAD_MESH_UNSUPPORTED")])
    monkeypatch.setattr(cad_study, "estimate", lambda doc, study, h, tol: dict(ok=False, code="CAD_MESH_UNSUPPORTED") if h == 4
                        else dict(ok=True, tetrahedra=10, time_s=1.0))
    out = cad_study.estimate_sizes({"version": 16}, None, [2, 4])
    assert [s["ok"] for s in out["sizes"]] == [True, False]
