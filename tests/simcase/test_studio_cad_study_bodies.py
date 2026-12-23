# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 16 section 18, a study's bodies, on the server: until the solve on the listed bodies is built, a structural
or heat-structure study that lists its bodies is refused with CAD_STUDY_BODIES ``not_built``, on the synchronous route
and on the job route alike, before anything is meshed, so that no run solves the whole model as if the key were
absent. A study without the key is checked as before. Needs the pinned CAD worker and the compiled mesher; without
them the tests are skipped, not passed.
"""
import pytest

import test_studio_cad_accepted_structure as T
from simcase.studio import cad_mesh, cad_study

native = T.native


def listed(kind, every=False):
    doc, h, body = T.straight(kind)
    names = [b["body"] for b in doc["bodies"]] if every else [body]
    return dict(doc, studies=[dict(s, bodies=names) for s in doc["studies"]]), h


@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
@pytest.mark.parametrize("every", [False, True])
def test_a_study_that_lists_its_bodies_is_refused_before_meshing(native, monkeypatch, kind, every):
    doc, h = listed(kind, every)
    monkeypatch.setattr(cad_mesh, "prepare", lambda *a, **k: pytest.fail("meshing was prepared"))
    refused = cad_study.check(doc, "study99", h)["refusal"]
    assert refused["code"] == "CAD_STUDY_BODIES" and refused["params"] == dict(reason="not_built", study="study99")
    assert "Remove the list to solve every body." in refused["refused"]


def test_the_job_route_refuses_it_when_the_run_is_asked_for(native):
    import test_studio_cad_order2_limits as O
    from simcase.studio import cad_runs
    doc, h = listed("structural")
    class Slots(O.Jobs):
        def child_running(self):
            return False
    started = cad_runs.CadRuns(Slots()).start(doc, "study99", h)
    assert started["code"] == "CAD_STUDY_BODIES" and started["params"] == dict(reason="not_built", study="study99")


@pytest.mark.parametrize("kind", ["structural", "thermo_structural"])
def test_without_the_key_the_study_is_checked_as_before(native, kind):
    doc, h, _ = T.straight(kind)
    assert "refusal" not in cad_study.check(doc, "study99", h)
