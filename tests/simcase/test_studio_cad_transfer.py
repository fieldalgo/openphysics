# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studies on different meshes and the field transfer between them (cad_document_v15.md sections 5, 8 to 10):
the test hook of TR7, the resolved settings per part, the meshes and transfers of a run. Needs the pinned CAD
worker and the compiled mesher."""
import copy
import json

import pytest

from simcase.studio import cad_mesh, cad_study

from test_studio_cad_study import FIXTURES, LEFT, RIGHT, native  # noqa: F401
from test_studio_cad_structure import AXIAL
from test_studio_cad_structure import document as structure_document
from test_studio_cad_structure import run as structure_run


def cylinder():
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES["cylinder"]))
    assert refusal is None, refusal
    return doc


def test_the_plc_reply_hook_sees_every_replay_and_its_settings(native, monkeypatch):
    """TR7's hook (section 13): ``cad_mesh.PLC_REPLY_HOOK`` receives each --plc reply with the part's resolved
    settings and what it returns is the reply the mesh is built from; no route sets it."""
    assert cad_mesh.PLC_REPLY_HOOK is None
    seen = []

    def zero_deviation(solid, settings):
        seen.append(dict(settings))
        solid = copy.deepcopy(solid)
        for c in solid["plc"].get("curved", []):
            c["deviation_mm"] = 0.0
        return solid

    doc = cylinder()
    honest, refusal = cad_mesh.prepare(doc, 2.0, 0.1)
    assert refusal is None, refusal
    curved = honest["solid"]["plc"]["curved"]
    assert curved and all(c["deviation_mm"] > 0 for c in curved)
    monkeypatch.setattr(cad_mesh, "PLC_REPLY_HOOK", zero_deviation)
    injected, refusal = cad_mesh.prepare(doc, 2.0, 0.1)
    assert refusal is None, refusal
    assert seen == [dict(h_mm=2.0, curve_tolerance_mm=0.1)]
    assert all(c["deviation_mm"] == 0.0 for c in injected["solid"]["plc"]["curved"])
    assert cad_mesh.mesh_key(injected)[0] != cad_mesh.mesh_key(honest)[0]      # the key follows the reply


def _structure_doc(study, conditions, version=15):
    return dict(structure_document(conditions, study), version=version)


LINEAR = [dict(id="bc70", kind="fixed_temperature", kelvin=300, faces=[LEFT]),
          dict(id="bc71", kind="fixed_temperature", kelvin=400, faces=[RIGHT])]


def test_one_mesh_studies_keep_the_version_14_estimate_and_record(native):
    """TR8 on C's side: a version 15 document without ``mesh`` estimates and records as version 14 does, apart
    from ``record.document.version``; no ``meshes``, no ``transfers``."""
    study = dict(kind="thermo_structural", reference_kelvin=300)
    old, new = _structure_doc(study, LINEAR + AXIAL, 14), _structure_doc(study, LINEAR + AXIAL)
    a, b = cad_study.estimate(old, "study99", 2.0, None), cad_study.estimate(new, "study99", 2.0, None)
    assert a["ok"] and b == a and "meshes" not in b, (a, b)
    ra, rb = structure_run(old)["record"], structure_run(new)["record"]
    assert "meshes" not in rb and "transfers" not in rb
    assert rb["document"].pop("version") == 15 and ra["document"].pop("version") == 14
    for r in (ra, rb):                                      # a run id is new each run
        r.pop("measured", None), r.pop("run")
    assert json.dumps(ra) == json.dumps(rb)


def test_the_estimate_of_a_study_on_two_meshes(native):
    """Section 8: one entry per mesh in ``meshes``, the largest mesh's counts at the top level."""
    study = dict(kind="thermo_structural", reference_kelvin=300, mesh=dict(h_mm=1.3), heat_mesh=dict(h_mm=2.0))
    reply = cad_study.estimate(_structure_doc(study, LINEAR + AXIAL), "study99", 2.0, None)
    assert reply["ok"], reply
    meshes = reply["meshes"]
    assert [m["parts"] for m in meshes] == [["heat"], ["structure"]]
    assert [m["h_mm"] for m in meshes] == [2.0, 1.3]
    assert all(set(m) == {"parts", "h_mm", "tetrahedra", "nodes"} for m in meshes)
    largest = max(meshes, key=lambda m: m["tetrahedra"])
    assert reply["tetrahedra"] == largest["tetrahedra"] and reply["nodes"] == largest["nodes"]


@pytest.mark.parametrize("heat_mesh, run_tol, path", [
    (dict(h_mm=2.0, curve_tolerance_mm=3.0), None, "/studies/0/heat_mesh/curve_tolerance_mm"),
    (dict(h_mm=0.05), 0.1, "/studies/0/heat_mesh/h_mm"),
])
def test_a_curve_tolerance_above_the_resolved_size_is_refused(native, heat_mesh, run_tol, path):
    """Section 5, at run time: a part's resolved curve tolerance above its resolved h is CAD_RANGE at the field
    that came from the study, before the element limit."""
    study = dict(kind="thermo_structural", reference_kelvin=300, heat_mesh=heat_mesh)
    reply = cad_study.estimate(_structure_doc(study, LINEAR + AXIAL), "study99", 2.0, run_tol)
    assert reply.get("code") == "CAD_RANGE" and reply["path"] == path, reply


def test_the_advice_of_several_meshes_counts_the_base_once():
    """Section 8: one mesh is version 14's advice; parts on one mesh take the largest term, meshes add their
    terms above the 145 MB base, and a coupled run also takes the coupled sum over each part's own mesh."""
    from simcase.studio import cad_limits as lim
    heat, structure = (["steady_heat"], 40000.0, 9000.0), (["structural"], 90000.0, 18000.0)
    for coupled in (False, True):
        for kinds, t, n in (heat, structure, (["steady_heat", "structural"], 90000.0, 18000.0)):
            assert lim.advice_meshes([(kinds, t, n)], coupled=coupled) == lim.advice_mb(kinds, t, n, coupled=coupled)
    two = lim.advice_meshes([heat, structure])
    assert two == pytest.approx(lim.advice_mb(*heat) + lim.advice_mb(*structure) - lim.ADVICE_BASE_MB, rel=1e-15)
    coupled = lim.advice_meshes([heat, structure], coupled=True)
    summed = lim.ADVICE_BASE_MB + lim.COUPLED_FACTOR * (lim.SLOPES["steady_heat"] * 40000.0
                                                         + lim.SLOPES["structural"] * 90000.0) / 1000.0
    assert coupled == max(two, summed)
