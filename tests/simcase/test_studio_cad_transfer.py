# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studies on different meshes and the field transfer between them (cad_document_v15.md sections 5, 8 to 10):
the test hook of TR7, the resolved settings per part, the meshes and transfers of a run. Needs the pinned CAD
worker and the compiled mesher."""
import copy

import pytest

from simcase.studio import cad_mesh

from test_studio_cad_study import FIXTURES, native  # noqa: F401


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
