# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.richards2d_mesh`` and ``simcase.solve_richards2d``: the mesh ``run`` meshes for a ``flow.richards2d``
document and the solve on it, so that a caller (Studio's 2D page) can bound the mesh before solving. Registered
2026-12-23 (the Richards 2D page): every result array equal to ``simcase.run``'s, bit for bit, and the summary equal
but for its timing, on the shipped example, on a region document and with the resolution check; a refusal after
meshing is the same refusal as ``run``'s."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "richards_rain_ditch.json"


def _example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def _region():
    """A sand block with a void and a pond (a prescribed head that takes water in), three steps."""
    return {"openphysics": "0.3", "name": "A pond beside a buried box",
            "geometry": {"version": 1, "components": {"ground": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}, "background": {"material": "sand"},
                "features": [{"name": "box", "type": "rect", "x": 0.6, "y": 0.4, "w": 0.2, "h": 0.2, "material": None},
                             {"name": "pond", "type": "segment", "points": [[0, 1], [0.4, 1]]}],
                "boundary_tags": [{"tag": "pond", "select": {"boundary": {"feature": "pond"}}}]}}},
            "materials": {"sand": {"soil_model": {"type": "van_genuchten_mualem", "residual_water_content": 0.102,
                                                  "saturated_water_content": 0.368, "van_genuchten_alpha": "3.35 1/m",
                                                  "van_genuchten_exponent": 2, "pore_connectivity": 0.5,
                                                  "saturated_hydraulic_conductivity": "9.22e-5 m/s"}}},
            "physics": {"ground": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                   "prescribed_pressure_head": {"pond": "0 m"}, "free_drainage": ["bottom"],
                                   "initial_pressure_head": "-1 m"}},
            "mesh": {"element_size": "0.1 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 60, 120, 180]}},
            "results": {"save_fields": True, "plots": False}}


def _checked(doc):
    out = copy.deepcopy(doc)
    next(iter(out["physics"].values()))["resolution_check"] = True
    return out


@pytest.mark.parametrize("build", [_example, _region, lambda: _checked(_region())],
                         ids=["example", "region", "region with the resolution check"])
def test_the_split_route_equals_run(build):
    d = build()
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    b = simcase.solve_richards2d(d, simcase.richards2d_mesh(d))
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k]) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb
    assert [(x.code, x.path, x.message) for x in a.doc.diagnostics] == [(x.code, x.path, x.message)
                                                                        for x in b.doc.diagnostics]


def test_the_split_route_refuses_after_meshing_as_run_does():
    d = _example()
    entry = d["physics"]["flow"]
    entry["initial_pressure_head"] = "0 m"                     # saturated everywhere, no storage: nowhere to go
    del entry["initial_water_table"], entry["seepage_face"]
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.richards2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert (mesh_refusal.value.code, mesh_refusal.value.path) == (run_refusal.value.code, run_refusal.value.path)
    assert "richards2d_mesh" in simcase.__all__ and "solve_richards2d" in simcase.__all__
