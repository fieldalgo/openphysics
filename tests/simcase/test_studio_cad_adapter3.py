# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio keeps a structural record of analysis_adapter 3 (cad_document_v11.md section 10): a session holding one
is written, opened and written again to the same text, still 3. The record is a real version 16 run of two bonded
bars, whose surface splits the bonded rim per body, at first and at second order."""
import json
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_study


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def bar(i, y0, y1):
    """A 20 x 1 x 1 mm bar from y0 to y1, its own sketch, extrusion and body."""
    s, n = f"sketch{3 * i + 1}", lambda k: f"sketch{3 * i + 1}-{k}"
    points = dict(a=(0, y0), b=(20, y0), c=(20, y1), d=(0, y1))
    return [dict(op="sketch", id=s, plane="XY", points=[dict(id=n(p), xy=list(xy)) for p, xy in points.items()], circles=[], arcs=[],
                 lines=[dict(id=n(e), start=n(e[0]), end=n(e[1])) for e in ("ab", "bc", "cd", "da")],
                 constraints=[dict(id=n(p + axis), kind="coordinate", point=n(p), axis=axis, value=value)
                              for p, xy in points.items() for axis, value in zip("xy", xy)]),
            dict(op="extrude", id=f"extrude{3 * i + 2}", sketch=s, body=f"body{3 * i + 3}", operation="new", depth=1.0, flip=False)]


def face(i, edge):
    return f"body{3 * i + 3}/extrude{3 * i + 2}/sketch{3 * i + 1}/side/sketch{3 * i + 1}-{edge}"


@pytest.mark.parametrize("order", [1, 2])
def test_a_session_with_an_adapter_3_structural_record_is_saved_opened_and_saved_again(native, tmp_path, order):
    solid = dict(density=1000.0, specific_heat=1000.0, thermal_conductivity=1.0, poisson_ratio=0.0, thermal_expansion=0.0)
    doc = dict(format="openphysics-cad", version=16, name="Bonded bars", unit="mm", next_id=100, files=[], workplanes=[],
               commands=bar(0, 0, 1) + bar(1, 1, 2),
               materials=[dict(id="mat60", name="Steel", young_modulus=200e9, **solid), dict(id="mat61", name="Aluminium", young_modulus=70e9, **solid)],
               bodies=[dict(body="body3", material="mat60"), dict(body="body6", material="mat61")], interfaces=[],
               conditions=[dict(id="bc70", kind="fixed", faces=[face(0, "da"), face(1, "da")], unresolved=[]),
                           dict(id="bc71", kind="force", fx=10, fy=0, fz=0, faces=[face(0, "bc")], unresolved=[])],
               studies=[dict(id="study99", name="Study", kind="structural", **({"element_order": 2} if order == 2 else {}))])
    reply = cad_study.run(doc, "study99", 0.5, None, jobs=Jobs())
    assert reply["ok"], reply
    record = reply["record"]
    assert record["versions"]["analysis_adapter"] == 3
    assert record["mesh"].get("element_order", 1) == order
    source = tmp_path / "record.json"
    source.write_text(json.dumps(record))
    static = Path(cad_study.__file__).parent / "static"
    script = (f"Promise.all([import({json.dumps((static / 'workspace-cad-heat-record.mjs').as_uri())}),"
              f"import({json.dumps((static / 'workspace-model3d-session.mjs').as_uri())})]).then(([R,S])=>{{"
              f"const r=JSON.parse(require('fs').readFileSync({json.dumps(str(source))},'utf8'));"
              "const text=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(text));"
              "console.log(JSON.stringify({read:R.isCadStructuralRecord(r),adapter:back.runs[0].versions.analysis_adapter,"
              "same:S.writeModel3dSession(back.document,null,back.runs)===text}));})")
    try:
        proc = subprocess.run(["node", "-e", script], capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert proc.returncode == 0, proc.stderr
    assert json.loads(proc.stdout) == {"read": True, "adapter": 3, "same": True}
