# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The records of curved second-order runs (cad_document_v16.md section 17) through Studio's own readers: read, saved
in a session, opened and saved again unchanged, kept for browser recovery and read back, and read in values-only form.

The records are the server's own, made by cad_study.run with the worker, never written by hand: a plate whose hole wall
is meshed too coarsely to bend (listed in `straight_faces`), the same plate with straight edges, and a quarter tube whose
faces all curve. A key the server starts to write and the strict reader does not know fails here. The reader's rule both
ways is checked too: a curved record without `moved`, and a straight record with `straight_faces`, are refused, and so is a
record written before every second-order run read its stress at the nodes, straight with that stress or curved without it.

Needs the CAD worker built from this tree, the compiled mesher and Node; without the worker or the mesher it is skipped,
which is not a pass.
"""
import copy
import json
import math
import subprocess
from pathlib import Path

import pytest
import cad_worker

import test_studio_cad_curved as C
from test_studio_cad_nodal_stress import older
from simcase.studio import cad_heat, cad_study

STATIC = Path(cad_heat.__file__).parent / "static"


def run(doc, h, tolerance):
    reply = cad_study.run(doc, "study99", h, tolerance, jobs=C.Jobs(), reuse=False)
    assert reply["ok"], reply
    return reply["record"]


@pytest.fixture(scope="module")
def records():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    doc, h, tolerance = C.coarse_hole()
    find = C.faces(doc)
    held = [dict(kind="fixed", faces=find("body3", "plane", 0, 0.0)),
            dict(kind="force", fx=1000.0, fy=0.0, fz=0.0, faces=find("body3", "plane", 0, 60.0))]
    tube = C.quarter()
    tf = C.faces(tube)
    bore = C.symmetry(tf) + [dict(kind="pressure", pa=1e7, faces=tf("body3", "cylinder", radius=C.A))]
    return {"wall_left_straight": run(C.study(doc, held, "structural"), h, tolerance),
            "straight_edges": run(C.study(doc, held, "structural", shape=None), h, tolerance),
            "curved_tube": run(C.study(tube, bore, "structural"), 2 * math.sqrt(2 * C.B * C.B + C.L * C.L) / 20, None)}


CHECK = """
import {readFileSync} from 'node:fs';
const S = %s;
const R = await import(S + 'workspace-cad-heat-record.mjs');
const Ss = await import(S + 'workspace-model3d-session.mjs'), Rc = await import(S + 'workspace-model3d-recovery.mjs');
const out = {};
for (const [name, r] of Object.entries(JSON.parse(readFileSync(%s, 'utf8')))) {
  const row = out[name] = {read: R.isCadStructuralRecord(r)};
  const text = Ss.writeModel3dSession(r.document, null, [r]), back = Ss.readModel3dSession(JSON.parse(text));
  row.opened = back.runs.length === 1 && JSON.stringify(back.runs[0]) === JSON.stringify(r);
  row.again = Ss.writeModel3dSession(back.document, null, back.runs) === text;
  const kept = Rc.model3dRecoveryText(r.document, [r]);
  const stored = Rc.readModel3dRecovery({version: 1, savedAt: new Date().toISOString(), session: kept.text});
  row.recovered = kept.ok && !stored.review && JSON.stringify(stored.offer.session.runs[0]) === JSON.stringify(r);
  row.values_only = r.maps === 'kept' ? R.isCadStructuralRecord(Rc.valuesOnlyRecord(r)) : null;
}
console.log(JSON.stringify(out));
"""

READ = """
import {readFileSync} from 'node:fs';
const R = await import(%s + 'workspace-cad-heat-record.mjs');
const x = JSON.parse(readFileSync(%s, 'utf8'));
console.log(JSON.stringify(Object.fromEntries(Object.entries(x).map(([k, r]) => [k, R.isCadStructuralRecord(r)]))));
"""


def node(script, records, tmp_path):
    source = tmp_path / "records.json"
    source.write_text(json.dumps(records))
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script % (json.dumps(STATIC.as_uri() + "/"), json.dumps(str(source)))],
                              capture_output=True, text=True, timeout=300)
    except FileNotFoundError:
        pytest.fail("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_curved_records_are_read_saved_opened_and_recovered(records, tmp_path):
    wall, straight, tube = records["wall_left_straight"], records["straight_edges"], records["curved_tube"]
    # the records hold what the test is about: a face listed, none, and the keys only on the curved study
    assert [f["kept"] for f in wall["mesh"]["straight_faces"]].count("straight") == 1
    assert tube["mesh"]["straight_faces"] == [] and "moved" in tube["mesh"] and "edge_nodes_m" in tube["field"]
    assert not {"moved", "straight_faces"} & set(straight["mesh"]) and "edge_nodes_m" not in straight["field"]
    assert all("max_von_mises_nodal_pa" in b for b in tube["values"]["bodies"].values())
    got = node(CHECK, records, tmp_path)
    assert sorted(got) == sorted(records)
    bad = {n: row for n, row in got.items()
           if not (row["read"] and row["opened"] and row["again"] and row["recovered"] and row["values_only"] in (True, None))}
    assert not bad, bad


def test_the_curved_keys_only_in_a_curved_study(records, tmp_path):
    wall, straight = records["wall_left_straight"], records["straight_edges"]
    cases = {"curved": wall, "straight": straight}
    b = copy.deepcopy(wall); del b["mesh"]["moved"]; cases["curved without moved"] = b
    b = copy.deepcopy(wall); del b["mesh"]["straight_faces"]; cases["curved without straight_faces"] = b
    b = copy.deepcopy(wall); del b["field"]["edge_nodes_m"]; cases["curved without edge_nodes_m"] = b
    b = copy.deepcopy(straight); b["mesh"]["straight_faces"] = []; cases["straight with straight_faces"] = b
    b = copy.deepcopy(straight)
    for x in b["values"]["bodies"].values():
        x.update(max_von_mises_nodal_pa=1.0, max_von_mises_nodal_at_mm=[0.0, 0.0, 0.0])
    cases["straight with a nodal stress"] = b                          # below what its own field reads at the nodes
    old = older(straight)                                              # written before a straight record had any (section 15.5)
    cases["older straight"] = old
    b = copy.deepcopy(old)
    for x, new in zip(b["values"]["bodies"].values(), straight["values"]["bodies"].values()):
        x.update({k: new[k] for k in ("max_von_mises_nodal_pa", "max_von_mises_nodal_at_mm")})
    cases["older straight with a curved record's nodal stress"] = b
    b = copy.deepcopy(old); b["field"]["nodal_stress"] = straight["field"]["nodal_stress"]; cases["older straight with the nodal field"] = b
    b = older(wall)
    for x, new in zip(b["values"]["bodies"].values(), wall["values"]["bodies"].values()):
        x.update({k: new[k] for k in ("max_von_mises_nodal_pa", "max_von_mises_nodal_at_mm")})
    cases["older curved"] = b
    cases["older curved without its nodal stress"] = older(wall)
    b = copy.deepcopy(straight); b["field"]["edge_nodes_m"] = wall["field"]["edge_nodes_m"]; cases["straight with edge_nodes_m"] = b
    b = copy.deepcopy(wall); b["mesh"]["straight_faces"][0]["reason"] = "bent"; cases["unknown reason"] = b
    got = node(READ, cases, tmp_path)
    assert got == {"curved": True, "straight": True, "curved without moved": False, "curved without straight_faces": False,
                   "curved without edge_nodes_m": False, "straight with straight_faces": False,
                   "straight with a nodal stress": False, "unknown reason": False, "older straight": True,
                   "older straight with a curved record's nodal stress": False, "older straight with the nodal field": False,
                   "older curved": True, "older curved without its nodal stress": False, "straight with edge_nodes_m": False}
