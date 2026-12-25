# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What Studio shows of a second-order record read at the nodes (cad_document_v16.md sections 15.5 and 26), on the server's
own records: two bonded bars of two steels at order 2 (the nodal reading), the same record as it was written before it, and
a clamped strip whose largest stress stands at its held face.

- Hiding a body changes no colour of the others: a body's surface built alone takes each vertex's own body's row, the same
  value to the bit as with both bodies shown.
- The colour bar ends at the table's values read at the nodes (von Mises top, principal top and bottom), for the whole
  record and for one body shown.
- The stress maps are named "(read at the nodes)"; the note says the colours are read at the nodes and no gap is explained.
- A run read at the nodes against one that is not compares the von Mises by element means, and says so.
- The held-edge line names the support where the table's largest stands; a record without the key, or whose key names
  only another body, says nothing.

Needs the CAD worker and the compiled mesher (skipped without them, which is not a pass) and Node.
"""
import json
import subprocess
from pathlib import Path

import pytest

from simcase.studio import cad_study
from test_studio_cad_bonded_stress import face, native  # noqa: F401
from test_studio_cad_held_edge_maxima import strip
from test_studio_cad_nodal_stress import older, solve, two_bars

STATIC = Path(cad_study.__file__).parent / "static"

SCRIPT = r"""
import fs from 'node:fs';
const [file, base] = process.argv.slice(-2);
const {new: r, older: o, strip: s} = JSON.parse(fs.readFileSync(file, 'utf8'));
const B = await import(base + 'workspace-cad-body-surface.mjs'), S = await import(base + 'workspace-cad-structure-results.mjs');
const E = await import(base + 'workspace-cad-element-order.mjs'), C = await import(base + 'workspace-cad-compare.mjs');
const f32 = t => new Float32Array(Uint8Array.from(atob(t), c => c.charCodeAt(0)).buffer);
const names = r.field.region_names, out = {names};
// hiding a body: every vertex of the body left keeps its value to the bit
const all = B.bodyFieldSurface(r, names), one = B.bodyFieldSurface(r, [names[0]]);
const key = (s, i) => { const p = f32(s.positions); return [s.regions ? '' : '', p[3 * i], p[3 * i + 1], p[3 * i + 2]].join('|'); };
const vertexBody = s => { const b = new Array(s.counts.vertices).fill(null), idx = new Uint32Array(Uint8Array.from(atob(s.indices), c => c.charCodeAt(0)).buffer),
  tf = new Uint32Array(Uint8Array.from(atob(s.triangle_faces), c => c.charCodeAt(0)).buffer);
  for (let t = 0; t < tf.length; t++) for (let j = 0; j < 3; j++) b[idx[3 * t + j]] = s.faces[tf[t]].minus[0]; return b; };
const map = (s, k) => { const v = f32(s[k]), b = vertexBody(s), m = new Map(); for (let i = 0; i < v.length; i++) m.set(b[i] + key(s, i), v[i]); return m; };
const ns = r.field.nodal_stress, rowsOf = (t, k, c) => { const a = new Float64Array(Uint8Array.from(atob(t), x => x.charCodeAt(0)).buffer),
  b = new Uint32Array(Uint8Array.from(atob(ns.bodies), x => x.charCodeAt(0)).buffer), o = new Set();
  for (let i = 0; i < b.length; i++) if (b[i] === 0) o.add(Math.fround(a[k * i + c])); return o; };
const own = {von_mises: rowsOf(ns.von_mises_pa, 1, 0), principal_max: rowsOf(ns.principal_pa, 3, 0), principal_min: rowsOf(ns.principal_pa, 3, 2)};
for (const k of ['von_mises', 'principal_max', 'principal_min']) {
  const whole = map(all, k), part = map(one, k), shared = [...part].filter(([p]) => whole.has(p));
  // the vertices both surfaces have keep their value to the bit; every value of the body alone is one of its own rows
  out[k + '_kept'] = shared.length > 0 && shared.every(([p, v]) => Object.is(whole.get(p), v)) && [...part.values()].every(v => own[k].has(v));
}
out.reading = [all.stress_reading ?? null, one.stress_reading ?? null];
// the bar ends at the table's nodal values
const vals = Object.values(r.values.bodies), first = r.values.bodies[names[0]];
const end = (rec, k, shown) => { const x = S.structureSurface(rec, k, undefined, null, shown); return [x.temperature_min.value, x.temperature_max.value]; };
out.vm_top = end(r, 'von_mises')[1] === Math.max(...vals.map(b => b.max_von_mises_nodal_pa));
out.pr_ends = JSON.stringify(end(r, 'principal_max')) === JSON.stringify([Math.min(...vals.map(b => b.min_principal_nodal_pa)), Math.max(...vals.map(b => b.max_principal_nodal_pa))]);
out.one_top = end({...r, surface: one}, 'von_mises', [names[0]])[1] === first.max_von_mises_nodal_pa;
out.older_top = end(o, 'von_mises')[1] === o.surface.von_mises_max.value;
out.maps = S.structureMaps(r).map(m => m.en);
out.older_maps = S.structureMaps(o).map(m => m.en);
out.note = JSON.stringify(E.stressReadingText(r, true)) === JSON.stringify(E.NODAL_AVERAGE);
out.older_note = JSON.stringify(E.stressReadingText(o, false)) === JSON.stringify(E.ELEMENT_MEANS);
out.gap = S.nodalAverageText(r, null, 0);
// a run read at the nodes against an older one: element means for both
out.mixed = [C.mixedReading(o, r), C.mixedReading(r, r)];
const d = C.differenceSurface(o, r, 'von_mises'), same = C.differenceSurface(r, r, 'von_mises');
out.difference = d ? Math.abs(d.temperature_max.value) : null;
out.same = same ? f32(same.temperature).every(x => x === 0) : null;
// the held edge
out.held = S.heldEdgeText(s);
const {held_edge_maxima: _, ...bare} = r;
out.held_none = S.heldEdgeText(bare);
// a key that names only a body other than the one with the table's largest says nothing either
const low = Object.entries(r.values.bodies).sort((x, y) => x[1].max_von_mises_nodal_pa - y[1].max_von_mises_nodal_pa)[0][0];
out.held_other = S.heldEdgeText({...r, held_edge_maxima: {bodies: {[low]: {conditions: ['bc1']}}}});
console.log(JSON.stringify(out));
"""


def test_the_screen_of_a_record_read_at_the_nodes(native, tmp_path):
    record = two_bars(2)
    held = solve(strip(2, [dict(kind="fixed", faces=[face(0, "da")])]), 3.0)
    assert held["held_edge_maxima"] == dict(bodies=dict(body3=dict(conditions=["bc70"])))
    source = tmp_path / "records.json"
    source.write_text(json.dumps({"new": record, "older": older(record), "strip": held}))
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", SCRIPT, str(source), STATIC.as_uri() + "/"],
                              capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.fail("Node.js required")
    assert done.returncode == 0, done.stderr
    got = json.loads(done.stdout)
    assert len(got["names"]) == 2
    assert got["von_mises_kept"] and got["principal_max_kept"] and got["principal_min_kept"]
    assert got["reading"] == ["nodal_average", "nodal_average"]
    assert got["vm_top"] and got["pr_ends"] and got["one_top"] and got["older_top"]
    assert got["maps"][:3] == ["Von Mises stress (read at the nodes)", "Largest principal stress (read at the nodes)",
                               "Smallest principal stress (read at the nodes)"]
    assert got["older_maps"][:3] == ["Von Mises stress", "Largest principal stress", "Smallest principal stress"]
    assert got["note"] and got["older_note"] and got["gap"] is None
    assert got["mixed"] == [True, False]
    assert got["difference"] is not None and got["difference"] > 0 and got["same"] is True
    assert got["held"] == {
        "en": "The largest stress is on the edge of a held face (bc70). The value there may not settle on one number as the "
              "mesh is refined, so look at the stress away from it as well.",
        "ko": "가장 큰 응력이 고정한 면(bc70)의 가장자리에 있습니다. 이곳의 값은 메시를 줄여도 한 값에 모이지 않을 수 있으니, "
              "떨어진 곳의 응력도 함께 보세요."}
    assert got["held_none"] is None and got["held_other"] is None
