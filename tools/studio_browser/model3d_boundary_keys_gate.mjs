// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Seeded gate: the name the page writes for a picked face covers on the server exactly what it means.
//   node tools/studio_browser/model3d_boundary_keys_gate.mjs http://127.0.0.1:8765 out-dir
// For card 1, card 2, card 1 without its via (the extrude route) and card 1 with its via made void, and
// for every face whose Use for is enabled (a name selects it alone; on the extrude route, a side tag),
// the page's own functions (workspace-model3d.mjs, loaded in a Studio page) give the name Use for →
// Fixed temperature writes (styledBoundaryName, as the page calls it); the document with that key goes to
// /api/model3d/check, and its boundary_keys faces are compared with the expected set (the face alone; on
// the extrude route its side's faces) by the page's own comparison (writtenFacesProblem). Each face is
// equal, or refused with words (by that comparison or by Run's reader in the kind's words). Threshold:
// 0 silent mismatches (sets that differ with no refusal). It writes report.json and exits non-zero
// if a face mismatches silently.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-boundary-keys-gate';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const read = name => readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static', name), 'utf8').then(JSON.parse);
const card1 = await read('model3d-layer-stack-3d.json'), card2 = await read('model3d-via-slab-3d.json');
const lone = structuredClone(card1);
lone.geometry.components.stack3d.features = lone.geometry.components.stack3d.features.filter(f => f.type === 'layers');
const voidVia = structuredClone(card1);
voidVia.geometry.components.stack3d.features.find(f => f.name === 'via').material = null;
const DOCS = {card1, card2, extrude: lone, 'void-via': voidVia};

const browser = await chromium.launch();
const report = {base, documents: {}};
let silent = 0;
try {
  const page = await browser.newPage();
  await page.goto(base + '/workspace');
  for (const [name, doc] of Object.entries(DOCS)) {
    const got = await page.evaluate(async doc => {
      const M = await import('/workspace-assets/workspace-model3d.mjs');
      const check = async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify({doc: d})})).json();
      const first = await check(doc), view = first.display, route = M.routeOf(doc, first);
      const ids = Object.values(doc.geometry.components)[0].features.map(f => f.name);
      const rows = [];
      for (const face of view.faces) {
        const usable = route === 'extrude' ? !!face.tag : face.alone.length > 0;
        if (!usable) continue;
        const key = M.styledBoundaryName(face, doc, view, ids, route);
        if (!key) { rows.push({face: face.id, key: null, outcome: 'no name'}); continue; }
        const next = M.setFixedTemperature(doc, key, '300');
        const a = await check(next), k = (a.boundary_keys || []).find(x => x.key === key);
        const expected = route === 'extrude' ? view.faces.filter(f => f.tag === face.tag).map(f => f.id) : [face.id];
        const server = k?.faces || [];
        const problem = M.writtenFacesProblem({name: key, faceId: face.id, expected, server});
        const runRefused = a.run && a.run.ok === false ? a.run.refused : null;
        const same = JSON.stringify([...expected].sort((x, y) => x - y)) === JSON.stringify([...server].sort((x, y) => x - y));
        rows.push({face: face.id, key, expected, server, outcome: same ? (runRefused ? 'equal, run refuses' : 'equal') : problem ? 'refused' : 'SILENT', problem, runRefused});
      }
      return {route, faces: view.faces.length, rows};
    }, doc);
    const tally = got.rows.reduce((t, r) => (t[r.outcome] = (t[r.outcome] || 0) + 1, t), {});
    silent += got.rows.filter(r => r.outcome === 'SILENT').length;
    report.documents[name] = {route: got.route, faces: got.faces, tried: got.rows.length, tally, rows: got.rows};
    console.log(`${name} (${got.route}): ${got.faces} faces, ${got.rows.length} tried, ${JSON.stringify(tally)}`);
  }
} finally {
  report.silent = silent;
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
console.log(silent ? `FAIL boundary keys gate: ${silent} silent mismatches` : 'PASS boundary keys gate: 0 silent mismatches');
if (silent) process.exit(1);
