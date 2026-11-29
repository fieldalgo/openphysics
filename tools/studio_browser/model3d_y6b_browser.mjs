// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Y6b in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_y6b_browser.mjs http://127.0.0.1:8765 out-dir [Y6b2,...]
// Pre-registered checks (thresholds fixed before measuring, accepted by the coordinator):
//  Y6b2 card 1 (z0 held): face 5 → Use for → Fixed temperature fills "z1"; 330 + Apply reads "Fixed
//       temperature 330 K on z1."; after Run the table has "Heat rate through z0" and "… z1" and no row naming
//       stack.top.top; Heat transfer → Use picked face fills "z1" with "Filled from the picked face 5: z1.": 2/2.
//  Y6b1 card 1, counting pixels in the pick colour #d1242f (within 12/255) on a canvas seen from −Z (the bottom, z0)
//       or +Z (the top, face 5): (1) pick face 5, then open Fixed temperature 1 (z0): the geometry canvas's lit faces
//       are "0" (z0's), no face is picked, more than 0 such pixels from −Z and 0 from +Z; (2) meshed, pick face 5,
//       open z0, Mesh view: more than 0 from −Z, 0 from +Z (the earlier pick not drawn); (3) face 5 → Use for → New
//       selection "lid", then open selection:lid: the lit faces are "5", more than 0 from +Z: 3/3.
//  Y6b3 a lone layers document (extrude route, card 1 without its via): pick an x0 face, Use for → Fixed
//       temperature fills "left" (the route's side name); 300 + Apply reads "Fixed temperature 300 K on left.",
//       and Run completes (card 1's heat source kept): 1/1.
//  PX2a card 1: the 10 faces of W4 added one by one to one named selection (Use for → New selection on the first,
//       then its page's Add picked face): after each add k the server's faces of the written selection equal those of
//       {"boundary": {"any": W4[0..k]}} typed by hand, and (Y6b-4) the faces lit in the view (#m3-canvas
//       data-highlight) are those server entries: 10/10.
//  PX2b card 1 (meshloom): W4's 4 outer faces on one Fixed temperature (Use for → Fixed temperature 300 K on the first,
//       then Add picked face): after each the feature's faces equal the hand-typed any over them, on one key: 4/4;
//       via.x0 is refused with the heat kind's words and the document unchanged: 1/1; then Run completes with
//       "Heat rate through Fixed temperature 2 (fixed_temperature_2)" (review F6: the label and the key). (300 K, z0's value: stack.sub.domain.x0 meets z0 at an edge, and
//       two values there are refused by the solve as conflicting temperatures.)
//  PX2c card 2 (builder): Fixed temperature 1 (z0) + Add picked face x0 and y1: keys z0, x0, y1, each 300 K, no
//       selection, one tree row "Fixed temperature 1 · 4 faces · 300 K" (z0 is two faces): 1/1.
//  PX2d a lone layers document (extrude route, card 1 without its via): Fixed temperature 1 (z0) + Add picked face on
//       an x0 face and a y1 face: keys z0, left, top, each 300 K, one row "· 7 faces · 300 K", and Run's reader
//       takes it: 1/1.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-y6b-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const CARD = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-layer-stack-3d.json'), 'utf8'));
const CARD2 = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}, url = '/workspace', context = null) {
  const ctx = context || await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {console: [], pageErrors: [], foreign: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + url);
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const serverCheck = (page, doc) => page.evaluate(async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'},
  body: JSON.stringify({doc: d})})).json(), doc);
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter');
  await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000});
  await page.waitForTimeout(200);
}
// occurrences of a text in the page's rendered text (Details closed or open both count once)
const occurrences = (page, text) => page.evaluate(t => document.body.innerText.split(t).length - 1 + [...document.querySelectorAll('details:not([open])')]
  .reduce((n, d) => n + ([...d.childNodes].filter(c => c.nodeName !== 'SUMMARY').map(c => c.textContent).join('').split(t).length - 1), 0), text);

async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  // the first save names the file; a later one asks "Download again?" (a download cannot replace the file)
  const asked = await Promise.race([page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => 'name'),
    page.waitForSelector('#download-again[open]', {timeout: 3000}).then(() => 'again')]).catch(() => null);
  if (asked === 'name') await page.click('#save-name-download');
  if (asked === 'again') await page.getByRole('button', {name: 'Download again', exact: true}).click();
  return readFile(await (await done).path(), 'utf8');
}
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc});
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});

const W4 = ['stack.sub.domain.x0', 'stack.oxide.domain.y1', 'stack.top.domain.x1', 'stack.top.top', 'via.x0', 'via.x1',
  'via.y0', 'via.y1', 'via.z0', 'via.z1'];
const docNow = async page => JSON.parse(await save(page)).models.find(m => m.kind === 'model3d').session.document;
const faceIds = async (page, doc) => Object.fromEntries((await serverCheck(page, doc)).display.faces.flatMap(f => f.alone.map(n => [n, f.id])));
async function pickFace(page, id) {
  await page.click(`#m3-faces li[data-face="${id}"]`);
  await page.waitForFunction(i => document.getElementById('m3-names')?.dataset.face === String(i), id, {timeout: 10000});
}
async function addPicked(page, text) {
  await page.click('#m3-sel-add');
  await page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), text, {timeout: 30000});
  await checked(page);
}
// the faces the server resolves each selection of `sels` to, in card's geometry
async function resolveAll(page, card, sels) {
  const doc = structuredClone(card); Object.values(doc.geometry.components)[0].selections = sels;
  return Object.fromEntries((await serverCheck(page, doc)).selections.map(s => [s.name, s.entries]));
}
const note = (page, key) => page.evaluate(k => document.querySelector(`#tree [data-m3-node="${CSS.escape(k)}"]`)?.textContent ?? null, key);
const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const CARD2X = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const browser = await chromium.launch();
try {
  if (want('Y6b2')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
    const filled = await page.evaluate(() => document.getElementById('m3-use-name')?.value ?? null);
    await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
    await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
    const notice = await page.evaluate(() => (document.getElementById('mp-messages')?.textContent || '').match(/Fixed temperature 330 K on [^.]+\./)?.[0] || '');
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(400);
    const labels = await page.evaluate(() => [...document.querySelectorAll('#m3-values tr th')].map(t => t.textContent));
    // Heat transfer's Use picked face, with face 5 still picked
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    await page.click('#m3-fixed-from-face');
    const fromFace = await page.evaluate(() => ({name: document.querySelector('[data-m3-add-fixed] input[name=name]')?.value ?? null, line: document.getElementById('m3-fixed-from-face-why')?.textContent ?? null}));
    const rows = [
      filled === 'z1' && notice === 'Fixed temperature 330 K on z1.' && labels.includes('Heat rate through z0') && labels.includes('Heat rate through z1') && !labels.some(l => l.includes('stack.top.top')),
      fromFace.name === 'z1' && fromFace.line === 'Filled from the picked face 5: z1.',
    ];
    record('Y6b2', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, filled, notice, labels, fromFace});
    await ctx.close();
  }
  if (want('Y6b1')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const lit = id => page.evaluate(i => document.getElementById(i)?.dataset.highlight ?? null, id);
    // review F9: the pick colour's pixels on a canvas, seen from a view (+z: the top, face 5; −z: the bottom, z0's face 0)
    const red = async (id, view) => { await page.click(`[data-m3-view="${view}"]:visible`); await page.waitForTimeout(400);
      return page.evaluate(async id => { await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
        const c = document.getElementById(id), t = document.createElement('canvas'); t.width = c.width; t.height = c.height;
        const g = t.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, t.width, t.height).data; let n = 0;
        for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 209) <= 12 && Math.abs(d[i + 1] - 36) <= 12 && Math.abs(d[i + 2] - 47) <= 12) n++;
        return n; }, id); };
    // (1) pick face 5, then open Fixed temperature 1 (z0): z0's faces are lit, face 5 is not picked
    await page.click('#m3-faces li[data-face="5"]'); await page.waitForTimeout(200);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForTimeout(300);
    const one = {lit: await lit('m3-canvas'), picked: await page.evaluate(() => document.querySelector('#m3-faces li.active')?.dataset.face ?? null),
      bottom: await red('m3-canvas', '-z'), top: await red('m3-canvas', '+z')};
    // (2) Mesh view after a node change: z0 lit from the bottom, the earlier pick (face 5) not drawn from the top
    await page.click('#m3-mesh'); await page.waitForFunction(() => /^Ready/.test(document.getElementById('m3-mesh-progress')?.textContent || ''), null, {timeout: 180000});
    await page.click('#m3-faces li[data-face="5"]'); await page.waitForTimeout(200);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForTimeout(200);
    await page.click('[data-m3-pane="mesh"]');
    const two = {bottom: await red('m3-mesh-canvas', '-z'), top: await red('m3-mesh-canvas', '+z')};
    // (3) a selection made by Use for → New selection, opened: its face is lit, and drawn from the top
    await page.click('[data-m3-pane="geometry"]');
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'lid'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:lid"]', {timeout: 30000}); await checked(page);
    await page.click('#tree [data-m3-node="selection:lid"]'); await page.waitForTimeout(300);
    const three = {lit: await lit('m3-canvas'), top: await red('m3-canvas', '+z')};
    const rows = [one.lit === '0' && one.picked === null && one.bottom > 0 && one.top === 0, two.bottom > 0 && two.top === 0, three.lit === '5' && three.top > 0];
    record('Y6b1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, one, two, three});
    await ctx.close();
  }
  if (want('Y6b3')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // card 1's heat source kept: with every face at 300 K and no source the heat rates are all about 0, and the
    // solve's normalized heat balance check refuses that degenerate problem
    const lone = structuredClone(CARD), comp = lone.geometry.components.stack3d;
    comp.features = comp.features.filter(f => f.type === 'layers');
    await openFile(page, 'lone-layers.json', session(lone)); await checked(page);
    const ids = await faceIds(page, lone);
    await pickFace(page, ids['stack.sub.domain.x0']); await page.selectOption('#m3-use', 'fixed');
    const filled = await page.evaluate(() => document.getElementById('m3-use-name')?.value ?? null);
    await page.fill('#m3-use-temp', '300'); await page.click('#m3-use-go');
    const notice = await page.waitForFunction(() => /Fixed temperature 300 K on [^.]+\./.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000})
      .then(() => page.evaluate(() => (document.getElementById('mp-messages')?.textContent || '').match(/Fixed temperature 300 K on [^.]+\./)[0]), () => null);
    await checked(page);
    let ran = false;
    if (notice) { await page.click('#m3-run'); ran = await completed(page, 1).then(() => true, () => false); }
    const messages = ran ? null : await page.evaluate(() => document.getElementById('mp-messages')?.textContent?.slice(-500));
    const ok = filled === 'left' && notice === 'Fixed temperature 300 K on left.' && ran;
    record('Y6b3', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, filled, notice, ran, messages, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('PX2a')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const ids = await faceIds(page, CARD), rows = [];
    await pickFace(page, ids[W4[0]]); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'px2'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:px2"]', {timeout: 30000}); await checked(page);
    await page.click('#tree [data-m3-node="selection:px2"]'); await page.waitForSelector('#m3-sel-add');
    for (let k = 0; k < W4.length; k++) {
      if (k) { await pickFace(page, ids[W4[k]]); await addPicked(page, `Face ${ids[W4[k]]} added to px2.`); }
      const written = JSON.parse(await page.evaluate(() => document.querySelector('.m3-sel-entry').textContent));
      const got = await resolveAll(page, CARD, {made: written, hand: {boundary: {any: W4.slice(0, k + 1)}}});
      const want = W4.slice(0, k + 1).map(n => ids[n]).sort((a, b) => a - b);
      // Y6b-4: the faces lit in the view are the server's entries for the selection
      const lit = await page.evaluate(() => (document.getElementById('m3-canvas')?.dataset.highlight || '').split(',').filter(Boolean).map(Number));
      rows.push({k: k + 1, written, made: got.made, hand: got.hand, lit,
        ok: JSON.stringify(got.made) === JSON.stringify(got.hand) && JSON.stringify(got.made) === JSON.stringify(want) && JSON.stringify(lit) === JSON.stringify(got.made)});
    }
    const passed = rows.filter(r => r.ok).length;
    record('PX2a', passed === 10 && !seen.pageErrors.length, {passed, of: 10, rows, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('PX2b')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const ids = await faceIds(page, CARD), outer = W4.slice(0, 4), rows = [];
    await pickFace(page, ids[outer[0]]); await page.selectOption('#m3-use', 'fixed'); await page.fill('#m3-use-temp', '300'); await page.click('#m3-use-go');
    await page.waitForSelector(`#tree [data-m3-node="heat:fixed:${outer[0]}"]`, {timeout: 30000}); await checked(page);
    let doc = null;
    for (let k = 0; k < outer.length; k++) {
      if (k) { await pickFace(page, ids[outer[k]]); await addPicked(page, `Face ${ids[outer[k]]} added to Fixed temperature 2.`); }
      doc = await docNow(page);
      const pt = doc.physics.heat.prescribed_temperature, comp = doc.geometry.components.stack3d;
      const key = k ? 'fixed_temperature_2' : outer[0], made = k ? comp.selections?.fixed_temperature_2 : {boundary: outer[0]};
      const got = await resolveAll(page, CARD, {made, hand: {boundary: {any: outer.slice(0, k + 1)}}});
      rows.push({k: k + 1, keys: Object.keys(pt), made, got,
        ok: JSON.stringify(Object.keys(pt)) === JSON.stringify(['z0', key]) && pt[key] === '300 K' && !!got.made?.length && JSON.stringify(got.made) === JSON.stringify(got.hand)});
    }
    const rowNote = await note(page, 'heat:fixed:fixed_temperature_2');
    // via.x0 is an inner face: the heat kind's words, the document unchanged
    const inside = structuredClone(doc); inside.geometry.components.stack3d.selections.fixed_temperature_2.boundary.any.push('via.x0');
    const words = (await serverCheck(page, inside)).run.refused;
    await pickFace(page, ids['via.x0']); await page.click('#m3-sel-add');
    await page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), words, {timeout: 30000}).catch(() => {});
    const shown = await page.evaluate(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), words);
    const after = await docNow(page), refusal = {words, shown, unchanged: JSON.stringify(after) === JSON.stringify(doc)};
    const runState = await page.evaluate(() => ({disabled: document.getElementById('m3-run')?.disabled ?? null, why: document.getElementById('m3-study-why')?.textContent ?? null}));
    await page.click('#m3-run'); const done = await completed(page, 1).then(() => true, () => false); await page.waitForTimeout(400);
    const labels = await page.evaluate(() => [...document.querySelectorAll('#m3-values tr th')].map(t => t.textContent));
    const messages = done ? null : await page.evaluate(() => document.getElementById('mp-messages')?.textContent?.slice(-600));
    const passed = rows.filter(r => r.ok).length, ran = done && labels.includes('Heat rate through Fixed temperature 2 (fixed_temperature_2)');
    record('PX2b', passed === 4 && refusal.shown && refusal.unchanged && ran && /4 faces · 300 K/.test(rowNote || '') && !seen.pageErrors.length,
      {passed, of: 4, rows, rowNote, refusal, ran, runState, messages, labels, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('PX2c')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await page.click('[data-model3d-card="via-slab-3d"]'); await checked(page);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForSelector('#m3-sel-add');
    await pickFace(page, 0); await addPicked(page, 'Face 0 added to Fixed temperature 1.');
    await pickFace(page, 3); await addPicked(page, 'Face 3 added to Fixed temperature 1.');
    const doc = await docNow(page), pt = Object.entries(doc.physics.heat.prescribed_temperature);
    const one = await note(page, 'heat:fixed:z0'), two = await note(page, 'heat:fixed:z1');
    const ok = JSON.stringify(pt) === JSON.stringify([['z0', '300 K'], ['x0', '300 K'], ['y1', '300 K'], ['z1', '301 K']])
      && !Object.values(doc.geometry.components)[0].selections && /Fixed temperature 1.*4 faces · 300 K/.test(one || '') && /Fixed temperature 2.*z1 · 301 K/.test(two || '');
    record('PX2c', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, pt, one, two, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('PX2d')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const lone = structuredClone(CARD), comp = lone.geometry.components.stack3d;
    comp.features = comp.features.filter(f => f.type === 'layers'); delete lone.physics.heat.heat_source_density;
    await openFile(page, 'lone-layers.json', session(lone)); await checked(page);
    const route = (await serverCheck(page, lone)).mesh.estimate?.route, ids = await faceIds(page, lone);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForSelector('#m3-sel-add');
    await pickFace(page, ids['stack.sub.domain.x0']); await addPicked(page, `Face ${ids['stack.sub.domain.x0']} added to Fixed temperature 1.`);
    await pickFace(page, ids['stack.oxide.domain.y1']); await addPicked(page, `Face ${ids['stack.oxide.domain.y1']} added to Fixed temperature 1.`);
    const doc = await docNow(page), pt = Object.entries(doc.physics.heat.prescribed_temperature);
    const one = await note(page, 'heat:fixed:z0'), run = (await serverCheck(page, doc)).run;
    const ok = route === 'extrude' && JSON.stringify(pt) === JSON.stringify([['z0', '300 K'], ['left', '300 K'], ['top', '300 K']])
      && /Fixed temperature 1.*7 faces · 300 K/.test(one || '') && run.ok === true;
    record('PX2d', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, route, pt, one, run, pageErrors: seen.pageErrors});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
