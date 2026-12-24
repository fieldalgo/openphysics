// Real-browser checks of extrude features in the 3D builder (slice E1 of the Studio 3D builder).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_extrude_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (thresholds fixed before measuring), for a model with an extrude:
//  W4  X2 (trapezoid), X3 (triangle) and X3b (concave polygon with named edges): each face that a
//      name selects alone is picked (in the view where the click lands on it, else in the faces
//      list), Use for → New selection; the selection the page writes and the name typed by hand
//      resolve (server check) to the picked face: N of N (11, 10 and 12); and X2 with no background
//      material (6 of 6), where a sloped side is picked in the view itself;
//  W5  one model3d session per stem an extrude is party to (R1-R7): Messages shows the engine's
//      words as written and the code under Details, the tree marks features[i] (Mesh 1 where the
//      path names no feature), and Mesh says why it is disabled: 100 %;
//  W11 X4 (two slab layers and a trapezoid extrude), edited in the form: the document digest is
//      equal after Save and Open, for the project and for the session, without a run and with one;
//  W12 X4 at 1440 x 900 and 390 x 844: no console error, no CSP violation, the canvas visible and
//      not empty, no horizontal scroll at 390, the faces list reachable by Tab; the extrude form
//      with a polygon's vertex rows without horizontal scroll at 390; screenshots stored;
//  W13 keyboard only, no pointer event: Geometry 1 → Add feature → Extrude, the profile to
//      Trapezoid, its fields typed, the profile to Polygon, Add vertex and the vertex typed, Undo
//      and Redo, the extrude's top selected from the faces list, Use for → New selection, Mesh 1 →
//      Mesh to the mesh view;
//  also: Add feature → Extrude with each profile from the form (tree row, Form result), Mesh and Run
//      of X4 (mesh view and result drawn), a circle profile from a file shown as not taken.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {createHash} from 'node:crypto';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-extrude-browser';
await mkdir(out, {recursive: true});
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc});

// ---- the model documents ----------------------------------
const extrude = (name, profile, z = [0, 1], material = 'm') => ({name, type: 'extrude', profile: structuredClone(profile), zmin: z[0], zmax: z[1], material});
const RECT = {type: 'rect', x: 2, y: 2, w: 3, h: 2}, TRAPEZOID = {type: 'trapezoid', cx: 5, y: 2, w: 4, w_top: 2, h: 3};
const TRIANGLE = {type: 'polygon', points: [[1, 1], [6, 1], [3, 7]]};
const CONCAVE = {type: 'polygon', points: [[1, 1], [7, 1], [7, 6], [4, 3], [1, 6]], edges: ['south', 'east', 'ne', 'nw', 'west']};
const MATERIALS = {m: {thermal_conductivity: '10 W/(m K)'}, ma: {thermal_conductivity: '1 W/(m K)'}, mb: {thermal_conductivity: '0.01 W/(m K)'},
  mc: {thermal_conductivity: '400 W/(m K)'}, Cu: {thermal_conductivity: '400 W/(m K)'}, Al: {thermal_conductivity: '237 W/(m K)'}, air: {thermal_conductivity: '0.026 W/(m K)'}};
const docOf = (features, {unit = 'mm', domain = [0, 10, 0, 10, 0, 2.5], background = 'air', size = '0.8 mm', name = 'Extrude model'} = {}) => ({
  openphysics: '0.3', name, materials: structuredClone(MATERIALS),
  geometry: {version: 1, components: {c: {dimension: '3d', length_unit: unit,
    domain: Object.fromEntries(['xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax'].map((k, i) => [k, domain[i]])), background: {material: background}, features}}},
  mesh: {element_size: size}});
const SLABS = {name: 'stack', type: 'layers', z0: 0, layers: [{name: 'a', thickness: 1, material: 'ma'}, {name: 'b', thickness: 1.5, material: 'mb'}]};
const x2 = () => docOf([extrude('pad', TRAPEZOID)]), x3 = () => docOf([extrude('pad', TRIANGLE)]), x3b = () => docOf([extrude('pad', CONCAVE)]);
const x4 = () => ({...docOf([structuredClone(SLABS), extrude('pad', TRAPEZOID, [0.5, 2], 'mc')], {background: null, name: 'X4'}),
  physics: {heat: {type: 'thermal.steady3d', prescribed_temperature: {z0: '300 K', z1: '301 K'}}}});
const CYLINDER = {name: 'pin', type: 'cylinder', axis: 'z', cx: 8, cy: 8, r: 1, zmin: 0, zmax: 2.5, material: 'm'};
const FOOT = {name: 'f', type: 'layers', z0: 0, layers: [{name: 'a', thickness: 1, footprint: 'fp'}]};
// integers below 2^53 (a page holds them exactly): 9000 m + 1 pm and 9000 m + 2 pm round to one double
const K = 9000000000000001, XMAX = 9007000000000000, Y = 10 ** 15;
const R = {
  'R1 extruded circle': [() => docOf([extrude('pad', RECT), extrude('e', {type: 'circle', cx: 7, cy: 7, r: 1})]), 'forming', 'feature:1'],
  'R2 footprint layers beside an extrude': [() => { const d = docOf([extrude('pad', RECT), structuredClone(FOOT)]);
    d.geometry.components.fp = {dimension: '2d', length_unit: 'mm', depth: null, domain: {xmin: 0, xmax: 10, ymin: 0, ymax: 10}, background: {material: 'air'},
      features: [{name: 'dot', type: 'circle', cx: 5, cy: 5, r: 1, material: 'm'}]}; return d; }, 'forming', 'feature:1'],
  'R3 polygon extrude beside a cylinder': [() => docOf([extrude('pad', TRIANGLE), structuredClone(CYLINDER)]), 'forming', 'feature:0'],
  'R4 trapezoid extrude beside a sphere': [() => docOf([extrude('pad', TRAPEZOID), {name: 'ball', type: 'sphere', cx: 8, cy: 8, cz: 1.2, r: 0.5, material: 'm'}]), 'forming', 'feature:0'],
  'R5 circle_segments on an extrude side': [() => { const d = x3(); d.mesh.controls = [{select: {boundary: 'pad.e2'}, circle_segments: 8}]; return d; }, 'mesh', 'mesh'],
  'R6 two values round to one double': [() => docOf([extrude('west', {type: 'rect', x: 0, y: 1, w: K, h: Y - 2}, [0, Y], 'Cu'),
    extrude('east', {type: 'rect', x: K + 1, y: 1, w: XMAX - K - 1, h: Y - 2}, [0, Y], 'Al')], {unit: 'pm', domain: [0, XMAX, 0, Y, 0, Y], background: null, size: '1 km'}), 'mesh', 'feature:1'],
  'R7 below the mesher tolerance': [() => docOf([extrude('p1', TRAPEZOID), extrude('p2', {type: 'trapezoid', cx: 5, y: 2, w: 4.000001, w_top: 2, h: 3}, [0, 2])]), 'mesh', 'mesh'],
};

async function open(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], foreign: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
    window.__pointer = 0;
    for (const type of ['pointerdown', 'pointerup', 'mousedown', 'mouseup', 'click', 'wheel', 'touchstart'])
      document.addEventListener(type, e => { if (e.isTrusted && (type !== 'click' || e.detail > 0)) window.__pointer++; }, true);
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const csp = page => page.evaluate(() => window.__csp);
async function canvasState(page, selector, bg = 'fixed') {
  return page.evaluate(([sel, bg]) => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = bg === 'corner' ? [d[0], d[1], d[2]] : [0xfb, 0xfc, 0xfd];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {width: r.width, height: r.height, visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none',
      drawn, pixels: d.length / 4, scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth};
  }, [selector, bg]);
}
async function tabTo(page, test, limit = 200, arg = null) {
  for (let i = 1; i <= limit; i++) { await page.keyboard.press('Tab'); if (await page.evaluate(test, arg)) return i; }
  return null;
}
const serverCheck = (page, doc) => page.evaluate(async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'},
  body: JSON.stringify({doc: d, component: 'c'})})).json(), doc);
async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  // the name dialog when Studio asks for a name; "Download again?" when this tab already saved under that name
  const asked = await page.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
  if (asked) await page.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
  return readFile(await (await done).path(), 'utf8');
}
async function node(page, key) { await page.click(`[data-m3-node="${key}"]`); await page.waitForSelector(`[data-m3-node="${key}"][aria-selected="true"]`); }
const meshed = page => page.waitForFunction(() => /^Meshed /.test(document.getElementById('mp-messages')?.textContent || '')
  && document.getElementById('m3-mesh-canvas'), null, {timeout: 120000});
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const treeNotes = page => page.evaluate(() => Object.fromEntries([...document.querySelectorAll('#tree [data-m3-node]')]
  .map(b => [b.dataset.m3Node, [b.textContent, b.querySelector('.m3-note')?.textContent || '']])));       // [the row's whole text, its note]
const setField = async (page, key, value) => { await page.fill(`[data-m3-field="${key}"]`, String(value));
  await page.dispatchEvent(`[data-m3-field="${key}"]`, 'change'); await checked(page); };
const documentOf = async page => JSON.parse(await download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-export'); await page.click('#menu-export-session'); })).document;

const browser = await chromium.launch();
try {
  // ---- W12: X4 at two sizes; the polygon form at 390 -------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `${viewport.width}x${viewport.height}`;
    const {page, seen} = await open(browser, viewport);
    await openFile(page, 'x4.json', session(x4())); await checked(page);
    const state = await canvasState(page, '#m3-canvas');
    await page.screenshot({path: join(out, `w12-x4-${tag}.png`), fullPage: true});
    await page.evaluate(() => { document.activeElement?.blur(); window.scrollTo(0, 0); });
    const tabs = await tabTo(page, () => !!document.activeElement?.closest('#m3-faces'));
    // the extrude's form, and a polygon's vertex rows
    await node(page, 'feature:1');
    const form = await page.evaluate(() => ({labels: [...document.querySelectorAll('.m3-field > span:first-child')].map(s => s.textContent),
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth}));
    await page.selectOption('[data-m3-profile]', 'polygon'); await checked(page);
    await page.click('[data-m3-vertex]'); await checked(page);
    const polygon = await page.evaluate(() => ({labels: [...document.querySelectorAll('.m3-field > span:first-child')].map(s => s.textContent),
      buttons: [...document.querySelectorAll('[data-m3-unvertex],[data-m3-vertex]')].map(b => b.textContent),
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth}));
    await page.screenshot({path: join(out, `w12-polygon-form-${tag}.png`), fullPage: true});
    const c = await csp(page);
    const ok = !seen.console.length && !seen.pageErrors.length && !c.length && !seen.foreign.length && state.visible && state.drawn > 0.02 * state.pixels && tabs !== null
      && JSON.stringify(form.labels) === JSON.stringify(['name', 'profile', 'profile cx', 'profile y', 'profile w', 'profile w_top (optional)', 'profile h', 'zmin', 'zmax', 'material', 'Element size (optional)'])
      && polygon.labels.filter(l => /^vertex \d [xy]$/.test(l)).length === 10 && polygon.buttons.at(-1) === 'Add vertex'
      && (viewport.width !== 390 || (state.scrollWidth <= state.innerWidth && form.scrollWidth <= form.innerWidth && polygon.scrollWidth <= polygon.innerWidth));
    record(`W12 ${tag}`, ok, {canvas: state, tabsToFacesList: tabs, form, polygon, console: seen.console, pageErrors: seen.pageErrors, csp: c, foreign: seen.foreign});
    await page.close();
  }

  // ---- Add feature → Extrude, each profile from the form ----------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'empty.json', session(docOf([structuredClone(SLABS)], {background: null}))); await checked(page);
    await node(page, 'geometry');
    const offered = await page.evaluate(() => [...document.querySelectorAll('.m3-add button')].map(b => [b.textContent, b.disabled]));
    await page.click('[data-m3-add="extrude"]'); await checked(page);
    const steps = {offered};
    const row = async () => (await treeNotes(page))['feature:1'];
    steps.rect = [await row(), (await treeNotes(page)).form[1]];
    await page.selectOption('[data-m3-profile]', 'trapezoid'); await checked(page);
    steps.trapezoid = [await row(), (await treeNotes(page)).form[1]];
    await setField(page, 'features[1].profile.w_top', 1);
    steps.trapezoidEdited = await row();
    await page.selectOption('[data-m3-profile]', 'polygon'); await checked(page);
    await page.click('[data-m3-unvertex="3"]'); await checked(page);
    steps.polygon = [await row(), (await treeNotes(page)).form[1]];
    // a field that cannot be stored stays a highlighted draft with its reason
    // (the triangle (2.5, 2.5) (7.5, 2.5) (7.5, 7.5): its third vertex typed onto the second)
    await page.fill('[data-m3-field="features[1].profile.points[2][1]"]', '2.5'); await page.dispatchEvent('[data-m3-field="features[1].profile.points[2][1]"]', 'change');
    await page.waitForSelector('[data-m3-restore]');
    steps.draft = await page.evaluate(() => [...document.querySelectorAll('.m3-field input.invalid')].map(i => i.closest('.m3-field').querySelector('.m3-si').textContent));
    await page.click('[data-m3-restore]'); await checked(page);
    // Undo back to the rectangle, Redo forward
    for (let k = 0; k < 4; k++) { await page.click('#undo-edit'); await checked(page); }
    steps.undone = await row();
    await page.click('#redo-edit'); await checked(page);
    steps.redone = await row();
    const answer = await serverCheck(page, await documentOf(page));
    steps.server = `${answer.regions.length} regions · ${answer.display.faces.length} faces`;
    await page.screenshot({path: join(out, 'add-extrude.png'), fullPage: true});
    const ok = JSON.stringify(offered) === JSON.stringify([['Box', false], ['Layers', false], ['Extrude', false], ['Cylinder', false], ['Sphere', false]])
      && steps.rect[0][0].includes('2 Extrude extrude') && steps.rect[0][1] === 'rectangle 5 × 5 · z 0.625–1.875 mm' && /^3 regions · \d+ faces$/.test(steps.rect[1])
      && steps.trapezoid[0][1] === 'trapezoid 5 / 2.5 × 5 · z 0.625–1.875 mm' && steps.trapezoidEdited[1] === 'trapezoid 5 / 1 × 5 · z 0.625–1.875 mm'
      && steps.polygon[0][1] === 'polygon, 3 vertices · z 0.625–1.875 mm' && steps.draft.length === 1 && /cross or touch|same point/.test(steps.draft[0])
      && steps.undone[1] === 'rectangle 5 × 5 · z 0.625–1.875 mm' && steps.redone[1] === 'trapezoid 5 / 2.5 × 5 · z 0.625–1.875 mm' && steps.server === (await treeNotes(page)).form[1]
      && !seen.console.length && !seen.pageErrors.length;
    record('Add feature → Extrude', ok, {steps, console: seen.console, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- W4: pick → Use for → New selection, every face with a name of its own --------------------
    // (in a background with a material the extrude is inside the drawn block, so its faces come from the
  // list; "X2 in a void" has no background material, so its sloped side is picked in the view itself)
  const x2void = () => docOf([extrude('pad', TRAPEZOID)], {background: null});
  for (const [label, make, count] of [['X2 trapezoid', x2, 11], ['X3 polygon', x3, 10], ['X3b concave polygon', x3b, 12], ['X2 in a void', x2void, 6]]) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'w4.json', session(make())); await checked(page);
    const answer = await serverCheck(page, make());
    const faces = answer.display.faces.filter(f => f.alone.length);
    const rows = [];
    for (const [i, face] of faces.entries()) {
      await checked(page);
      // the face's centroid on the canvas, by the camera contract (model3d-model.mjs); the list when the click lands elsewhere
      const point = await page.evaluate(async ({id, view}) => {
        const M = await import('/model3d-assets/model3d-model.mjs');
        const c = document.getElementById('m3-canvas'); c.scrollIntoView({block: 'center'}); const r = c.getBoundingClientRect();
        const pos = M.decode(view.positions, Float32Array), idx = M.decode(view.indices, Uint32Array), f = view.faces[id];
        // the centroid of the face's largest triangle (inside the face also when it is concave)
        let best = null;
        for (let t = f.first_triangle; t < f.first_triangle + f.triangle_count; t++) {
          const p = [0, 1, 2].map(k => [0, 1, 2].map(a => pos[3 * idx[3 * t + k] + a]));
          const u = p[1].map((x, a) => x - p[0][a]), v = p[2].map((x, a) => x - p[0][a]);
          const area = Math.hypot(u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]);
          if (!best || area > best.area) best = {area, s: [0, 1, 2].map(a => (p[0][a] + p[1][a] + p[2][a]) / 3)};
        }
        const fr = M.frameOf(M.viewCamera(view, 'iso'), r.width, r.height);
        return {x: r.x + (M.dot(best.s, fr.x) / fr.halfWidth + 1) * r.width / 2, y: r.y + (1 - M.dot(best.s, fr.y) / fr.halfHeight) * r.height / 2};
      }, {id: face.id, view: answer.display});
      await page.keyboard.press('Escape');
      await page.mouse.click(point.x, point.y);
      let how = 'view', picked = await page.evaluate(() => document.getElementById('m3-names').dataset.face);
      if (Number(picked) !== face.id || picked === '') { await page.click(`#m3-faces li[data-face="${face.id}"]`); how = 'faces list'; picked = await page.evaluate(() => document.getElementById('m3-names').dataset.face); }
      await page.fill('#m3-use-name', `w4_${i}`);
      await page.click('#m3-use-go');
      await page.waitForSelector(`[data-m3-selection="w4_${i}"]`, {timeout: 15000});
      await checked(page);
      const written = JSON.parse(await page.evaluate(k => document.querySelector(`[data-m3-selection="${k}"] .m3-sel-entry`).textContent, `w4_${i}`));
      rows.push({id: face.id, names: face.names, alone: face.alone, sloped: face.axis === null, how, picked: Number(picked), written});
    }
    const doc = make(), sel = doc.geometry.components.c.selections = {};
    rows.forEach((r, i) => { sel[`made_${i}`] = r.written; r.alone.forEach((n, j) => { sel[`hand_${i}_${j}`] = {boundary: n}; }); });
    const resolved = await serverCheck(page, doc);
    const entries = Object.fromEntries(resolved.selections.map(s => [s.name, s.entries]));
    let matched = 0;
    rows.forEach((r, i) => { r.made = entries[`made_${i}`]; r.hand = r.alone.map((_, j) => entries[`hand_${i}_${j}`]);
      r.ok = r.picked === r.id && JSON.stringify(r.made) === JSON.stringify([r.id]) && r.hand.every(h => JSON.stringify(h) === JSON.stringify([r.id])); matched += r.ok; });
    await page.screenshot({path: join(out, `w4-${label.replace(/[^a-z0-9]+/gi, '-')}.png`)});
    const slopedInView = rows.filter(r => r.sloped && r.how === 'view').length;
    record(`W4 ${label}`, matched === count && rows.length === count && (make !== x2void || slopedInView >= 1) && !seen.pageErrors.length,
      {matched, of: rows.length, expected: count, slopedInView, inView: rows.filter(r => r.how === 'view').length, sloped: rows.filter(r => r.sloped).length, rows, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- W5: one session per stem -----------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    const rows = [];
    for (const [label, [make, where, mark]] of Object.entries(R)) {
      const doc = make(), answer = await serverCheck(page, doc);
      const old = await page.$('[data-m3-refusal]');
      await openFile(page, 'stem.json', session(doc));
      if (old) await page.waitForFunction(e => !e.isConnected, old);
      const forming = where === 'forming', expected = forming ? answer : answer.mesh;
      const selector = forming ? '[data-m3-refusal]:not([data-m3-mesh-refusal]):not([data-m3-run-refusal])' : '[data-m3-mesh-refusal]';
      await page.waitForFunction(([selector, reason]) => document.querySelector(selector)?.textContent.includes(reason), [selector, expected.refused]);
      if (!forming) await page.waitForFunction(() => document.getElementById('mp-messages').dataset.m3State === 'checked');
      const shown = await page.evaluate(sel => ({text: document.querySelector(`${sel} p`).textContent, details: document.querySelector(`${sel} details`)?.textContent || '',
        marked: [...document.querySelectorAll('[data-m3-node].has-problem')].map(b => b.dataset.m3Node),
        block: document.getElementById('m3-block')?.textContent || '', meshDisabled: document.getElementById('m3-mesh')?.disabled === true,
        runWhy: document.getElementById('m3-run-why')?.textContent || '', runDisabled: document.getElementById('m3-run')?.disabled === true,
        stale: !!document.querySelector('.m3-stage.stale')}), selector);
      const ok = expected?.ok === false && (forming ? answer.ok === false : answer.ok === true) && shown.text === expected.refused
        && shown.details.includes(expected.code) && shown.details.includes(expected.path)
        && JSON.stringify(shown.marked) === JSON.stringify([mark])
        && (mark === 'mesh' ? expected.feature_index === null : `feature:${expected.feature_index}` === mark)
        && shown.block === (forming ? 'Fix 1 problem in Messages to mesh' : expected.refused) && (forming || shown.meshDisabled) && shown.runDisabled
        && (forming ? true : !shown.stale);
      rows.push({label, where, mark, code: expected?.code, path: expected?.path, expected: expected?.refused, shown, ok});
      await page.screenshot({path: join(out, `w5-${label.slice(0, 2)}.png`), fullPage: true});
    }
    // a circle profile from a file: the form shows it read-only as not taken; choosing a profile forms the shape
    await openFile(page, 'stem.json', session(R['R1 extruded circle'][0]())); await page.waitForSelector('[data-m3-refusal]');
    await node(page, 'feature:1');
    const circle = await page.evaluate(() => ({chooser: document.querySelector('[data-m3-profile]').selectedOptions[0].textContent,
      note: document.querySelector('[data-m3-profile]').closest('.m3-field').querySelector('.m3-si').textContent,
      readonly: [...document.querySelectorAll('.m3-field input[readonly]')].map(i => [i.closest('.m3-field').querySelector('span').textContent, i.value])}));
    await page.selectOption('[data-m3-profile]', 'rect'); await checked(page);
    circle.after = (await treeNotes(page))['feature:1'][1];
    circle.ok = circle.chooser === 'circle (not taken)' && /^A circle profile is not taken/.test(circle.note)
      && JSON.stringify(circle.readonly) === JSON.stringify([['profile cx', '7'], ['profile cy', '7'], ['profile r', '1']]) && circle.after === 'rectangle 2 × 2 · z 0–1 mm';
    const passed = rows.filter(r => r.ok).length;
    record('W5', passed === rows.length && circle.ok && !seen.pageErrors.length, {passed, of: rows.length, rows, circle, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- W11, Mesh and Run: X4 edited, saved and opened; with a run --------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'x4.json', session(x4())); await checked(page);
    await node(page, 'feature:1');
    await setField(page, 'features[1].profile.w_top', 1.5);          // an edit in the extrude's form
    const save = () => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
    const exportSession = () => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-export'); await page.click('#menu-export-session'); });
    const entry = t => JSON.parse(t).models.find(m => m.kind === 'model3d');
    const digests = {};
    const roundTrip = async tag => {
      const first = await save();
      await openFile(page, 'project.json', first); await checked(page);
      const second = await save();
      const a = entry(first), b = entry(second);
      const s1 = await exportSession();
      await openFile(page, 'model3d-session.json', s1); await checked(page);
      const s2 = await exportSession();
      digests[tag] = {project: [a.digest, b.digest], document: [sha(JSON.stringify(a.session.document)), sha(JSON.stringify(b.session.document)), sha(JSON.stringify(JSON.parse(s1).document)), sha(JSON.stringify(JSON.parse(s2).document))],
        runs: [a.session.runs?.length ?? 0, b.session.runs?.length ?? 0, JSON.parse(s1).runs?.length ?? 0, JSON.parse(s2).runs?.length ?? 0], sessionSame: s1 === s2,
        wTop: a.session.document.geometry.components.c.features[1].profile.w_top};
      await writeFile(join(out, `w11-${tag}-project.json`), first); await writeFile(join(out, `w11-${tag}-session.json`), s1);
      return a.digest === b.digest && new Set(digests[tag].document).size === 1 && s1 === s2 && digests[tag].wTop === 1.5;
    };
    const noRun = await roundTrip('no-run') && digests['no-run'].runs.every(n => n === 0);
    // Mesh, then Run
    await node(page, 'mesh'); await page.click('#m3-mesh'); await meshed(page); await page.waitForTimeout(300);
    const meshState = await canvasState(page, '#m3-mesh-canvas', 'corner');
    await page.screenshot({path: join(out, 'x4-mesh.png'), fullPage: true});
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(300);
    const resultState = await canvasState(page, '#m3-result-canvas', 'corner');
    await page.screenshot({path: join(out, 'x4-result.png'), fullPage: true});
    const withRun = await roundTrip('run') && digests.run.runs.every(n => n === 1);
    const sameDocument = digests['no-run'].document[0] === digests.run.document[0];
    const ok = noRun && withRun && sameDocument && meshState.visible && meshState.drawn > 0.02 * meshState.pixels && resultState.visible && resultState.drawn > 0.02 * resultState.pixels
      && !seen.console.length && !seen.pageErrors.length;
    record('W11, Mesh and Run', ok, {noRun, withRun, sameDocument, digests, meshCanvas: meshState, resultCanvas: resultState, console: seen.console, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- W13: keyboard only -----------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    const steps = {};
    // the model comes from a file (the file input is not a pointer event of the page)
    await openFile(page, 'slabs.json', session({...docOf([structuredClone(SLABS)], {background: null}), physics: x4().physics})); await checked(page);
    await page.evaluate(() => { document.activeElement?.blur(); window.scrollTo(0, 0); });
    const toTree = key => tabTo(page, k => document.activeElement?.dataset?.m3Node === k || (!!document.activeElement?.closest('#tree [role=tree]') && document.activeElement.getAttribute('role') === 'treeitem'), 240, key);
    const walkTo = async key => {       // in the tree the arrow keys move between nodes
      await page.keyboard.press('Home');
      for (let k = 0; k < 40 && await page.evaluate(() => document.activeElement?.dataset?.m3Node) !== key; k++) await page.keyboard.press('ArrowDown');
      const at = await page.evaluate(() => document.activeElement?.dataset?.m3Node) === key;
      await page.keyboard.press('Enter'); return at;
    };
    steps.treeFocused = await toTree('geometry') !== null;
    steps.geometry = await walkTo('geometry');
    steps.addFocused = await tabTo(page, () => document.activeElement?.dataset?.m3Add === 'extrude', 80) !== null;
    await page.keyboard.press('Enter'); await checked(page);
    steps.added = !!(await treeNotes(page))['feature:1']?.[0].includes('2 Extrude extrude');
    const type = async (key, value) => {
      const here = k => document.activeElement?.dataset?.m3Field === k;      // Tab out of the field before it may have come here
      const at = await page.evaluate(here, key) || await tabTo(page, here, 80, key) !== null;
      await page.keyboard.press('Control+A'); await page.keyboard.type(String(value)); await page.keyboard.press('Tab'); await checked(page); return at;
    };
    const choose = async value => {
      const at = await tabTo(page, () => document.activeElement?.matches?.('[data-m3-profile]'), 80) !== null;
      // a select takes the first letter of an option
      await page.keyboard.type(value[0]); await page.waitForFunction(v => document.querySelector('[data-m3-profile]')?.value === v, value === 'Trapezoid' ? 'trapezoid' : 'polygon', {timeout: 10000}).catch(() => {});
      await checked(page); return at && await page.evaluate(() => document.querySelector('[data-m3-profile]').value);
    };
    steps.trapezoid = await choose('Trapezoid');
    await page.keyboard.press('Shift+Tab');
    steps.typed = [await type('features[1].profile.cx', 5), await type('features[1].profile.y', 2), await type('features[1].profile.w', 4),
      await type('features[1].profile.w_top', 2), await type('features[1].profile.h', 3), await type('features[1].zmin', 0.5), await type('features[1].zmax', 2)];
    steps.trapezoidRow = (await treeNotes(page))['feature:1'][1];
    await page.evaluate(() => { document.activeElement?.blur(); });
    steps.treeAgain = await toTree('feature:1') !== null; steps.featureNode = await walkTo('feature:1');
    steps.polygon = await choose('Polygon');
    steps.vertexFocused = await tabTo(page, () => document.activeElement?.matches?.('[data-m3-vertex]'), 80) !== null;
    await page.keyboard.press('Enter'); await checked(page);
    await page.evaluate(() => { document.activeElement?.blur(); });
    steps.treeThird = await toTree('feature:1') !== null; await walkTo('feature:1');
    steps.vertexTyped = [await type('features[1].profile.points[4][0]', 2), await type('features[1].profile.points[4][1]', 4)];       // the new vertex is the edge's middle (3, 3.5)
    steps.polygonRow = (await treeNotes(page))['feature:1'][1];
    // Undo and Redo by their shortcut, outside a text field
    await page.evaluate(() => { document.activeElement?.blur(); });
    await page.keyboard.press('Control+z'); await checked(page);
    steps.undone = await page.evaluate(() => document.querySelector('[data-m3-field="features[1].profile.points[4][1]"]')?.value);
    await page.keyboard.press('Control+Shift+z'); await checked(page);
    steps.redone = await page.evaluate(() => document.querySelector('[data-m3-field="features[1].profile.points[4][1]"]')?.value);
    // the extrude's top from the faces list, Use for → New selection
    steps.topFocused = await tabTo(page, () => !!document.activeElement?.closest('#m3-faces') && document.activeElement.getAttribute('aria-label').split(': ')[1].split(', ').includes('extrude.top'), 300) !== null;
    await page.keyboard.press('Enter');
    steps.topSelected = (await page.evaluate(() => [...document.querySelectorAll('#m3-names code')].map(e => e.textContent))).includes('extrude.top');
    steps.applyFocused = await tabTo(page, () => document.activeElement?.id === 'm3-use-go', 300) !== null;
    await page.keyboard.press('Enter');
    await page.waitForSelector('[data-m3-selection]', {timeout: 15000});
    steps.selection = await page.evaluate(() => document.querySelector('[data-m3-selection] .m3-sel-entry').textContent);
    // Mesh 1 → Mesh, to the mesh view
    await checked(page); await page.evaluate(() => { document.activeElement?.blur(); });
    steps.treeFourth = await toTree('mesh') !== null; steps.meshNode = await walkTo('mesh');
    steps.meshFocused = await tabTo(page, () => document.activeElement?.id === 'm3-mesh', 120) !== null;
    await page.keyboard.press('Enter');
    await meshed(page);
    steps.meshCanvasFocused = await tabTo(page, () => document.activeElement?.id === 'm3-mesh-canvas', 120) !== null;
    steps.pointerEvents = await page.evaluate(() => window.__pointer);
    await page.screenshot({path: join(out, 'w13-keyboard.png'), fullPage: true});
    const ok = steps.treeFocused && steps.geometry && steps.addFocused && steps.added && steps.trapezoid === 'trapezoid' && steps.typed.every(Boolean)
      && steps.trapezoidRow === 'trapezoid 4 / 2 × 3 · z 0.5–2 mm' && steps.treeAgain && steps.featureNode && steps.polygon === 'polygon' && steps.vertexFocused
      && steps.treeThird && steps.vertexTyped.every(Boolean) && steps.polygonRow === 'polygon, 5 vertices · z 0.5–2 mm' && steps.undone === '3.5' && steps.redone === '4'
      && steps.topFocused && steps.topSelected && steps.applyFocused && steps.selection === '{"boundary":"extrude.top"}' && steps.treeFourth && steps.meshNode
      && steps.meshFocused && steps.meshCanvasFocused && steps.pointerEvents === 0 && !seen.console.length && !seen.pageErrors.length;
    record('W13', ok, {steps, console: seen.console, pageErrors: seen.pageErrors});
    await page.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
process.exit(failed ? 1 : 0);
