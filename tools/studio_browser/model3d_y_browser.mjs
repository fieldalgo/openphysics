// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Y1–Y7 (agent round 3D-4) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_y_browser.mjs http://127.0.0.1:8765 out-dir [Y7,Y5,...]
// Pre-registered checks (thresholds fixed before measuring, accepted by the coordinator):
//  Y7  card 1: getByRole('treeitem', {name, exact: true}) resolves to exactly one element and a click
//      selects it, and getByText(name, {exact: true}) in #tree resolves, for Parameters, Geometry 1,
//      Mesh 1, Heat transfer (3D), Fixed temperature 1: 5/5.
//  Y5  the line under the surface bar names the whole model's Tmax only when it differs from the surface
//      maximum (6 significant digits), and the bar's right end reads "<max> K (surface)": card 1 as
//      shipped (equal: "Colours span the surface, 300–1127.33 K.") and t_ox 5 µm with P05's path (face 5
//      at 330 K; different: "…; the whole model reaches … K (Tmax).") both equal the text built from /record: 2/2.
//  Y1  P04's path: card 1, Run, File › Save (a download), t_ox 5 µm (changed since); card 2 → Open model →
//      Save and replace (Download again): the header (#project) starts "Copper via through a slab (3D heat) · not saved to a
//      file · " and names no .json; Undo: the header names the saved file and "downloaded", not "changed
//      since"; t_ox 6 µm, the header H; card 2 → Replace without saving: the same new header; Undo: the
//      header equals H: 3/3.
//  Y2a card 1 at 2 µm: with M the refusal's under-a-minute size and W = meshTimeText(its seconds), Messages
//      reads "M µm: under a minute (estimated W).", after "Use M µm" Mesh 1's estimate line ends with W,
//      and while meshing the header's step reads "Meshing (expected W)": 3/3.
//  Y2b card 1 meshed (Ready), then 2 µm: the header's mesh line reads "Mesh is not available: see
//      Messages." with no step list: 1/1.
//  Y2c #m3-mesh and #m3-run keep their boxes in page coordinates (within 1 px) from the refusal to after "Use M µm" and the
//      check, at 1440 × 900 and 390 × 844: 2/2.
//  Y3  card 2, cx 0.8 (across x = 1 m): once the server has confirmed them, the refusal reads "… Keep cx <
//      0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or
//      r < 0.2 m: r = 0.1 m leaves …; r = 0.19 m forms." with exactly the buttons Use cx = 0.6 m, Use cx =
//      0.69 m, Use r = 0.1 m, Use r = 0.19 m; Use cx = 0.6 m sets the field to 0.6, the refusal clears and
//      Mesh is enabled; each offered value POSTed to /check is ok with a mesh estimate: 3/3.
//  Y4  card 1, face 5 at 330 K (P05), Run, Section z = 505: the surface bar's and the cut bar's ramps are both
//      temperatureColor at 0, .25, .5, .75 and 1 of their own ranges (one map); the line under the cut
//      legend equals cutSpanText of the server's /cut answer ("Cut z = 505 µm spans … K; the colours stretch
//      that range, so mesh-scale steps show."; since Q7 "Colours use this cut's range, … K (… K)."): 2/2. V8 (the cut's ends and saturation) is run as is.
//  Y6  card 1: (a) after picking face 5 in the Faces list, with the page at the top, the Use for row sits
//      under the face's name, above the Faces list, and ends within the first screen at 1440 × 900: 1/1;
//      (b) on Heat transfer (3D), "Use picked face" is disabled with "Pick a face in the view first." before
//      a pick, and after picking face 5 fills "z1" (Y6b-2) with "Filled from the picked face 5:
//      z1."; 330 K and Add put "z1 · 330 K" in the tree: 2/2.
//  Y8  card 1 with Run 1 (no file holds it): File › Open of another project file (card 2's) asks first, naming
//      "Via in a layer stack (3D heat) (1 run)", and Cancel keeps the model, its run and the header; the same
//      for File › Open of a model3d session file (card 2); after File › Save that Open asks nothing and opens
//      card 2: 3/3.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-y-browser';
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
  const asked = await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false);
  if (asked) await page.click('#save-name-download');
  return readFile(await (await done).path(), 'utf8');
}
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc});
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const CARD2X = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const browser = await chromium.launch();
try {
  if (want('Y7')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const names = ['Parameters', 'Geometry 1', 'Mesh 1', 'Heat transfer (3D)', 'Fixed temperature 1'];
    const found = [];
    for (const name of names) {
      const item = page.getByRole('treeitem', {name, exact: true}), text = page.locator('#tree').getByText(name, {exact: true});
      const n = await item.count(), t = await text.count();
      let selected = false;
      if (n === 1) { await item.click({timeout: 5000}); await page.waitForTimeout(200); selected = await item.getAttribute('aria-selected') === 'true'; }
      found.push({name, n, t, selected});
    }
    const rows = found.map(f => f.n === 1 && f.t >= 1 && f.selected);
    record('Y7', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 5, found});
    await ctx.close();
  }
  if (want('Y5')) {
    const six = x => String(Number(x.toPrecision(6)));
    // Q8: where the hottest point is, from the regions around its node (/extremes), when it is not on the surface
    const expect = (rec, ext) => { const lo = six(rec.surface.temperature_min.value), hi = six(rec.surface.temperature_max.value), t = six(rec.values.temperature_max.value);
      const around = ext.temperature_max?.regions || [], where = around.length > 1 ? `at the ${around.join(' / ')} interface` : `inside ${rec.values.temperature_max.region}`;
      return `Colours span the surface, ${lo}–${hi} K.` + (t === hi ? '' : ` Hottest point ${t} K is ${where}, not on the outer surface.`); };
    const one = async p05 => {
      const {page, seen, ctx} = await open(browser);
      await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
      await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
      let runId = null;
      page.on('response', async r => { if (r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST') { try { runId = (await r.json()).run; } catch {} } });
      if (p05) {
        // t_ox 5 µm, then P05's face 5 at 330 K: the maximum is inside (P04's 362.244 / 362.299 K)
        await page.click('#tree [data-m3-node="parameters"]'); await page.fill('[data-m3-param="t_ox"]', '5 um'); await page.press('[data-m3-param="t_ox"]', 'Enter');
        await page.waitForTimeout(200); await checked(page);
        await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
        await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
        await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
      }
      await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(500);
      const shown = await page.evaluate(() => ({line: document.getElementById('m3-surface-span')?.textContent ?? null,
        end: [...document.querySelectorAll('.m3-colourbar:not(.m3-cut-bar) > span')].at(-1)?.textContent ?? null}));
      const rec = await page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/record?maps=kept`)).json(), runId);
      const ext = await page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/extremes`)).json(), runId);
      await ctx.close();
      return {shown, want: expect(rec, ext), equal: six(rec.values.temperature_max.value) === six(rec.surface.temperature_max.value),
        endWant: `${six(rec.surface.temperature_max.value)} K (surface)`, errors: seen.pageErrors.length};
    };
    const a = await one(false), b = await one(true);
    const rows = [a.equal && a.shown.line === a.want && a.shown.end === a.endWant && !a.errors,
      !b.equal && b.shown.line === b.want && b.shown.end === b.endWant && !b.errors];
    record('Y5', rows.every(Boolean), {passed: rows.filter(Boolean).length, of: 2, a, b});
  }
  if (want('Y1')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(300);
    const header = () => page.evaluate(() => document.getElementById('project')?.textContent || '');
    const file = await save(page); await page.waitForTimeout(300);
    const savedHeader = await header();
    const tox = async v => { await page.click('[data-page="Model"]').catch(() => {}); await page.click('#tree [data-m3-node="parameters"]');
      await page.fill('[data-m3-param="t_ox"]', v); await page.press('[data-m3-param="t_ox"]', 'Enter'); await page.waitForTimeout(200); await checked(page); };
    await tox('5 um');
    const changedHeader = await header();
    const ask = async () => { await page.click('[data-page="Applications"]'); await page.click('[data-model3d-card="via-slab-3d"]'); await page.waitForSelector('#m3-replace-dialog[open]'); };
    const card2 = () => page.waitForFunction(() => document.querySelector('.m3-head h2')?.textContent === 'Copper via through a slab (3D heat)', null, {timeout: 30000});
    const card1 = () => page.waitForFunction(() => document.querySelector('.m3-head h2')?.textContent === 'Via in a layer stack (3D heat)', null, {timeout: 30000});
    const NEW = 'Copper via through a slab (3D heat) · not saved to a file · ';
    // Save and replace
    await ask();
    // the file was a download: Save asks "Download again?" first (this browser cannot replace it)
    await download(page, async () => { await page.click('#m3-replace-dialog [data-act="save"]');
      await page.getByRole('button', {name: 'Download again', exact: true}).click(); });
    await card2(); await checked(page); await page.waitForTimeout(300);
    const afterSaveReplace = await header();
    await page.click('#file-status button[data-m3-undo-replace]'); await card1(); await checked(page); await page.waitForTimeout(300);
    const afterUndo1 = await header();
    // Replace without saving
    await tox('6 um');
    const before = await header();
    await ask(); await page.click('#m3-replace-dialog [data-act="replace"]'); await card2(); await checked(page); await page.waitForTimeout(300);
    const afterReplace = await header();
    await page.click('#file-status button[data-m3-undo-replace]'); await card1(); await checked(page); await page.waitForTimeout(300);
    const afterUndo2 = await header();
    const savedName = (savedHeader.split(' · ')[1] || '');
    const rows = [
      afterSaveReplace.startsWith(NEW) && !/\.json/.test(afterSaveReplace),
      savedName.endsWith('.json') && afterUndo1.includes(savedName) && /· downloaded /.test(afterUndo1) && !/changed since/.test(afterUndo1),
      afterReplace.startsWith(NEW) && !/\.json/.test(afterReplace) && /changed since/.test(before) && afterUndo2 === before,
    ];
    record('Y1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3,
      savedHeader, changedHeader, afterSaveReplace, afterUndo1, before, afterReplace, afterUndo2, fileBytes: file.length});
    await ctx.close();
  }
  if (want('Y2')) {
    const M3 = page => page.evaluate(() => import('/workspace-assets/workspace-model3d.mjs').then(() => true));
    const boxes = page => page.evaluate(() => ['m3-mesh', 'm3-run'].map(id => { const r = document.getElementById(id)?.getBoundingClientRect(); return r ? [r.x + scrollX, r.y + scrollY, r.width, r.height].map(v => Math.round(v * 10) / 10) : null; }));
    const same = (a, b) => a.every((r, i) => r && b[i] && r.every((v, k) => Math.abs(v - b[i][k]) <= 1));
    // (a) one formatter: Messages, Mesh 1 after "Use M µm", the header while meshing; (c) at 1440 × 900
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page); await M3(page);
    await page.click('[data-m3-node="mesh"]'); await setField(page, 'mesh.element_size', '2');
    await page.waitForSelector('[data-m3-mesh-refusal]');
    const doc = structuredClone(CARD); doc.mesh.element_size = '2 um';
    const mesh = (await serverCheck(page, doc)).mesh, M = mesh.suggested_minute;
    const want = await page.evaluate(async s => (await import('/workspace-assets/workspace-model3d.mjs')).meshTimeText(s), mesh.minute_seconds);
    const messages = await page.evaluate(() => document.querySelector('[data-m3-mesh-refusal] > p')?.textContent || '');
    const before1440 = await boxes(page);
    await page.click(`[data-m3-use-size="${M}"]`); await checked(page); await page.waitForTimeout(300);
    const after1440 = await boxes(page);
    await page.click('[data-m3-node="mesh"]');
    const estimate = await page.evaluate(() => document.getElementById('m3-estimate')?.textContent || '');
    await page.click('#m3-mesh');
    await page.waitForFunction(() => [...document.querySelectorAll('#m3-mesh-steps li')].some(l => /^Meshing \(expected /.test(l.textContent)), null, {timeout: 30000});
    const meshing = await page.evaluate(() => [...document.querySelectorAll('#m3-mesh-steps li')].map(l => l.textContent).find(t => /^Meshing/.test(t)) || '');
    await page.waitForFunction(() => /^Ready/.test(document.getElementById('m3-mesh-progress')?.textContent || ''), null, {timeout: 180000});
    // (b) after a refusal the header shows no stale "Ready (…)" / "Meshing (…)"
    await page.click('[data-m3-node="mesh"]'); await setField(page, 'mesh.element_size', '2'); await page.waitForSelector('[data-m3-mesh-refusal]'); await page.waitForTimeout(300);
    const header = await page.evaluate(() => ({progress: document.getElementById('m3-mesh-progress')?.textContent ?? null, steps: document.querySelectorAll('#m3-mesh-steps li').length}));
    await ctx.close();
    // (c) at 390 × 844
    const p2 = await open(browser, {width: 390, height: 844});
    await p2.page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await p2.page.click('[data-model3d-card="layer-stack-3d"]'); await checked(p2.page);
    await p2.page.click('[data-m3-node="mesh"]'); await setField(p2.page, 'mesh.element_size', '2'); await p2.page.waitForSelector('[data-m3-mesh-refusal]');
    const before390 = await boxes(p2.page);
    await p2.page.click(`[data-m3-use-size="${M}"]`); await checked(p2.page); await p2.page.waitForTimeout(300);
    const after390 = await boxes(p2.page);
    await p2.ctx.close();
    const rowsA = [messages.includes(`${M} µm: under a minute (estimated ${want}).`), estimate.endsWith(want), meshing === `Meshing (expected ${want})`];
    record('Y2a', rowsA.every(Boolean) && !seen.pageErrors.length, {passed: rowsA.filter(Boolean).length, of: 3, want, messages, estimate, meshing, M, seconds: mesh.minute_seconds});
    const rowsB = [header.progress === 'Mesh is not available: see Messages.' && header.steps === 0];
    record('Y2b', rowsB.every(Boolean), {passed: rowsB.filter(Boolean).length, of: 1, header});
    const rowsC = [same(before1440, after1440), same(before390, after390)];
    record('Y2c', rowsC.every(Boolean) && !p2.seen.pageErrors.length, {passed: rowsC.filter(Boolean).length, of: 2, before1440, after1440, before390, after390});
  }
  if (want('Y3')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await page.click('[data-model3d-card="via-slab-3d"]'); await checked(page);
    await page.click('[data-m3-node="feature:0"]');
    const sel = '[data-m3-field="features[0].cx"]';
    await page.fill(sel, '0.8'); await page.press(sel, 'Enter');
    await page.waitForSelector('[data-m3-refusal]', {timeout: 30000});
    // the four confirmations (cx gap, cx step, r gap, r step) arrive after the refusal
    await page.waitForFunction(() => document.querySelectorAll('[data-m3-refusal] [data-m3-advice-use]').length >= 4, null, {timeout: 30000}).catch(() => {});
    const shown = await page.evaluate(() => ({text: document.querySelector('[data-m3-refusal] > p')?.textContent || '',
      buttons: [...document.querySelectorAll('[data-m3-refusal] [data-m3-advice-use]')].map(b => b.textContent)}));
    const offered = shown.buttons.map(t => { const m = /^Use (c[xy]|r) = (−?[\d.]+) m$/.exec(t); return m ? [m[1], Number(m[2].replace('−', '-'))] : null; });
    const fed = [];
    for (const o of offered) { if (!o) { fed.push(null); continue; }
      const doc = structuredClone(CARD2); doc.geometry.components.c.features[0].cx = 0.8; doc.geometry.components.c.features[0][o[0]] = o[1];
      const a = await serverCheck(page, doc); fed.push(a.ok === true && a.mesh?.ok === true && typeof a.mesh.estimate?.tetrahedra === 'number'); }
    await page.click('[data-m3-refusal] [data-m3-advice-use="cx:0.6"]').catch(() => {}); await checked(page); await page.waitForTimeout(300);
    const after = await page.evaluate(() => ({cx: document.querySelector('[data-m3-field="features[0].cx"]')?.value ?? null,
      refusal: !!document.querySelector('[data-m3-refusal]'), mesh: document.getElementById('m3-mesh')?.disabled === false}));
    const rows = [
      JSON.stringify(shown.buttons) === JSON.stringify(['Use cx = 0.6 m', 'Use cx = 0.69 m', 'Use r = 0.1 m', 'Use r = 0.19 m'])
        && shown.text === 'Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element size (0.1 m) to the side; r = 0.19 m forms.',
      after.cx === '0.6' && !after.refusal && after.mesh,
      fed.length === 4 && fed.every(Boolean),
    ];
    record('Y3', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, shown, fed, after});
    await ctx.close();
  }
  if (want('Y4')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    let runId = null;
    page.on('response', async r => { if (r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST') { try { runId = (await r.json()).run; } catch {} } });
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
    await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
    await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(500);
    await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '505'); await page.click('#m3-section-go');
    await page.waitForSelector('#m3-cut-bar', {timeout: 30000}); await page.waitForTimeout(300);
    const shown = await page.evaluate(() => ({surface: document.querySelector('.m3-colourbar:not(.m3-cut-bar) .m3-ramp')?.dataset.ramp || '',
      cut: document.querySelector('#m3-cut-bar .m3-ramp')?.dataset.ramp || '', span: document.getElementById('m3-cut-span')?.textContent ?? null}));
    const rec = await page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/record?maps=kept`)).json(), runId);
    const cut = await page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/cut`, {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify({axis: 'z', at: 505})})).json(), runId);
    const want = await page.evaluate(async ([s, c]) => { const M = await import('/workspace-assets/workspace-model3d.mjs');
      const stops = (lo, hi) => 'linear-gradient(to right,' + [0, 0.25, 0.5, 0.75, 1].map(u => lo + (hi - lo) * u).map(t => `rgb(${M.temperatureColor(t, lo, hi).map(v => Math.round(v * 255)).join(',')})`).join(',') + ')';
      return {surface: stops(s.temperature_min.value, s.temperature_max.value), cut: stops(c.temperature_min.value, c.temperature_max.value), span: M.cutSpanText(c, 'z', 505, 'um')}; }, [rec.surface, cut]);
    const rows = [shown.surface === want.surface && shown.cut === want.cut, shown.span === want.span];
    record('Y4', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, shown, want});
    await ctx.close();
  }
  if (want('Y6')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // (b) before any face is picked: the Heat transfer page's button is disabled and says why
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    const none = await page.evaluate(() => ({disabled: document.getElementById('m3-fixed-from-face')?.disabled ?? null, why: document.getElementById('m3-fixed-from-face-why')?.textContent ?? null}));
    // (a) pick face 5: the Use for row sits under the face's name, above the Faces list, in the first screen
    await page.click('#m3-faces li[data-face="5"]'); await page.waitForSelector('#m3-use');
    await page.evaluate(() => window.scrollTo(0, 0)); await page.waitForTimeout(200);
    const place = await page.evaluate(() => { const u = document.querySelector('.m3-use')?.getBoundingClientRect(), f = document.getElementById('m3-faces')?.getBoundingClientRect(),
      t = document.querySelector('#m3-names > p')?.getBoundingClientRect();
      return {use: u && [u.top, u.bottom], faces: f && f.top, title: t && t.bottom, inner: innerHeight, scrolled: scrollY}; });
    // (b) Heat transfer: Use picked face fills the name and says so; Add writes it
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    await page.click('#m3-fixed-from-face');
    const filled = await page.evaluate(() => ({name: document.querySelector('[data-m3-add-fixed] input[name=name]')?.value ?? null, line: document.getElementById('m3-fixed-from-face-why')?.textContent ?? null}));
    await page.fill('[data-m3-add-fixed] input[name=value]', '330 K'); await page.click('[data-m3-add-fixed] button[type=submit]');
    // the add is written once the server's check of the edit answers: wait for its node, then for the check of the new model
    await page.waitForSelector('#tree [data-m3-node="heat:fixed:z1"]', {timeout: 30000}).catch(() => {}); await checked(page);
    const added = await page.evaluate(() => document.querySelector('#tree [data-m3-node="heat:fixed:z1"] .m3-note')?.textContent ?? null);     // Y6b-2: z1
    const rows = [
      !!place.use && place.use[0] > place.title - 1 && place.use[1] <= place.faces && place.use[1] <= place.inner && place.scrolled === 0,
      none.disabled === true && none.why === 'Pick a face in the view first.' && filled.name === 'z1' && filled.line === 'Filled from the picked face 5: z1.',
      added === 'z1 · 330 K',
    ];
    record('Y6', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, none, place, filled, added});
    await ctx.close();
  }
  if (want('Y8')) {
    // another project file: card 2 alone, saved from its own page
    const other = await open(browser);
    await other.page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await other.page.click('[data-model3d-card="via-slab-3d"]'); await checked(other.page);
    const otherProject = await save(other.page); await other.ctx.close();
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(300);
    const state = () => page.evaluate(() => ({title: document.querySelector('.m3-head h2')?.textContent || '', runs: document.querySelectorAll('#tree [data-m3-node^="run:"]').length,
      header: document.getElementById('project')?.textContent || ''}));
    const question = () => page.evaluate(() => { const d = document.getElementById('leave-confirm'); return d?.open ? {title: d.querySelector('h2')?.textContent || '', text: document.getElementById('leave-confirm-description')?.textContent || ''} : null; });
    const before = await state();
    // (1) File › Open of another project file asks, naming the 3D model and its run; Cancel keeps all
    await openFile(page, 'other-project.json', otherProject); await page.waitForTimeout(800);
    const q1 = await question();
    if (q1) { await page.click('#leave-stay'); await page.waitForTimeout(300); }
    const after1 = await state();
    // (2) the same for File › Open of a model3d session file
    await openFile(page, 'card2.json', session(CARD2)); await page.waitForTimeout(800);
    const q2 = await question();
    if (q2) { await page.click('#leave-stay'); await page.waitForTimeout(300); }
    const after2 = await state();
    // (3) after File › Save the same Open asks nothing and opens card 2
    await save(page); await page.waitForTimeout(300);
    await openFile(page, 'card2.json', session(CARD2)); await page.waitForTimeout(800);
    const q3 = await question();
    if (q3) await page.click('#leave-stay');
    await page.waitForFunction(() => document.querySelector('.m3-head h2')?.textContent === 'Copper via through a slab (3D heat)', null, {timeout: 15000}).catch(() => {});
    const after3 = await state();
    const named = q => !!q && q.text.includes('Via in a layer stack (3D heat) (1 run)');
    const same = a => a.title === before.title && a.runs === 1 && a.header === before.header;
    const rows = [named(q1) && same(after1), named(q2) && same(after2), q3 === null && after3.title === 'Copper via through a slab (3D heat)'];
    record('Y8', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, before, q1, after1, q2, after2, q3, after3});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
