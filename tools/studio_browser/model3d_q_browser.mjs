// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Q1–Q12 (agent round 3D-5) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_q_browser.mjs http://127.0.0.1:8765 out-dir [Q1,Q2,...]
// Pre-registered checks (accepted by the coordinator before implementation); each check's own comment
// below states what it requires. It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-q-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const STATIC = join(ROOT, 'packages/simcase/src/simcase/studio/static');
await mkdir(out, {recursive: true});
const M = await import(pathToFileURL(join(STATIC, 'workspace-model3d.mjs')).href);
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}) {
  const ctx = await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {pageErrors: [], foreign: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.goto(base + '/workspace');
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const settled = page => page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000})
  .then(() => page.waitForTimeout(200));
async function card(page, id) {
  await page.waitForSelector(`[data-model3d-card="${id}"]`);
  await page.click(`[data-model3d-card="${id}"]`); await checked(page);
}
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await settled(page);
}
async function setParam(page, name, value) {
  await page.click('#tree [data-m3-node="parameters"]');
  await page.fill(`[data-m3-param="${name}"]`, value); await page.press(`[data-m3-param="${name}"]`, 'Enter');
  await page.waitForTimeout(200); await checked(page);
}
// Run, and wait for "Run n complete" in Messages and the result view; the run's id from /api/model3d/run
async function run(page, n) {
  const id = page.waitForResponse(r => r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST').then(r => r.json()).then(j => j.run);
  await page.click('#m3-run');
  await page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
    && document.getElementById('m3-result-canvas'), n, {timeout: 240000});
  return id;
}
const heading = page => page.$eval('.dock-title>span', e => e.textContent);
const get = (page, url) => page.evaluate(async u => (await fetch(u)).json(), url);

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  // Q1: card 1's dock heading before Run is "Nothing is computed until you press Run", after Run 1
  // "Run 1 · solved from the current model", after t_ox 5 µm "Run 1 · the model changed since; press Run
  // to update": 3/3.
  if (want('Q1')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d');
    const before = await heading(page);
    await run(page, 1);
    const after = await heading(page);
    await setParam(page, 't_ox', '5 um');
    const changed = await heading(page);
    const rows = [before === 'Nothing is computed until you press Run', after === 'Run 1 · solved from the current model',
      changed === 'Run 1 · the model changed since; press Run to update'];
    record('Q1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, before, after, changed, errors: seen.pageErrors});
    await ctx.close();
  }
  // Q2: getByLabel(name, {exact: true}) in #inspector resolves to exactly one input whose value is the
  // document's; the unit beside its box (.m3-unit) is the component's where the value is empty or a bare number
  // and absent otherwise; the input's accessible description (aria-describedby) holds that unit and its note:
  // card 2's cylinder cx, cy, r, zmin, zmax ("m"), a box added to it (xmin…zmax) and a layers feature added
  // (layer 1 thickness); card 1's Mesh 1 Element size "40 um" (no unit beside it), then "0.02 mm" (none), and
  // the stack's empty optional Element size ("µm"), where typing 5 stores "5 um": 6/6.
  if (want('Q2')) {
    const {page, seen, ctx} = await open(browser);
    const field = async name => {
      const box = page.locator('#inspector').getByLabel(name, {exact: true});
      const n = await box.count();
      const got = n === 1 ? await box.evaluate(e => ({value: e.value, key: e.dataset.m3Field,
        unit: e.parentElement?.querySelector('.m3-unit')?.textContent ?? null,
        description: (e.getAttribute('aria-describedby') || '').split(/\s+/).filter(Boolean).map(id => document.getElementById(id)?.textContent ?? '').join(' ').trim()})) : null;
      return {name, n, ...got};
    };
    const unitRule = (r, unit) => r.n === 1 && r.value !== undefined && (M.unitBeside(r.value) ? r.unit === unit && r.description.startsWith(unit) : r.unit === null);
    const labelled = async (names, unit) => { const rows = []; for (const name of names) rows.push(await field(name));
      return {rows, ok: rows.every(r => unitRule(r, unit))}; };
    await card(page, 'via-slab-3d');
    await page.click('#tree [data-m3-node="feature:0"]'); await page.waitForTimeout(200);
    const cyl = await labelled(['cx', 'cy', 'r', 'zmin', 'zmax'], 'm');
    const CARD2 = JSON.parse(await readFile(join(STATIC, 'model3d-via-slab-3d.json'), 'utf8'));
    const f0 = CARD2.geometry.components.c.features[0];
    const values = cyl.rows.every(r => String(f0[r.name]) === r.value);
    await page.click('#tree [data-m3-node="geometry"]'); await page.click('[data-m3-add="box"]'); await settled(page);
    await page.click('#tree [data-m3-node="feature:1"]'); await page.waitForTimeout(200);
    const box = await labelled(['xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax'], 'm');
    await page.click('#tree [data-m3-node="geometry"]'); await page.click('[data-m3-add="layers"]'); await settled(page);
    await page.click('#tree [data-m3-node="feature:2"]'); await page.waitForTimeout(200);
    const layers = await labelled(['layer 1 thickness'], 'm');
    await ctx.close();
    const two = await open(browser);
    const p2 = two.page, field2 = async name => { const b = p2.locator('#inspector').getByLabel(name, {exact: true}); const n = await b.count();
      return {n, ...(n === 1 ? await b.evaluate(e => ({value: e.value, unit: e.parentElement?.querySelector('.m3-unit')?.textContent ?? null,
        description: (e.getAttribute('aria-describedby') || '').split(/\s+/).filter(Boolean).map(id => document.getElementById(id)?.textContent ?? '').join(' ').trim()})) : {})}; };
    await card(p2, 'layer-stack-3d');
    await p2.click('#tree [data-m3-node="mesh"]'); await p2.waitForTimeout(200);
    const mesh = await field2('Element size');
    await setField(p2, 'mesh.element_size', '0.02 mm');
    const meshMm = await field2('Element size');
    await p2.click('#tree [data-m3-node="feature:0"]'); await p2.waitForTimeout(200);
    const layerSize = await field2('Element size');
    await setField(p2, 'features[0].element_size', '5');
    const stored = await field2('Element size');
    await two.ctx.close();
    const rows = [cyl.ok && values, box.ok, layers.ok,
      mesh.n === 1 && mesh.value === '40 um' && mesh.unit === null && mesh.description === '= 0.00004 m',
      meshMm.n === 1 && meshMm.value === '0.02 mm' && meshMm.unit === null,
      layerSize.n === 1 && layerSize.value === '' && layerSize.unit === 'µm' && stored.value === '5 um' && stored.unit === null];
    record('Q2', rows.every(Boolean) && !seen.pageErrors.length && !two.seen.pageErrors.length,
      {passed: rows.filter(Boolean).length, of: rows.length, cylinder: cyl, values, box, layers, mesh, meshMm, layerSize, stored});
  }
  // Q3: card 1, the face whose names include stack.oxide.top (and via.z1): #m3-names-own strong lists exactly
  // the face's alone names (those that select only it), first; #m3-names-shared lists the other names, each
  // "also selects face N"; no text "Any of these names" in the page: 3/3.
  if (want('Q3')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d');
    const CARD = JSON.parse(await readFile(join(STATIC, 'model3d-layer-stack-3d.json'), 'utf8'));
    const answer = await page.evaluate(async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({doc: d})})).json(), CARD);
    const f = answer.display.faces.find(x => x.names.includes('stack.oxide.top') && x.alone.length);
    await page.click(`#m3-faces li[data-face="${f.id}"]`); await page.waitForTimeout(150);
    const got = await page.evaluate(() => ({own: [...document.querySelectorAll('#m3-names-own li strong code')].map(c => c.textContent),
      first: document.querySelector('#m3-names ul')?.id || null,
      shared: [...document.querySelectorAll('#m3-names-shared li')].map(li => [li.querySelector('code').textContent, li.querySelector('.m3-name-scope')?.textContent || '']),
      any: document.body.innerText.includes('Any of these names')}));
    const others = n => answer.display.faces.filter(g => g.id !== f.id && g.names.includes(n)).map(g => `face ${g.id}`);
    const rows = [JSON.stringify(got.own) === JSON.stringify(f.names.filter(n => f.alone.includes(n))) && got.first === 'm3-names-own',
      JSON.stringify(got.shared) === JSON.stringify(f.names.filter(n => !f.alone.includes(n)).map(n => [n, `also selects ${others(n).join(', ')}`])) && got.shared.length > 0,
      got.any === false];
    record('Q3', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, face: f.id, names: f.names, alone: f.alone, got});
    await ctx.close();
  }
  // Q4: card 1's Regions (view toolbar), opened by its summary: Escape closes it with focus on its summary;
  // reopened, a click on #m3-names (outside) closes it; reopened, a click on a region checkbox (inside) keeps
  // it open: 3/3.
  if (want('Q4')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d');
    const box = '.m3-views #m3-regions', isOpen = () => page.$eval(box, d => d.open);
    // each step starts closed and opens it by its summary, so one step's outcome does not set the next's
    const reopen = async () => { if (await isOpen()) await page.$eval(box, d => { d.open = false; }); await page.waitForTimeout(50);
      await page.click(`${box} > summary`); await page.waitForTimeout(50); return isOpen(); };
    const opened = await reopen();
    await page.keyboard.press('Escape'); await page.waitForTimeout(100);
    const escape = {open: await isOpen(), focus: await page.evaluate(() => document.activeElement?.tagName === 'SUMMARY' && !!document.activeElement.closest('#m3-regions'))};
    const opened2 = await reopen(); await page.click('#m3-names'); await page.waitForTimeout(100);
    const outside = await isOpen();
    const opened3 = await reopen(); const first = page.locator(`${box} [data-m3-region]`).first();
    await first.click(); await page.waitForTimeout(300); const inside = await isOpen();
    await page.locator(`${box} [data-m3-region]`).first().click(); await page.waitForTimeout(300);
    const rows = [opened && !escape.open && escape.focus, opened2 && !outside, opened3 && inside];
    record('Q4', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, opened, escape, outside, inside});
    await ctx.close();
  }
  // Q5: card 1, Run 1, Section z = 505, Run 1's page: getByRole('link', {name, exact: true}) resolves to exactly one
  // link for "Cut (CSV) of Run 1 at z = 505 µm" (Settings) and for "Cut (CSV) of the section shown" (toolbar), and
  // their hrefs are equal: 1/1.
  if (want('Q5')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); await run(page, 1);
    await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '505'); await page.click('#m3-section-go');
    await page.waitForSelector('#m3-section-csv', {timeout: 60000});
    await page.click('#tree [data-m3-node="run:1"]'); await page.waitForTimeout(300);
    const links = {};
    for (const name of ['Cut (CSV) of Run 1 at z = 505 µm', 'Cut (CSV) of the section shown']) {
      const l = page.getByRole('link', {name, exact: true}); const n = await l.count();
      links[name] = {n, href: n === 1 ? await l.getAttribute('href') : null};
    }
    const all = await page.getByRole('link', {name: 'Cut (CSV)', exact: true}).count();
    const [a, b] = Object.values(links);
    const ok = a.n === 1 && b.n === 1 && a.href === b.href && all === 0;
    record('Q5', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, links, sameNamed: all});
    await ctx.close();
  }
  // Q6: card 2 (one cylinder) on Geometry 1: the line reads "1 feature in m. Add feature:"; after Add feature
  // → Box, "2 features in m. Add feature:": 2/2.
  if (want('Q6')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'via-slab-3d');
    const line = async () => { await page.click('#tree [data-m3-node="geometry"]'); await page.waitForTimeout(150);
      return page.$eval('#inspector h3 + p', p => p.textContent); };
    const one = await line();
    await page.click('[data-m3-add="box"]'); await settled(page);
    const two = await line();
    const rows = [one === '1 feature in m. Add feature:', two === '2 features in m. Add feature:'];
    record('Q6', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, one, two});
    await ctx.close();
  }
  // Q7: card 1, Run 1, Section z = 505: #m3-cut-span equals cutSpanText of the server's /cut answer ("Colours use
  // this cut's range, <min>–<max> K (<span> K).", with neither "stretch" nor "mesh-scale"), and #m3-cut-help's
  // summary is "Why steps show" with CUT_STEPS_HELP inside: 2/2.
  if (want('Q7')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); const id = await run(page, 1);
    await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '505'); await page.click('#m3-section-go');
    await page.waitForSelector('#m3-cut-span', {timeout: 60000}); await page.waitForTimeout(300);
    const cut = await page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/cut`, {method: 'POST', headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({axis: 'z', at: 505})})).json(), await id);
    const shown = await page.evaluate(() => ({span: document.getElementById('m3-cut-span')?.textContent ?? null,
      summary: document.querySelector('#m3-cut-help > summary')?.textContent ?? null, help: document.querySelector('#m3-cut-help > p')?.textContent ?? null}));
    const want = M.cutSpanText(cut, 'z', 505, 'um');
    const rows = [shown.span === want && !/stretch|mesh-scale/.test(shown.span), shown.summary === 'Why steps show' && shown.help === M.CUT_STEPS_HELP];
    record('Q7', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, shown, want});
    await ctx.close();
  }
  // Q8: card 1 at t_ox 5 µm with P05's path (face 5 at 330 K), Run 1: #m3-surface-span reads "Colours span the
  // surface, <min>–<max> K. Hottest point <Tmax> K is <inside R | at the A / B interface>, not on the outer surface."
  // with the numbers of /record and the regions of /extremes, and the surface and model maxima differ: 1/1.
  if (want('Q8')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); await setParam(page, 't_ox', '5 um');
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
    await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
    await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
    const id = await run(page, 1); await page.waitForTimeout(1500);
    const rec = await get(page, `/api/model3d/runs/${id}/record?maps=kept`), ext = await get(page, `/api/model3d/runs/${id}/extremes`);
    const six = x => String(Number(x.toPrecision(6)));
    const around = ext.temperature_max?.regions || [], where = around.length > 1 ? `at the ${around.join(' / ')} interface` : `inside ${rec.values.temperature_max.region}`;
    const want = `Colours span the surface, ${six(rec.surface.temperature_min.value)}–${six(rec.surface.temperature_max.value)} K. Hottest point ${six(rec.values.temperature_max.value)} K is ${where}, not on the outer surface.`;
    const line = await page.evaluate(() => document.getElementById('m3-surface-span')?.textContent ?? null);
    const ok = line === want && six(rec.values.temperature_max.value) !== six(rec.surface.temperature_max.value);
    record('Q8', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, line, want, around});
    await ctx.close();
  }
  // Q9: card 1 at t_ox 5 µm and Element size 2 µm: Messages' refusal equals meshRefusalText of the live /check
  // answer (no typed numbers), names the under-a-minute size first and the other after "Finest allowed:", and its
  // buttons are Use <minute>, then Use <finest>: 2/2.
  if (want('Q9')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); await setParam(page, 't_ox', '5 um');
    const answer = page.waitForResponse(r => r.url().endsWith('/api/model3d/check') && r.request().method() === 'POST' && r.request().postData().includes('"2 um"')).then(r => r.json());
    await page.click('#tree [data-m3-node="mesh"]'); await setField(page, 'mesh.element_size', '2 um');
    const off = (await answer).mesh;
    await page.waitForSelector('[data-m3-mesh-refusal]', {timeout: 30000});
    const shown = await page.evaluate(() => ({text: document.querySelector('[data-m3-mesh-refusal] > p')?.textContent ?? null,
      buttons: [...document.querySelectorAll('[data-m3-mesh-refusal] [data-m3-use-size]')].map(b => b.textContent)}));
    const want = M.meshRefusalText(off, 'um'), size = h => `${Number(Number(h).toPrecision(3))} µm`;
    const rows = [shown.text === want && shown.text.indexOf(`Element size ${size(off.suggested_minute)}: under a minute`) >= 0
        && shown.text.indexOf(`Finest allowed: ${size(off.suggested_size)}, about`) > shown.text.indexOf('under a minute'),
      JSON.stringify(shown.buttons) === JSON.stringify([`Use ${size(off.suggested_minute)}`, `Use ${size(off.suggested_size)}`])];
    record('Q9', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, shown, want,
      numbers: {tetrahedra: off.tetrahedra, suggested_size: off.suggested_size, suggested_tetrahedra: off.suggested_tetrahedra, suggested_minute: off.suggested_minute, minute_seconds: off.minute_seconds}});
    await ctx.close();
  }
  // Q10: card 2 at cx 0.8 (across x = 1 m): the shape refusal's Details start with the lead "Cylinder via in Component 1
  // crosses the domain side x = 1 m." (the side in the main message's words); card 1 at Element size 2 µm: the mesh
  // refusal's lead is "Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.". Neither
  // lead holds an internal name (stack3d, the key c, E-…, geometry.components, domain.x1, features[, the formula), and
  // each has a "For support" part holding the code and the engine's sentence: 2/2.
  if (want('Q10')) {
    const internal = lead => [/stack3d/, /\bc\b/, /E-[A-Z0-9-]+/, /geometry\.components/, /domain\.[xyz][01]/, /features\[/, /sum\(V/].filter(r => r.test(lead)).map(String);
    const read = sel => (page) => page.evaluate(sel => { const d = document.querySelector(`${sel} > details`); if (d) d.open = true;
      return {lead: d?.querySelector(':scope > p.m3-detail-lead')?.textContent ?? null, first: d?.children[1]?.className || null,
        support: d?.querySelector(':scope > details.m3-support > summary')?.textContent ?? null,
        supportText: d?.querySelector(':scope > details.m3-support')?.textContent ?? '', main: document.querySelector(`${sel} > p`)?.textContent ?? ''}; }, sel);
    const a = await open(browser);
    await card(a.page, 'via-slab-3d'); await a.page.click('#tree [data-m3-node="feature:0"]'); await setField(a.page, 'features[0].cx', '0.8');
    await a.page.waitForSelector('[data-m3-refusal]:not([data-m3-mesh-refusal])', {timeout: 30000});
    const shape = await read('[data-m3-refusal]:not([data-m3-mesh-refusal])')(a.page);
    await a.ctx.close();
    const b = await open(browser);
    await card(b.page, 'layer-stack-3d'); await b.page.click('#tree [data-m3-node="mesh"]'); await setField(b.page, 'mesh.element_size', '2 um');
    await b.page.waitForSelector('[data-m3-mesh-refusal]', {timeout: 30000});
    const mesh = await read('[data-m3-mesh-refusal]')(b.page);
    await b.ctx.close();
    const rows = [shape.lead === 'Cylinder via in Component 1 crosses the domain side x = 1 m.' && shape.main.includes('crosses the domain side x = 1 m')
        && !internal(shape.lead).length && shape.support === 'For support' && shape.supportText.includes('E-3D-COMBINATION') && shape.supportText.includes("cylinder 'via' crosses the side domain.x1"),
      mesh.lead === 'Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.' && !internal(mesh.lead).length
        && mesh.support === 'For support' && mesh.supportText.includes('E-MESH-ESTIMATE') && mesh.supportText.includes('sum(V/')];
    record('Q10', rows.every(Boolean) && !a.seen.pageErrors.length && !b.seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, shape, mesh});
  }
  // Q11: card 1, Run 1 at t_ox 10 µm, then t_ox 5 µm (same 40 µm): Mesh 1's #m3-estimate ends with
  // estimateChangeText of the estimates before and after (the live /check answers); Run 2: Compare's
  // #m3-compare-rate-mesh equals rateMeshText of both /record answers and Run 2's page #m3-run-other-mesh equals
  // otherMeshText; the two runs' meshes differ; and on a fresh card 1 the stack's own element size set to 20 µm
  // changes the estimate without the "changed from" words; a selection added between two runs keeps the mesh
  // (equal digests: no different-mesh words, ΔT drawn); the t_ox runs' digests differ: 6/6.
  if (want('Q11')) {
    const {page, seen, ctx} = await open(browser);
    const estimates = [];
    page.on('response', async r => { if (r.url().endsWith('/api/model3d/check') && r.request().method() === 'POST') { try { const j = await r.json(); if (j.mesh?.ok) estimates.push(j.mesh.estimate.tetrahedra); } catch {} } });
    await card(page, 'layer-stack-3d'); const id1 = await run(page, 1);
    const before = estimates.at(-1);
    await setParam(page, 't_ox', '5 um'); await page.waitForTimeout(300);
    const after = estimates.at(-1);
    await page.click('#tree [data-m3-node="mesh"]'); await page.waitForTimeout(200);
    const estimate = await page.$eval('#m3-estimate', e => e.textContent);
    const id2 = await run(page, 2);
    const recs = [await get(page, `/api/model3d/runs/${await id1}/record?maps=kept`), await get(page, `/api/model3d/runs/${await id2}/record?maps=kept`)];
    await page.click('[data-page="Compare"]'); await page.waitForSelector('#m3-compare-values');
    const rate = await page.evaluate(() => document.getElementById('m3-compare-rate-mesh')?.textContent ?? null);
    await page.click('[data-page="Model"]').catch(() => {}); await page.click('#tree [data-m3-node="run:2"]'); await page.waitForTimeout(300);
    const other = await page.evaluate(() => document.getElementById('m3-run-other-mesh')?.textContent ?? null);
    const rows = [before !== after && estimate.endsWith(M.estimateChangeText({from: before, to: after})) && !/thin/.test(estimate),
      rate === M.rateMeshText(recs[0], recs[1]) && recs[0].values.mesh.key !== recs[1].values.mesh.key,
      other === M.otherMeshText(recs, 1)];
    // a feature's own element size (the stack's, 20 µm) at Mesh 1's 40 µm: the estimate changes, the geometry does
    // not, and Mesh 1's line says no change
    const fresh = await open(browser);
    const sizes = [];
    fresh.page.on('response', async r => { if (r.url().endsWith('/api/model3d/check') && r.request().method() === 'POST') { try { const j = await r.json(); if (j.mesh?.ok) sizes.push(j.mesh.estimate.tetrahedra); } catch {} } });
    await card(fresh.page, 'layer-stack-3d');
    await fresh.page.click('#tree [data-m3-node="feature:0"]'); await fresh.page.waitForTimeout(200);
    await setField(fresh.page, 'features[0].element_size', '20 um'); await fresh.page.waitForTimeout(300);
    await fresh.page.click('#tree [data-m3-node="mesh"]'); await fresh.page.waitForTimeout(200);
    const layerEstimate = await fresh.page.$eval('#m3-estimate', e => e.textContent);
    rows.push(sizes.length >= 2 && sizes[0] !== sizes.at(-1) && !layerEstimate.includes('changed from'));
    await fresh.ctx.close();
    // Q11r-2: card 1, Run 1, a selection "lid" on face 5 (another mesh key, the same mesh), Run 2: the records'
    // mesh digests are equal, Run 2's page names no other mesh, and Compare has no "Different meshes" line and
    // draws the surface ΔT
    const lid = await open(browser);
    await card(lid.page, 'layer-stack-3d'); const l1 = await run(lid.page, 1);
    await lid.page.click('#m3-faces li[data-face="5"]'); await lid.page.selectOption('#m3-use', 'new'); await lid.page.fill('#m3-use-name', 'lid'); await lid.page.click('#m3-use-go');
    await settled(lid.page);
    const l2 = await run(lid.page, 2);
    const lr = [await get(lid.page, `/api/model3d/runs/${await l1}/record?maps=kept`), await get(lid.page, `/api/model3d/runs/${await l2}/record?maps=kept`)];
    await lid.page.click('#tree [data-m3-node="run:2"]'); await lid.page.waitForTimeout(300);
    const lidOther = await lid.page.evaluate(() => document.getElementById('m3-run-other-mesh')?.textContent ?? null);
    await lid.page.click('[data-page="Compare"]'); await lid.page.waitForSelector('#m3-compare-values');
    const lidCompare = await lid.page.evaluate(() => ({rate: document.getElementById('m3-compare-rate-mesh')?.textContent ?? null,
      notice: document.getElementById('m3-compare-mesh')?.textContent ?? null, legend: !!document.getElementById('m3-compare-legend')}));
    const lidMesh = lr.map(r => ({key: r.values.mesh.key.slice(0, 12), digest: r.values.mesh.digest?.slice(0, 12), tetrahedra: r.values.mesh.tetrahedra}));
    rows.push(lidMesh[0].key !== lidMesh[1].key && !!lidMesh[0].digest && lidMesh[0].digest === lidMesh[1].digest && lidOther === null
      && lidCompare.rate === null && lidCompare.notice === null && lidCompare.legend);
    // and the t_ox pair above: digests differ
    rows.push(!!recs[0].values.mesh.digest && recs[0].values.mesh.digest !== recs[1].values.mesh.digest);
    await lid.ctx.close();
    record('Q11', rows.every(Boolean) && !seen.pageErrors.length && !fresh.seen.pageErrors.length && !lid.seen.pageErrors.length, {lid: {mesh: lidMesh, other: lidOther, compare: lidCompare}, passed: rows.filter(Boolean).length, of: rows.length, before, after, estimate, rate, other,
      tetrahedra: recs.map(r => r.values.mesh.tetrahedra), layer: {sizes, layerEstimate}});
    await ctx.close();
  }
  // Q12: the Study step's line states each source as its density and key, and no power: card 1 before Run
  // "Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.", and with
  // P05's face 5 at 330 K added that fixed temperature too. The review's documents, opened from a session file:
  // a) card 1 with 1 W/mm^3, b) card 1 with a box "plug" of material Si (top) in the top layer, c) card 2 with
  // 1000 W/m^3 in its via. For each, the line shows no "(… W)" and, after Run, the run table's Total heat source
  // equals the record's total_source to 6 significant digits (the only power on the page): 2 + 3×2 = 8/8.
  if (want('Q12')) {
    const S = await import(pathToFileURL(join(STATIC, 'workspace-model3d-session.mjs')).href);
    const POWER = /\(\d[^)]* W\)/;
    const line = async page => { await page.click('#tree [data-m3-node="study"]'); await page.waitForTimeout(200);
      return page.evaluate(() => document.getElementById('m3-study-conditions')?.textContent ?? null); };
    const totalRow = page => page.evaluate(() => [...document.querySelectorAll('#inspector tr, #inspector li, #inspector p')]
      .map(e => e.innerText).find(t => /^Total heat source\s/.test(t)) ?? null);
    const rows = [], cases = {};
    {
      const {page, seen, ctx} = await open(browser);
      await card(page, 'layer-stack-3d');
      const before = await line(page);
      await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
      const name = await page.$eval('#m3-use-name', e => e.value);
      await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
      await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
      const added = await line(page);
      rows.push(before === 'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.',
        added === `Conditions: z0 at 300 K; ${name} at 330 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.`);
      cases.card1 = {before, added, name, pageErrors: seen.pageErrors.length};
      await ctx.close();
    }
    const c1 = JSON.parse(await readFile(join(STATIC, 'model3d-layer-stack-3d.json'), 'utf8'));
    const c2 = JSON.parse(await readFile(join(STATIC, 'model3d-via-slab-3d.json'), 'utf8'));
    const a = structuredClone(c1); a.physics.heat.heat_source_density = {'Si (top)': '1 W/mm^3'};
    const b = structuredClone(c1); b.geometry.components.stack3d.features.push({type: 'box', name: 'plug', material: 'Si (top)',
      xmin: 20, xmax: 60, ymin: 20, ymax: 60, zmin: 520, zmax: 600});
    const c = structuredClone(c2); c.physics.heat.heat_source_density = {via: '1000 W/m^3'};
    for (const [tag, doc, want] of [['a', a, 'Conditions: z0 at 300 K; heat source 1 W/mm³ in Si (top); every other outer face insulated.'],
      ['b', b, 'Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.'],
      ['c', c, 'Conditions: z0 at 300 K; z1 at 301 K; heat source 1000 W/m³ in via; every other outer face insulated.']]) {
      const {page, seen, ctx} = await open(browser);
      await page.setInputFiles('#session-file', {name: `q12-${tag}.json`, mimeType: 'application/json', buffer: Buffer.from(S.writeModel3dSession(doc))});
      await checked(page);
      const text = await line(page);
      const id = await run(page, 1);
      await page.click('#tree [data-m3-node="run:1"]'); await page.waitForTimeout(300);
      const rec = await get(page, `/api/model3d/runs/${await id}/record?maps=kept`);
      const total = `${Number(rec.values.total_source.value.toPrecision(6))} ${rec.values.total_source.unit}`;
      const row = await totalRow(page);
      rows.push(text === want && !POWER.test(text), !!row && row.replace(/\s+/g, ' ').trim() === `Total heat source ${total}`);
      cases[tag] = {text, total, row, pageErrors: seen.pageErrors.length};
      await ctx.close();
    }
    record('Q12', rows.every(Boolean) && Object.values(cases).every(x => !x.pageErrors), {passed: rows.filter(Boolean).length, of: rows.length, cases});
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2));
}
process.exit(failed ? 1 : 0);
