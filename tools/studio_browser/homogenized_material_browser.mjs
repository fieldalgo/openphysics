// Real-browser checks of a periodic cell's result as a material on Studio's 3D model page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository dependency) and
// `python` with simcase. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/homogenized_material_browser.mjs http://127.0.0.1:8765 out-dir
// Fixed before measuring, at 1440 × 900 and 1280 × 800, in English and Korean: the part's document opened, the two files of
// a cell chosen, the material added by keyboard, Undo and Redo give the document before and after letter for letter, a name
// in use refused with the document as it was, the region given the material, the run's reactions those of the command line
// bit for bit; no console error beside the refused request, no CSP violation, no horizontal scroll.
// The whole path by keyboard: the cell's document run, every load and quantity drawn, the tensors the summary's to six
// digits, the run kept as a material, the part opened and given it, its reactions the command line's bit for bit. A cell left
// while it runs: the part does not open before the run is cancelled, which takes at most 2 s, and gets nothing of it. A coupled cell is refused in words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {mkdir, readFile, rm, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = resolve(process.argv[3] || 'homogenized-material-browser');
await rm(join(out, 'work'), {recursive: true, force: true});
await mkdir(join(out, 'work'), {recursive: true});
const at = name => join(out, 'work', name);
const simcase = (...args) => execFileSync('python', ['-m', 'simcase', ...args], {encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe']});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

// a cube of a stiff material in the corner of an octant, the mirrored cell's centre; the part is a block of the result
const solid = (E, nu, alpha, k) => ({youngs_modulus: E, poisson_ratio: nu, linear_expansion_coefficient: alpha, thermal_conductivity: k});
const box = (size, features, background, materials, physics, h) => ({openphysics: '0.3', name: 'part', geometry: {version: 1, components: {body: {dimension: '3d', length_unit: 'mm',
  domain: {xmin: 0, xmax: size, ymin: 0, ymax: size, zmin: 0, zmax: size}, background: {material: background}, features}}}, materials, physics, mesh: {element_size: `${h} mm`}});
const range = Object.fromEntries(['x', 'y', 'z'].flatMap(a => [[`${a}min`, 0.25], [`${a}max`, 0.5]]));
const materials = {stiff: solid('70 GPa', 0.2, '5e-6 1/K', '1.5 W/(m K)'), soft: solid('3.5 GPa', 0.4, '60e-6 1/K', '0.3 W/(m K)')};
const cell = box(0.5, [{name: 'cube', type: 'box', material: 'stiff', ...range}], 'soft', materials, {cell: {type: 'mechanics.homogenization3d', cell: 'mirrored_octant'}}, 0.125);
const part = material => box(1, [{name: 'block', type: 'box', material, xmin: 0, xmax: 1, ymin: 0, ymax: 1, zmin: 0, zmax: 1}], null, {soft: materials.soft},
  {heat: {type: 'mechanics.thermoelastic3d', stress_free_temperature: '293 K', prescribed_temperature: {z0: '393 K'}, supports: Object.fromEntries(['x0', 'x1', 'y0', 'y1', 'z0'].map(s => [s, 'roller']))}}, 0.5);
await writeFile(at('cell.json'), JSON.stringify(cell));
await writeFile(at('part.json'), JSON.stringify(part('soft')));
await writeFile(at('given.json'), JSON.stringify(part('board')));
simcase('run', at('cell.json'), '-o', at('cell'));
simcase('material', at('cell'), '--into', at('given.json'), '--name', 'board', '-o', at('commanded.json'));
simcase('run', at('commanded.json'), '-o', at('commanded'));
const commanded = JSON.parse(await readFile(at('commanded.json'), 'utf8'));
const wanted = JSON.parse(await readFile(at('commanded/summary.json'), 'utf8')).reaction_force_by_support;

async function check(browser, [width, height], lang) {
  const page = await browser.newPage({viewport: {width, height}, acceptDownloads: true}), errors = [], asked = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  // the document on the page is the one its last check was asked for
  page.on('request', r => { if (r.url().endsWith('/api/model3d/check')) asked.push(JSON.stringify(JSON.parse(r.postData()).doc)); });
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  const settled = async n => { await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 60000});
    for (let i = 0; i < 100 && asked.length < n; i++) await page.waitForTimeout(50); await page.waitForTimeout(200); return asked.at(-1); };
  await page.goto(`${base}/workspace?lang=${lang}`);
  await page.waitForSelector('[data-model3d-card]');
  await page.setInputFiles('#session-file', at('part.json'));
  await page.waitForSelector('[data-m3-node="materials"]');
  const detail = {};
  const opened = await settled(1);
  await page.click('[data-m3-node="materials"]');
  await page.setInputFiles('[data-m3-kept-files]', [at('cell/fields.npz'), at('cell/summary.json')]);
  await page.waitForSelector('[data-m3-kept="0"]');
  detail.source = await page.textContent('.m3-kept-source');
  const add = async name => { await page.focus('[data-m3-kept="0"] input'); await page.keyboard.press('Control+a'); await page.keyboard.type(name); await page.keyboard.press('Enter'); };
  await add('soft');
  detail.refused = await page.textContent('#m3-kept-problem');
  detail.untouched = asked.at(-1) === opened;
  let n = asked.length;
  await add('board');
  const added = await settled(n + 1);
  detail.told = await page.textContent('#file-status');
  detail.gone = await page.$('#m3-kept-problem') === null;
  n = asked.length; await page.click('#undo-edit'); detail.undo = await settled(n + 1) === opened;
  n = asked.length; await page.click('#redo-edit'); detail.redo = await settled(n + 1) === added;
  detail.material = JSON.stringify(JSON.parse(added).materials.board) === JSON.stringify(commanded.materials.board);
  await page.click('[data-m3-node="materials"]');
  await page.locator('#m3-kept').scrollIntoViewIfNeeded();
  await page.screenshot({path: join(out, `kept-${lang}-${width}.png`)});
  await page.click('[data-m3-node="feature:0"]');
  n = asked.length;
  await page.fill('[data-m3-field$="material"]', 'board'); await page.press('[data-m3-field$="material"]', 'Tab');
  detail.document = JSON.stringify(JSON.parse(await settled(n + 1)).geometry) === JSON.stringify(commanded.geometry);
  const started = page.waitForResponse(r => r.url().endsWith('/api/model3d/run'));
  await page.click('#run-model3d');
  const {run} = await (await started).json();
  await page.waitForSelector('#m3-result-canvas', {timeout: 120000});
  detail.reactions = await page.evaluate(async id => (await (await fetch(`/api/model3d/runs/${id}/values`)).json()).reaction_force_by_support, run);
  detail.scroll = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  detail.errors = errors.filter(e => !/status of 400/.test(e)); detail.refusedRequests = errors.length - detail.errors.length; detail.csp = await page.evaluate(() => window.__csp);
  const same = Object.keys(wanted).length === 5 && Object.entries(wanted).every(([k, f]) => JSON.stringify(f.values ?? f.value) === JSON.stringify(detail.reactions[k]?.value));
  record(`kept material ${lang} ${width}x${height}`, /^mechanics\.homogenization3d of "part"/.test(detail.source) && /has a material of that name/.test(detail.refused) && detail.untouched && detail.gone &&
    detail.told.includes('board') && detail.undo && detail.redo && detail.material && detail.document && same && detail.scroll <= 0 && !detail.errors.length && detail.refusedRequests === 1 && !detail.csp.length, detail);
  await page.close();
}

// -- the cell run in Studio
const summary = JSON.parse(await readFile(at('cell/summary.json'), 'utf8'));
const six = v => String(Number(Number(v).toPrecision(6)));
const tensors = [...summary.elasticity_tensor, {values: summary.linear_expansion_coefficient.values}, ...summary.thermal_conductivity].map(r => r.values.map(six));
// stiff bars along the diagonal of three by three blocks, repeated: heat turns towards the diagonal, and k(x, y) keeps the cell from
// being a material. Every block is drawn and none is divided, so that the meshes of opposite sides match.
const blocks = [0, 1, 2].flatMap(i => [0, 1, 2].map(j => ({name: `block${i}${j}`, type: 'box', material: i === j ? 'stiff' : 'soft',
  xmin: [0, 0.2, 0.4][i], xmax: [0.2, 0.4, 0.6][i], ymin: [0, 0.2, 0.4][j], ymax: [0.2, 0.4, 0.6][j], zmin: 0, zmax: 0.2})));
const bars = box(0.6, blocks, null, materials, {cell: {type: 'thermal.homogenization3d', cell: 'whole'}}, 0.6);
bars.geometry.components.body.domain.zmax = 0.2;
await writeFile(at('bars.json'), JSON.stringify({...bars, name: 'bars'}));
simcase('run', at('bars.json'), '-o', at('bars'));
let refusal = ''; try { simcase('material', at('bars')); } catch (e) { refusal = e.stderr.trim().replace('error: ', ''); }
if (!/largest coupling is k\(x, y\)/.test(refusal)) throw new Error(`the command line does not refuse the coupled cell: ${refusal || 'it gave a material'}`);
await writeFile(at('slow.json'), JSON.stringify({...cell, name: 'slow', mesh: {element_size: '0.0625 mm'}}));

async function studio(browser, [width, height], lang) {
  const page = await browser.newPage({viewport: {width, height}}), errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  await page.goto(`${base}/workspace?lang=${lang}`);
  await page.waitForSelector('[data-model3d-card]');
  const press = async (selector, key = 'Enter') => { await page.focus(selector); await page.keyboard.press(key); };
  // the question about the runs of the document open before, answered by keyboard
  const leave = async () => { if (await page.waitForSelector('#leave-go', {state: 'visible', timeout: 1500}).then(() => true, () => false)) await press('#leave-go'); };
  const open = async name => { const text = JSON.stringify(JSON.parse(await readFile(at(name), 'utf8')).geometry);
    const checked = page.waitForResponse(r => r.url().endsWith('/api/model3d/check') && JSON.stringify(JSON.parse(r.request().postData()).doc.geometry) === text, {timeout: 60000});
    await page.setInputFiles('#session-file', at(name)); await leave(); await checked; await page.waitForTimeout(400); };
  const run = async (done = true) => { const started = page.waitForResponse(r => r.url().endsWith('/api/model3d/run')); await press('#run-model3d');
    const id = (await (await started).json()).run; if (done) await page.waitForSelector('#m3-result-canvas', {timeout: 120000}); return id; };
  const values = id => page.evaluate(async i => (await (await fetch(`/api/model3d/runs/${i}/values`)).json()), id);
  const pixels = () => page.$eval('#m3-result-canvas', c => { const p = document.createElement('canvas'); p.width = c.width; p.height = c.height; const g = p.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, p.width, p.height).data; let n = 0; for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - d[0]) + Math.abs(d[i + 1] - d[1]) + Math.abs(d[i + 2] - d[2]) > 24) n++; return n; });
  const detail = {};
  await open('cell.json');
  await run();
  detail.tensors = JSON.stringify(await page.$$eval('[data-m3-tensor] tbody tr', rs => rs.map(r => [...r.querySelectorAll('td')].map(c => c.textContent)))) === JSON.stringify(tensors);
  detail.drawn = [];
  for (const field of await page.$$eval('#m3-quantity option', os => os.map(o => o.value))) { await page.selectOption('#m3-quantity', field);
    for (const c of await page.$$eval('#m3-mode option', os => os.map(o => o.value))) { await page.selectOption('#m3-mode', c); await page.waitForTimeout(150); detail.drawn.push(await pixels()); } }
  await page.screenshot({path: join(out, `cell-${lang}-${width}.png`)});
  await press('[data-m3-keep-material]');
  await page.waitForFunction(() => /material|재료/.test(document.querySelector('#file-status').textContent));
  await open('part.json');
  await press('[data-m3-node="materials"]');
  await page.focus('[data-m3-kept="0"] input'); await page.keyboard.press('Control+a'); await page.keyboard.type('board'); await page.keyboard.press('Enter');
  await page.waitForFunction(() => document.querySelector('#file-status').textContent.includes('board'));
  await press('[data-m3-node="feature:0"]');
  await page.focus('[data-m3-field$="material"]'); await page.keyboard.press('Control+a'); await page.keyboard.type('board'); await page.keyboard.press('Tab');
  await page.waitForTimeout(600);
  const got = (await values(await run())).reaction_force_by_support;
  detail.same = Object.keys(wanted).length === 5 && Object.entries(wanted).every(([k, f]) => JSON.stringify(f.values) === JSON.stringify(got[k]?.value));
  detail.scroll = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  // a cell left behind: the part opens without its run
  await open('slow.json');
  const left = await run(false), status = () => page.evaluate(async i => (await (await fetch(`/api/model3d/runs/${i}`)).json()), left);
  for (let i = 0; i < 400 && (await status()).step !== 'solve'; i++) await page.waitForTimeout(25);
  await page.waitForTimeout(700);
  await page.setInputFiles('#session-file', at('part.json')); await page.waitForFunction(() => document.querySelector('#file-status').dataset.held !== undefined, null, {timeout: 5000});
  const since = Date.now(); await press('#m3-run-cancel');
  while ((await status()).status === 'running' && Date.now() - since < 10000) await page.waitForTimeout(25);
  detail.left = {status: (await status()).status, ms: Date.now() - since}; await page.waitForSelector('#m3-run'); await open('part.json');
  await page.waitForTimeout(600);
  detail.nothing = await page.$('#m3-result-canvas') === null && await page.$$eval('[data-m3-node^="run:"]', r => r.length) === 0;
  detail.errors = errors.slice();
  // a cell a material cannot hold, in the command line's words
  await open('bars.json'); await run(); await press('[data-m3-keep-material]'); await page.waitForSelector('#m3-keep-problem');
  detail.refused = refusal.replace(at('bars'), 'the result') === await page.textContent('#m3-keep-problem');
  detail.csp = await page.evaluate(() => window.__csp);
  record(`cell run and kept ${lang} ${width}x${height}`, detail.tensors && detail.drawn.length === 14 && detail.drawn.every(n => n > 1000) && detail.same && detail.scroll <= 0 &&
    detail.left.status === 'cancelled' && detail.left.ms <= 2000 && detail.nothing && detail.refused && !detail.errors.length && !detail.csp.length, detail);
  await page.close();
}

const browser = await chromium.launch();
try { for (const size of [[1440, 900], [1280, 800]]) for (const lang of ['en', 'ko']) { await check(browser, size, lang); await studio(browser, size, lang); } } finally { await browser.close(); }
await writeFile(join(out, 'report.json'), JSON.stringify({...report, wanted}, null, 1) + '\n');
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
