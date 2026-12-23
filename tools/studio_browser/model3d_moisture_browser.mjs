// Real-browser check of the 3D page's moisture kinds and of orthotropic materials: documents opened with File › Open,
// run there, and the shown values against simcase's own run of the same file.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and, as PYTHON (default
// python), an interpreter with simcase. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8770 &
//   node tools/studio_browser/model3d_moisture_browser.mjs http://127.0.0.1:8770 out-dir
// Checks, fixed before the implementation (D12, 2026-12-23); no document needs meshloom:
//  A  an orthotropic thermal stress document: the largest displacement and the largest von Mises stress per region are
//     the summary's to the shown digits; the page says von Mises stress does not judge these materials; the material
//     page shows no field for the record. The colour bar names the quantity and its unit (added after a look at the
//     page: it said "Surface temperature" and K for every quantity of a thermal stress run).
//  M  a moisture diffusion document: the absorbed mass and the mean concentrations at the last time.
//  H  a swelling stress document: the absorbed mass, the largest displacement and von Mises stress at every time; the
//     run opens at the last time, and another time and another quantity can be chosen.
//  C  Cancel while a diffusion solves leaves no run, and the page can run again.
// No page error and no console error in any of them. It writes report.json and screenshots to out-dir and exits
// non-zero if a check fails.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8770';
const out = resolve(process.argv[3] || 'model3d-moisture-browser');
await mkdir(out, {recursive: true});

const stack = (layers, side, top) => ({version: 1, components: {c: {dimension: '3d', length_unit: 'mm',
  domain: {xmin: 0, xmax: side, ymin: 0, ymax: side, zmin: 0, zmax: top}, background: {material: null},
  features: [{name: 'stack', type: 'layers', z0: 0, layers}]}}});
const compound = {diffusion_coefficient: '1e-12 m^2/s', saturated_moisture_concentration: '4 kg/m^3'};
const time = maximum_step => ({type: 'transient', time: {unit: 'h', values: [0, 24, 96, 168], maximum_step}});
const DOCS = {
  orthotropic: {openphysics: '0.3', name: 'Cross-ply laminate', geometry: stack([
    {name: 'lower', thickness: 1, material: 'cfrp', region: 'ply_0'}, {name: 'upper', thickness: 1, material: 'cfrp', region: 'ply_90'}], 10, 2),
  materials: {cfrp: {thermal_conductivity: '1 W/(m K)', orthotropic: {youngs_modulus: ['140 GPa', '10 GPa', '10 GPa'],
    poisson_ratio: [0.3, 0.3, 0.45], shear_modulus: ['5 GPa', '5 GPa', '3.4 GPa'],
    linear_expansion_coefficient: ['0.5 ppm/K', '30 ppm/K', '30 ppm/K']}}},
  physics: {stress: {type: 'mechanics.thermoelastic3d', stress_free_temperature: '393 K', prescribed_temperature: {z0: '293 K'},
    supports: {left: 'roller', bottom: 'roller', z0: 'roller'}, material_axes: {ply_90: {axis_1: [0, 1, 0], axis_2: [-1, 0, 0]}}}},
  mesh: {element_size: '1 mm'}},
  moisture: {openphysics: '0.3', name: 'Compound on copper', geometry: stack([
    {name: 'frame', thickness: 0.5, material: 'copper'}, {name: 'mould', thickness: 1, material: 'compound'}], 2, 1.5),
  materials: {copper: {impermeable: true}, compound},
  physics: {m: {type: 'moisture.transient3d', initial_relative_humidity: '10 %', prescribed_relative_humidity: {z1: '85 %'}}},
  study: time('1 h'), mesh: {element_size: '0.25 mm'}},
};
DOCS.swelling = {...DOCS.moisture, name: 'Compound on copper, stress',
  materials: {copper: {impermeable: true, youngs_modulus: '120 GPa', poisson_ratio: 0.34},
    compound: {...compound, hygroscopic_expansion_coefficient: '2e-4 m^3/kg', youngs_modulus: '24 GPa', poisson_ratio: 0.3}},
  physics: {m: {type: 'mechanics.hygrothermal3d', initial_relative_humidity: '10 %', prescribed_relative_humidity: {z1: '85 %'},
    supports: {z0: 'fixed'}}}};
DOCS.long = {...DOCS.moisture, name: 'Many steps', study: time('100 s'), mesh: {element_size: '0.2 mm'}};

const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`);
};
/** simcase's own summary of a document, run in a process of its own. */
async function summaryOf(name) {
  const file = join(out, name + '.json');
  await writeFile(file, JSON.stringify(DOCS[name]));
  const done = spawnSync(process.env.PYTHON || 'python', ['-m', 'simcase', 'run', file, '-o', join(out, name + '-run')], {encoding: 'utf8'});
  if (done.status !== 0) throw new Error(done.stderr.slice(-400));
  return JSON.parse(await readFile(join(out, name + '-run', 'summary.json'), 'utf8'));
}
const shown = (v, digits) => String(Number(v.toPrecision(digits)));
const browser = await chromium.launch();
async function opened(name) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}}), errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', {name: name + '.json', mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(DOCS[name]))});
  await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 30000});
  return {page, errors};
}
async function run(page) {
  await page.click('#m3-run');
  await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 90000});
  await page.click('[data-m3-node="run:1"]');
  await page.waitForSelector('#m3-values');
}
const table = (page, id) => page.$$eval(`${id} tr`, rows => rows.map(r => [...r.children].map(c => c.textContent)));

async function check(name, letter, body) {
  const {page, errors} = await opened(name);
  let detail = {}, ok = false;
  try { ({ok, ...detail} = await body(page)); } catch (e) { detail = {error: String(e).slice(0, 400)}; }
  await page.screenshot({path: join(out, name + '.png')});
  record(letter, ok && errors.length === 0, {...detail, errors});
  await page.close();
}

await check('orthotropic', 'A', async page => {
  const s = await summaryOf('orthotropic');
  await page.click('[data-m3-node="mech:material"]');
  const fields = await page.$$eval('input', list => list.map(i => i.getAttribute('aria-label') || i.name || '').filter(n => /cfrp, [Eνα]/.test(n)));
  const words = await page.evaluate(() => document.body.innerText);
  const record = await page.inputValue('[data-m3-heat="rec"][data-m3-key="cfrp:youngs_modulus"]');
  await run(page);
  const rows = Object.fromEntries(await table(page, '#m3-values'));
  const want = Object.entries(s.maximum_von_mises_stress_by_region).map(([r, v]) => [`Largest von Mises stress, ${r}`, `${shown(v.value, 4)} Pa`]);
  const u = `${shown(s.maximum_displacement.value * 1e6, 3)} µm`;
  const note = await page.textContent('#m3-von-mises'), legends = [];
  for (const q of ['von_mises_stress', 'displacement_magnitude', 'temperature']) {
    await page.selectOption('#m3-quantity', q);
    legends.push(await page.getAttribute('.m3-colourbar', 'aria-label'));
  }
  const named = /^von Mises stress from .* Pa/.test(legends[0]) && /^Displacement .* m /.test(legends[1]) && /^Surface temperature from .* K/.test(legends[2]);
  return {ok: named && rows['Largest displacement |u|'].startsWith(u + ' at') && want.every(([k, v]) => rows[k] === v) &&
    /does not judge the failure/.test(note) && fields.length === 0 && record === '140 GPa, 10 GPa, 10 GPa' && /ply_90: turned 90° about z/.test(words), rows, want, u, note, fields, legends};
});
const humid = (s, rows) => {
  const last = s.moisture_mass.values.length - 1;
  const want = [['Absorbed mass, 7 d', `${shown(s.moisture_mass.values[last], 6)} kg`],
    ['Mean concentration at the last time, compound', `${shown(s.mean_moisture_concentration_by_region.compound.values[last], 6)} kg/m³`],
    ['Mean concentration at the last time, copper', 'takes up no moisture']];
  return {ok: want.every(([k, v]) => rows[k] === v), want};
};
await check('moisture', 'M', async page => {
  const s = await summaryOf('moisture');
  await run(page);
  const rows = Object.fromEntries(await table(page, '#m3-values')), found = humid(s, rows);
  return {...found, rows};
});
await check('swelling', 'H', async page => {
  const s = await summaryOf('swelling');
  await run(page);
  const rows = Object.fromEntries(await table(page, '#m3-values')), found = humid(s, rows);
  const times = (await table(page, '#m3-times')).slice(1);
  const want = ['0 s', '24 h', '4 d', '7 d'].map((t, k) => [t, shown(s.moisture_mass.values[k], 6), shown(s.maximum_displacement.values[k], 4),
    shown(s.maximum_von_mises_stress.values[k], 4)]);
  const got = times.map(r => [r[0], r[1], r[3], r[4]]);
  const entry = await page.inputValue('#m3-mode'), study = await page.textContent('[data-m3-node="study"]');
  await page.selectOption('#m3-mode', '2');
  await page.selectOption('#m3-quantity', 'relative_humidity');
  await page.waitForFunction(() => document.querySelector('#m3-times tr[aria-current="true"] th')?.textContent === '24 h');
  const quantity = await page.inputValue('#m3-quantity');
  return {ok: found.ok && JSON.stringify(got) === JSON.stringify(want) && entry === '4' && quantity === 'relative_humidity' && /Time dependent/.test(study), study, got, want, entry, rows};
});
await check('long', 'C', async page => {
  const replies = [];
  page.on('response', async a => { if (a.url().endsWith('/api/model3d/run')) replies.push((await a.json()).run); });
  await page.click('#m3-run');
  await page.waitForFunction(() => [...document.querySelectorAll('button')].some(b => /^Cancel/.test(b.textContent.trim()) && b.offsetParent), null, {timeout: 30000});
  let step = '';                                                           // Cancel in the solve, not in the mesh
  for (let k = 0; k < 200 && step !== 'solve'; k++) {
    step = replies.length ? (await (await page.request.get(`${base}/api/model3d/runs/${replies[0]}`)).json()).step : '';
    if (step !== 'solve') await page.waitForTimeout(50);
  }
  await page.waitForTimeout(3000);                                         // past the start of the solve process
  await page.locator('button:visible', {hasText: /^Cancel/}).first().click();
  await page.waitForFunction(() => /Run cancelled; nothing kept/.test(document.body.innerText), null, {timeout: 30000});
  const runs = await page.$$('[data-m3-node^="run:"]');
  await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 30000});
  const after = await (await page.request.get(`${base}/api/model3d/runs/${replies[0]}`)).json();
  return {ok: runs.length === 0 && step === 'solve' && after.status === 'cancelled' && after.step === 'solve' && !after.has_result, runs: runs.length, step, after};
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
