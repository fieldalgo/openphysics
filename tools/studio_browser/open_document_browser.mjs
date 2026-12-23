// Real-browser check of File › Open for bare JSON documents in the workspace: each opens on the page that runs its
// type, runs there, and a document Studio does not run says so.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository
// root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   node tools/studio_browser/open_document_browser.mjs http://127.0.0.1:8769 out-dir
// Checks, fixed before the change was measured:
//  D   the six 3D structural kinds, and a flow, a plate, a transient eddy-current and a steady heat region document:
//      opened through the file input from the start page, the notice names the file, Run ends with one run of the
//      document's type, no page error and no console error. The 3D cases need no meshloom (one layers stack).
//  V   the cantilever's largest displacement on the 3D page is the runner's, 1.10694e-4 m, in the page's three
//      digits: 0.111 mm. (First written for six digits, which the page does not show.)
//  N   the thermo-mechanical document's entry "load" is renamed heat, and the notice says so.
//  U   a linear buckling document opens without an error, is not runnable and names simcase run.
//  K   a document with a duplicate key is refused in the reader's words and nothing replaces the start page.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8769';
const out = process.argv[3] || 'open-document-browser';
const examples = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
const example = async name => readFile(join(examples, name + '.json'), 'utf8');
await mkdir(out, {recursive: true});

const steel = {youngs_modulus: '200 GPa', poisson_ratio: 0.3, mass_density: '7850 kg/m^3',
  thermal_conductivity: '45 W/(m K)', linear_expansion_coefficient: '12 ppm/K'};
const beam = entry => JSON.stringify({openphysics: '0.3', name: 'Steel cantilever',
  geometry: {version: 1, components: {beam: {dimension: '3d', length_unit: 'mm',
    domain: {xmin: 0, xmax: 100, ymin: 0, ymax: 10, zmin: 0, zmax: 10}, background: {material: null},
    features: [{name: 'stack', type: 'layers', z0: 0, layers: [{name: 'body', thickness: 10, material: 'steel'}]}]}}},
  materials: {steel}, physics: {load: entry}, mesh: {element_size: '5 mm'}});
const CASES = [
  {name: 'elasticity3d', page: '3d', text: beam({type: 'mechanics.elasticity3d', supports: {left: 'fixed'},
    traction: {right: ['0 MPa', '0 MPa', '-1 MPa']}})},
  {name: 'modes3d', page: '3d', text: beam({type: 'mechanics.modes3d', supports: {left: 'fixed'}, mode_count: 2})},
  {name: 'thermoelastic3d', page: '3d', text: beam({type: 'mechanics.thermoelastic3d', supports: {left: 'fixed'},
    prescribed_temperature: {left: '300 K', right: '350 K'}, stress_free_temperature: '300 K'})},
  {name: 'plasticity3d', page: '3d', text: await example('plasticity_bar_cycle')},
  {name: 'hyperelasticity3d', page: '3d', text: await example('hyperelastic_block_stretch')},
  {name: 'contact3d', page: '3d', text: await example('contact_sphere_on_block')},
  {name: 'flow2d', page: '2d', text: await example('flow_channel_post')},
  {name: 'plate2d', page: '2d', text: await example('plate_mindlin_square')},
  {name: 'transient-eddy2d', page: '2d', text: await example('transient_eddy_busbar_pair')},
  {name: 'heat-regions2d', page: 'multiphysics', text: await example('layered_wall')},
];
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`);
};
const browser = await chromium.launch();
const body = page => page.evaluate(() => document.body.innerText);

async function opened(name, text) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}}), errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', {name: name + '.json', mimeType: 'application/json', buffer: Buffer.from(text)});
  await page.waitForFunction(file => document.body.innerText.includes(`Opened model file ${file}`) ||
    /Session open failed/.test(document.body.innerText), name + '.json', {timeout: 30000});
  return {page, errors};
}

for (const c of CASES) {
  const {page, errors} = await opened(c.name, c.text), type = Object.values(JSON.parse(c.text).physics)[0].type;
  let detail = {};
  try {
    const first = await body(page);
    if (c.name === 'thermoelastic3d') record('N', first.includes('Its physics entry load is named heat here.'), {});
    const run = c.page === '3d' ? page.locator('#m3-run') : page.locator('button:visible', {hasText: /^Run( study)?$/}).first();
    await page.waitForFunction(() => [...document.querySelectorAll('button')].some(b =>
      /^Run( study)?$/.test(b.textContent.trim()) && b.offsetParent && !b.disabled), null, {timeout: 30000});
    await run.click();
    if (c.page === '3d') await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 60000});
    else await page.waitForFunction(() => /\bRun 1\b/.test(document.body.innerText) && !/Running…/.test(document.body.innerText),
      null, {timeout: 60000});
    if (c.name === 'elasticity3d') {
      await page.click('[data-m3-node="run:1"]');
      const shown = await body(page);
      record('V', /Largest displacement \|u\|\s+0\.111 mm at/.test(shown),
        {lines: shown.split('\n').filter(l => /displacement/i.test(l)).slice(0, 6)});
    }
  } catch (e) { detail = {error: String(e).slice(0, 300), messages: (await body(page)).split('\n').filter(l => /fail|refus|error/i.test(l)).slice(0, 5)}; }
  await page.screenshot({path: join(out, c.name + '.png')});
  record('D ' + c.name, !detail.error && errors.length === 0, {type, errors, ...detail});
  await page.close();
}
{
  const {page, errors} = await opened('buckling', await example('buckling_column'));
  await page.waitForFunction(() => /does not run mechanics\.buckling3d documents/.test(document.body.innerText), null, {timeout: 30000}).catch(() => {});
  const text = await body(page);
  record('U', errors.length === 0 && text.includes('This workspace does not run mechanics.buckling3d documents. Run it with simcase run.'), {errors});
  await page.screenshot({path: join(out, 'buckling.png')});
  await page.close();
}
{
  const {page, errors} = await opened('twice', beam({type: 'mechanics.elasticity3d', supports: {left: 'fixed'}}).replace('"mesh":', '"mesh":{"element_size":"5 mm"},"mesh":'));
  const text = await body(page);
  record('K', errors.length === 0 && /Session open failed: .*mesh/.test(text) && text.includes('Choose a starting model'), {errors});
  await page.close();
}
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
