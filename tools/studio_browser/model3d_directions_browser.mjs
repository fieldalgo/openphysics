// Real-browser check of the 3D page's material axes, orthotropic materials and conductivities of three values: a cross-ply
// laminate made from the blank 3D model, run there, and the shown values against simcase's own run of the saved file.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and, as PYTHON (default
// python), an interpreter with simcase and meshloom's kernel. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8770 &
//   node tools/studio_browser/model3d_directions_browser.mjs http://127.0.0.1:8770 out-dir
// Checks, fixed before the implementation (H5, H6, 2026-12-23), one model from first to last:
//  L  two plies of one material, isotropic first, made orthotropic; the upper one turned by 90 degrees; three conductivities:
//     the largest displacement and von Mises stress are those of the saved file.
//  R  a list of two values stays in its field with its reason and Restore brings the last one back; Poisson ratios that no
//     solid has with these moduli are refused in the reader's words on the page.
//  H  without Solid mechanics: the elastic values go, the conductivities and their axes stay; the heat rates and the
//     extreme temperatures are those of the saved file, and differ once the axes are deleted.
//  M  an orthotropic Structure whose physics is removed: a fixed temperature is refused, Materials makes the material isotropic, and then it is taken.
//  E  every edit is one Undo step, and Redo brings it back; after a reload the recovered model is the edited one.
// No page error and no console error. It writes report.json and screenshots to out-dir and exits non-zero on a failure.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8770';
const out = resolve(process.argv[3] || 'model3d-directions-browser');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const browser = await chromium.launch();
const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true}), errors = [];
page.on('pageerror', e => errors.push(String(e)));
page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });

const node = key => page.click(`[data-m3-node="${key}"]`);
const label = key => page.textContent(`[data-m3-node="${key}"]`);
const settled = () => page.waitForTimeout(700);                                  // the check answers after an edit
async function field(kind, key, value) {
  const at = `[data-m3-${kind}="${key}"]`;
  await page.fill(at, value); await page.press(at, 'Enter'); await settled();
}
const put = async (kind, key, value) => {
  const at = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(at, value); await page.press(at, 'Tab'); await settled();
};
const submit = async (form, values) => {
  for (const [k, v] of Object.entries(values)) {
    const at = page.locator(`${form} [name="${k}"]`);
    if (await at.evaluate(x => x.tagName) === 'SELECT') await at.selectOption(v); else await at.fill(v);
  }
  await page.locator(`${form} button[type="submit"]`).click(); await settled();
};
const shown = (v, digits) => String(Number(v.toPrecision(digits)));
const table = id => page.$$eval(`${id} tr`, rows => rows.map(r => [...r.children].map(c => c.textContent)));
/** The model as File > Save writes it, and simcase's summary of its document. */
async function saved(name) {
  await page.click('#save-session');
  const button = page.locator('#save-name-download:visible, #download-again-confirm:visible');
  const [download] = await Promise.all([page.waitForEvent('download'), button.click()]);
  await download.saveAs(join(out, `${name}.session.json`));
  const doc = JSON.parse(await readFile(join(out, `${name}.session.json`), 'utf8')).models[0].session.document, file = join(out, `${name}.json`);
  await writeFile(file, JSON.stringify(doc, null, 1));
  const done = spawnSync(process.env.PYTHON || 'python', ['-m', 'simcase', 'run', file, '-o', join(out, name + '-run')], {encoding: 'utf8'});
  if (done.status !== 0) throw new Error(done.stderr.slice(-400));
  return {doc, summary: JSON.parse(await readFile(join(out, name + '-run', 'summary.json'), 'utf8'))};
}
async function run(n) {
  await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 30000});
  await page.click('#m3-run');
  await page.waitForSelector(`[data-m3-node="run:${n}"]`, {timeout: 90000});
  await node(`run:${n}`); await page.waitForSelector('#m3-values');
  return Object.fromEntries(await table('#m3-values'));
}
async function check(letter, body) {
  const before = errors.length;
  let detail = {}, ok = false;
  try { ({ok, ...detail} = await body()); } catch (e) { detail = {error: String(e).slice(0, 500)}; }
  await page.screenshot({path: join(out, letter + '.png')});
  ok = ok && errors.length === before;
  report.checks[letter] = {ok, ...detail, errors: errors.slice(before)}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${letter}${ok ? '' : ' ' + JSON.stringify(report.checks[letter])}`);
}

await page.goto(base + '/workspace?card=blank-3d&fresh=1');
await page.waitForSelector('[data-m3-node="geometry"]');
const RECORD = {youngs_modulus: '140, 10, 10 GPa', poisson_ratio: '0.3, 0.3, 0.45', shear_modulus: '5, 5, 3.4 GPa', linear_expansion_coefficient: '0.5, 30, 30 ppm/K'};
let regions;

await check('L', async () => {
  for (const k of [0, 1]) {
    await node('geometry'); await page.click('[data-m3-add="box"]'); await settled(); await node(`feature:${k}`);
    for (const [axis, from, to] of [['x', 0, 4], ['y', 0, 2], ['z', k / 2, (k + 1) / 2]]) {
      await field('field', `features[${k}].${axis}max`, String(to)); await field('field', `features[${k}].${axis}min`, String(from));
    }
  }
  await node('domain');
  for (const [axis, to] of [['x', 4], ['y', 2], ['z', 1]]) { await field('field', `domain.${axis}min`, '0'); await field('field', `domain.${axis}max`, String(to)); }
  await node('mesh'); await field('field', 'mesh.element_size', '0.5 mm');
  await node('heat'); await submit('[data-m3-add-fixed]', {name: 'x0', value: '300'}); await node('heat'); await submit('[data-m3-add-fixed]', {name: 'x1', value: '350'});
  await node('heat'); await page.click('[data-m3-mechanics="add"]'); await settled(); await submit('[data-m3-add-support]', {name: 'x0', kind: 'fixed'});
  await node('heat:k'); const material = await page.getAttribute('[data-m3-heat="k"]', 'data-m3-key'); await put('k', material, '5, .7, .7 W/(m K)');
  const k = await page.inputValue('[data-m3-heat="k"]');
  await node('mech:material'); await put('E', material, '10 GPa'); await put('nu', material, '0.3');
  await page.click(`[data-m3-orthotropic="${material}"]`); await settled();
  const start = await page.inputValue(`[data-m3-heat="rec"][data-m3-key="${material}:shear_modulus"]`);
  for (const [key, value] of Object.entries(RECORD)) await put('rec', `${material}:${key}`, value);
  regions = await page.$$eval('[data-m3-turn] option', list => list.map(o => o.value));
  await submit('[data-m3-turn]', {region: regions[1], angle: '90'});
  const row = await label('mech:material'), rows = await run(1), {doc, summary} = await saved('laminate');
  const largest = Object.entries(summary.maximum_von_mises_stress_by_region).map(([r, v]) => [`Largest von Mises stress, ${r}`, `${shown(v.value, 4)} Pa`]);
  const e = Object.values(doc.physics)[0];
  return {ok: k === '5 W/(m K), 0.7 W/(m K), 0.7 W/(m K)' && start.split(', ').every(g => g.endsWith(' GPa') && Math.abs(parseFloat(g) - 10 / 2.6) < 1e-12) &&
    regions.length === 2 && row.includes(`${regions[1]} turned 90° about z`) && JSON.stringify(e.material_axes) === JSON.stringify({[regions[1]]: {axis_1: [0, 1, 0], axis_2: [-1, 0, 0]}}) &&
    largest.length === 2 && largest.every(([r, v]) => rows[r] === v) && rows['Largest displacement |u|'].startsWith(`${shown(summary.maximum_displacement.value * 1e6, 3)} µm at`),
    k, start, regions, row, rows, largest, u: summary.maximum_displacement};
});
await check('R', async () => {
  await node('mech:material'); const at = '[data-m3-heat="rec"][data-m3-key$=":youngs_modulus"]', key = await page.getAttribute(at, 'data-m3-key'), before = await page.inputValue(at);
  await put('rec', key, '140, 10 GPa');
  const kept = await page.inputValue(at), invalid = await page.getAttribute(at, 'aria-invalid'), body = await page.evaluate(() => document.body.innerText);
  await page.click(`[data-m3-restore="rec:${key}"]`); await settled(); const back = await page.inputValue(at);
  await put('rec', key.replace('youngs_modulus', 'poisson_ratio'), '0.3, 0.3, 1.01');
  await page.click('#inspector h3');                                              // beside the fields it is said once the field Tab went on to is left
  await page.waitForSelector('.m3-refused', {timeout: 10000}); const words = await page.textContent('.m3-refused');
  await page.click('#undo-edit'); await settled(); await page.waitForFunction(() => !document.querySelector('.m3-refused'), null, {timeout: 10000});
  return {ok: kept === '140, 10 GPa' && invalid === 'true' && /three values, such as/.test(body) && back === before && /nu23/.test(words), kept, back, words};
});
await check('H', async () => {
  await node('mech'); await page.click('[data-m3-mechanics="remove"]'); await settled();
  const notice = await page.evaluate(() => document.body.innerText), row = await label('heat:k');
  const same = (rows, s) => {
    const rates = Object.entries(s.reaction_heat_rate_by_boundary).map(([b, v]) => shown(v.value, 6)), text = Object.values(rows).join(' | ');
    return rates.length === 2 && rates.every(v => text.includes(v));
  };
  const rows = await run(2), first = await saved('heat'), e = Object.values(first.doc.physics)[0];
  await node('heat:k'); await page.click('[data-m3-axes-remove]'); await settled();
  const plain = await run(3), second = await saved('heat-plain');
  return {ok: /Orthotropic values removed/.test(notice) && /along the material axes.*turned 90° about z/.test(row) && e.type === 'thermal.steady3d' && Object.keys(e.material_axes)[0] === regions[1] &&
    Object.values(first.doc.materials).every(m => m.orthotropic === undefined) && same(rows, first.summary) && same(plain, second.summary) &&
    JSON.stringify(rows) !== JSON.stringify(plain), row, rows, plain, want: first.summary.reaction_heat_rate_by_boundary};
});
await check('M', async () => {
  const doc = JSON.parse(await readFile(join(out, 'laminate.json'), 'utf8')), file = join(out, 'elastic.json');
  doc.physics = {solid: {type: 'mechanics.elasticity3d', supports: {x0: 'fixed'}, traction: {x1: ['1 MPa', '0 MPa', '0 MPa']}}};
  for (const m of Object.values(doc.materials)) delete m.thermal_conductivity;
  await writeFile(file, JSON.stringify(doc));
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', file); await page.waitForSelector('[data-m3-node="solid"]'); await settled();
  await node('solid'); await page.click('[data-m3-solid="remove"]'); await settled();
  const heat = async () => { await node('heat'); await submit('[data-m3-add-fixed]', {name: 'x0', value: '300'}); return page.evaluate(() => document.body.innerText); };
  const words = (await heat()).match(/orthotropic is read by[^\n]*/)?.[0] ?? '', before = await label('heat');
  await node('materials'); await put('k', 'Solid', '2'); const on = await page.isChecked('[data-m3-orthotropic]');
  await page.click('[data-m3-orthotropic]'); await settled(); const gone = await page.$('[data-m3-orthotropic]') === null;
  await heat();
  await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 30000});
  return {ok: words !== '' && /not set/.test(before) && on && gone, words, before};
});
await check('E', async () => {
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', join(out, 'laminate.json')); await page.waitForSelector('[data-m3-node="mech"]'); await settled();
  const tree = async () => { await node('mech:material'); return page.$$eval('[data-m3-node]', list => list.filter(b => !/^(run:|results|mesh)/.test(b.dataset.m3Node)).map(b => b.textContent).join('\n') +
    '\n' + [...document.querySelectorAll('[data-m3-heat], [data-m3-axes] input, [data-m3-orthotropic]')].map(i => i.type === 'checkbox' ? i.checked : i.value).join('\n')); };
  const material = (await page.getAttribute('[data-m3-node="mech:material"]', 'data-m3-node')) && (await node('mech:material'), await page.getAttribute('[data-m3-orthotropic]', 'data-m3-orthotropic'));
  const rec = (key, value) => async () => { await node('mech:material'); await put('rec', `${material}:${key}`, value); };
  const edits = {E: rec('youngs_modulus', '130, 9, 9 GPa'), nu: rec('poisson_ratio', '0.2, 0.2, 0.4'), G: rec('shear_modulus', '4, 4, 3 GPa'), alpha: rec('linear_expansion_coefficient', '1, 20, 20 ppm/K'),
    turn: async () => { await node('mech:material'); await submit('[data-m3-turn]', {region: regions[0], angle: '30'}); },
    axes: async () => { await node('mech:material'); await submit(`[data-m3-axes="${regions[1]}"]`, {axis_1: '1, 1, 0', axis_2: '-1, 1, 0'}); },
    remove: async () => { await node('mech:material'); await page.click(`[data-m3-axes-remove="${regions[1]}"]`); await settled(); },
    isotropic: async () => { await node('mech:material'); await page.click('[data-m3-orthotropic]'); await settled(); },
    k: async () => { await node('heat:k'); await put('k', material, '3, 2, 1'); }};
  const wrong = [];
  for (const [name, make] of Object.entries(edits)) {
    const k = async () => { await node('heat:k'); return page.inputValue('[data-m3-heat="k"]'); }, all = async () => await tree() + await k();
    const before = await all(); await make(); const after = await all();
    await page.click('#undo-edit'); await settled(); const undone = await all();
    await page.click('#redo-edit'); await settled(); const redone = await all();
    await page.click('#undo-edit'); await settled();
    if (after === before || undone !== before || redone !== after || await all() !== before) wrong.push(name);
  }
  await edits.axes(); await page.waitForTimeout(2500);                              // the copy is written after a pause
  const last = await tree();
  await page.goto(base + '/workspace');
  await page.waitForFunction(() => document.querySelector('#recover-model3d')?.disabled === false, null, {timeout: 10000});
  await page.$eval('#recover-model3d', b => b.click()); await page.waitForSelector('[data-m3-node="mech"]'); await settled();
  const back = await tree();
  return {ok: !wrong.length && back === last && /turned 45° about z/.test(back), edits: Object.keys(edits).length, wrong, last, back};
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
