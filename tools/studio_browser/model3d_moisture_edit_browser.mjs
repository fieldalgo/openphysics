// Real-browser check of the 3D page's moisture inputs: a model made from the blank 3D model, run there, and the shown
// values against simcase's own run of the saved file.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and, as PYTHON (default
// python), an interpreter with simcase and meshloom's kernel. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8770 &
//   node tools/studio_browser/model3d_moisture_edit_browser.mjs http://127.0.0.1:8770 out-dir
// Checks, fixed before the implementation (E4, E5, E7, 2026-12-23), one model from first to last:
//  U  uptake: the blank model, a box, Moisture diffusion, its values; the advised step shows until a longest step is
//     given; one Undo and one Redo per edit; the run's masses are those of the saved file.
//  R  a refused value stays in its field with its reason, blocks Run, and Restore brings the last valid value back.
//  D  drying: the humidities exchanged; the page says so, the earlier run is no longer of the model, and the run's
//     masses are those of the saved file.
//  S  Swelling stress in its place keeps the exposure; supports and elastic values; the largest displacement and von
//     Mises stress are those of the saved file.
//  A  (F10) three diffusion coefficients along the material axes and a second exposed face: the page shows them, the
//     masses change and are those of the saved file.
//  E  every edit of the page is one Undo step, and Redo brings it back; after a reload the recovered model is the edited one.
// No page error and no console error. It writes report.json and screenshots to out-dir and exits non-zero on a failure.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8770';
const out = resolve(process.argv[3] || 'model3d-moisture-edit-browser');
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
const moist = async (key, value) => {
  const at = `[data-m3-heat="mo"][data-m3-key="${key}"]`;
  await page.fill(at, value); await page.press(at, 'Tab'); await settled();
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
  return (await table('#m3-times')).slice(1);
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
const masses = (rows, s) => JSON.stringify(rows.map(r => r[1])) === JSON.stringify(s.moisture_mass.values.map(v => shown(v, 6)));

await page.goto(base + '/workspace?card=blank-3d&fresh=1');
await page.waitForSelector('[data-m3-node="geometry"]');

await check('U', async () => {
  await node('geometry'); await page.click('[data-m3-add="box"]'); await settled();
  for (const [axis, to] of [['x', 2], ['y', 2], ['z', 1]]) {
    await node('feature:0'); await field('field', `features[0].${axis}min`, '0'); await field('field', `features[0].${axis}max`, String(to));
    await node('domain'); await field('field', `domain.${axis}min`, '0'); await field('field', `domain.${axis}max`, String(to));
  }
  await node('mesh'); await field('field', 'mesh.element_size', '0.25 mm');
  await node('heat'); await page.click('[data-m3-wave="moisture.transient3d"]'); await settled();
  await moist('initial', '10 %');
  await page.fill('[data-m3-moisture-humidity] [name="name"]', 'z1'); await page.fill('[data-m3-moisture-humidity] [name="value"]', '85 %');
  await page.click('[data-m3-moisture-humidity] button'); await settled();
  const words = await page.textContent('[data-m3-exposure="z1"]');
  await node('wave:material');
  await moist('mat:Solid:diffusion_coefficient', '1e-12 m^2/s'); await moist('mat:Solid:saturated_moisture_concentration', '4 kg/m^3');
  await node('study'); await page.fill('[data-m3-moisture-list] [name="list"]', '0, 24, 96 h, 7 d');
  await page.click('[data-m3-moisture-list] button'); await settled();
  await page.waitForSelector('[data-m3-moisture-warning]', {timeout: 10000});
  const advice = await page.textContent('[data-m3-moisture-warning]');
  await moist('step', '1 h');
  await page.waitForFunction(() => !document.querySelector('[data-m3-moisture-warning]'), null, {timeout: 10000});
  // one Undo step per edit, back and forth
  const after = await label('wave:study');
  await page.click('#undo-edit'); await settled(); const undone = await label('wave:study');
  await page.click('#redo-edit'); await settled(); const redone = await label('wave:study');
  const rows = await run(1), {doc, summary} = await saved('uptake');
  return {ok: /takes up moisture/.test(words) && /W-STEP-UNBOUNDED.*maximum_step of about/.test(advice) && /longest step 1 h/.test(after) && /no maximum_step/.test(undone) &&
    redone === after && masses(rows, summary) && rows.length === 4, words, advice, after, undone, rows, doc};
});
await check('R', async () => {
  await node('wave:humidity:z1'); await moist('humidity:z1', '120 %');
  const at = '[data-m3-heat="mo"][data-m3-key="humidity:z1"]', kept = await page.inputValue(at), invalid = await page.getAttribute(at, 'aria-invalid');
  const said = await page.textContent('#m3h-mo-humidity-z1-note'), tree = await label('wave:humidity:z1');
  await page.click('[data-m3-restore="mo:humidity:z1"]'); await settled();
  const back = await page.inputValue(at);
  return {ok: kept === '120 %' && invalid === 'true' && /from 0 % to 100 %/.test(said) && /85 %/.test(tree) && back === '85 %', kept, said, tree, back};
});
await check('D', async () => {
  await node('study'); const before = await page.textContent('#m3-study-why');
  await node('wave'); await moist('initial', '85 %'); await moist('humidity:z1', '10 %');
  const words = await page.textContent('[data-m3-exposure="z1"]');
  await node('study'); const why = await page.textContent('#m3-study-why');
  const rows = await run(2), {summary} = await saved('drying');
  const m = summary.moisture_mass.values;
  return {ok: /z1: dries/.test(words) && /Run 1/.test(before) && !/Run 1/.test(why) && masses(rows, summary) && m.at(-1) < m[0], words, before, why, rows};
});
await check('S', async () => {
  await node('wave'); await page.click('[data-m3-wave="mechanics.hygrothermal3d"]'); await settled();
  const humidity = await page.inputValue('[data-m3-heat="mo"][data-m3-key="humidity:z1"]');
  await page.click('[data-m3-moisture-support] button'); await settled();
  await node('wave:material');
  for (const [k, v] of [['hygroscopic_expansion_coefficient', '2e-4 m^3/kg'], ['youngs_modulus', '24 GPa'], ['poisson_ratio', '0.3']]) await moist(`mat:Solid:${k}`, v);
  const rows = await run(3), {summary} = await saved('swelling');
  const want = summary.maximum_displacement.values.map((u, k) => [shown(u, 4), shown(summary.maximum_von_mises_stress.values[k], 4)]);
  return {ok: humidity === '10 %' && masses(rows, summary) && JSON.stringify(rows.map(r => [r[3], r[4]])) === JSON.stringify(want), rows, want};
});
await check('A', async () => {
  await node('run:3'); const before = (await table('#m3-times')).slice(1);
  await node('wave:material'); await moist('mat:Solid:diffusion_coefficient', '4e-12, 2e-12, 1e-12 m^2/s');
  const field = await page.inputValue('[data-m3-heat="mo"][data-m3-key="mat:Solid:diffusion_coefficient"]'), tree = await label('wave:material');
  await node('wave'); await page.fill('[data-m3-moisture-humidity] [name="name"]', 'x1'); await page.fill('[data-m3-moisture-humidity] [name="value"]', '10 %');
  await page.click('[data-m3-moisture-humidity] button'); await settled();
  const rows = await run(4), {doc, summary} = await saved('anisotropic');
  return {ok: field === '4e-12 m^2/s, 2e-12 m^2/s, 1e-12 m^2/s' && /D \(4e-12 m\^2\/s, 2e-12/.test(tree) && doc.materials.Solid.diffusion_coefficient.length === 3 &&
    masses(rows, summary) && rows.at(-1)[1] !== before.at(-1)[1], field, tree, rows, before};
});
await check('E', async () => {
  const tree = () => page.$$eval('[data-m3-node]', list => list.filter(b => !/^(run:|results|mesh)/.test(b.dataset.m3Node)).map(b => b.textContent).join('\n'));
  const edit = (at, key, value) => async () => { await node(at); await moist(key, value); };
  const form = (name, values) => async () => {
    await node(name === 'times' || name === 'list' ? 'study' : 'wave');
    for (const [k, v] of Object.entries(values)) await (k === 'kind' ? page.selectOption : page.fill).call(page, `[data-m3-moisture-${name}] [name="${k}"]`, v);
    await page.click(`[data-m3-moisture-${name}] button`); await settled();
  };
  const edits = {initial: edit('wave', 'initial', '70 %'), humidity: edit('wave', 'humidity:z1', '20 %'), sfrh: edit('wave', 'sfrh', '30 %'), order: edit('wave', 'order', '2'),
    diffusion: edit('wave:material', 'mat:Solid:diffusion_coefficient', '2e-12 m^2/s'), saturated: edit('wave:material', 'mat:Solid:saturated_moisture_concentration', '5 kg/m^3'),
    swelling: edit('wave:material', 'mat:Solid:hygroscopic_expansion_coefficient', '1e-4 m^3/kg'), youngs: edit('wave:material', 'mat:Solid:youngs_modulus', '20 GPa'),
    poisson: edit('wave:material', 'mat:Solid:poisson_ratio', '0.25'), step: edit('study', 'step', '2 h'), support: edit('wave:support:z0', 'support:z0', 'roller'),
    add_humidity: form('humidity', {name: 'y1', value: '50 %'}), add_support: form('support', {name: 'x0', kind: 'roller'}),
    temperatures: form('temperatures', {temperature: '358 K', stress_free: '448 K'}), range: form('times', {from: '0 h', to: '48 h', steps: '4'}), list: form('list', {list: '0, 5, 50 h'}),
    impermeable: async () => { await node('wave:material'); await page.click('[data-m3-moisture-impermeable="Solid"]'); await settled(); },
    unhumidity: async () => { await node('wave:humidity:z1'); await page.click('[data-m3-moisture-remove]'); await settled(); },
    without_stress: async () => { await node('wave'); await page.click('[data-m3-wave="moisture.transient3d"]'); await settled(); },
    remove: async () => { await node('wave'); await page.click('[data-m3-wave="remove"]'); await settled(); }};
  const wrong = [];
  for (const [name, make] of Object.entries(edits)) {
    const before = await tree(); await make(); const after = await tree();
    await page.click('#undo-edit'); await settled(); const undone = await tree();
    await page.click('#redo-edit'); await settled(); const redone = await tree();
    await page.click('#undo-edit'); await settled();
    if (after === before || undone !== before || redone !== after || await tree() !== before) wrong.push(name);
  }
  // recovery: a tab of its own kind (a fresh card keeps no copy), the saved file opened and edited there
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', join(out, 'swelling.json')); await page.waitForSelector('[data-m3-node="wave"]'); await settled();
  await edits.humidity(); await page.waitForTimeout(2500);                          // the copy is written after a pause
  const last = await tree();
  await page.goto(base + '/workspace');
  await page.waitForFunction(() => document.querySelector('#recover-model3d')?.disabled === false, null, {timeout: 10000});
  await page.$eval('#recover-model3d', b => b.click()); await page.waitForSelector('[data-m3-node="wave"]'); await settled();
  const back = await tree();
  return {ok: !wrong.length && back === last && /20 %/.test(back), edits: Object.keys(edits).length, wrong, last, back};
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
