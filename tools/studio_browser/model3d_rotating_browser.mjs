// Real-browser check of the 3D page's spinning component (mechanics.rotating_modes3d): documents opened with File › Open,
// edited, run, cancelled, saved and opened again, with the shown values against simcase's own run of the same file.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and, as PYTHON (default
// python), an interpreter with simcase. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8770 &
//   node tools/studio_browser/model3d_rotating_browser.mjs http://127.0.0.1:8770 out-dir
// Set OPENBLAS_NUM_THREADS=1 for both: a growth rate that is zero to rounding is compared to six figures too.
// Checks, fixed before the implementation (2026-12-23), at 1440 x 900, 1280 x 800 and 390 x 844:
//  A  the rotor example: tables and critical speeds are the summary's to six digits; complete and green; the stationary frame, a
//     speed, a mode and a phase can be chosen by keyboard; a shape of another speed is not left standing; save, open.
//  B  results and refusals belong to the document that started the run: an edit while it runs, a refusal that the solve
//     finds, a refused start, a cancel followed by a new run, and the way back to the first inputs.
//  C  a run that ends with something to check, or does not end, is neither called complete nor drawn green.
//  D  Cancel in the solve, and a run over Studio's limits, which names the command line.
//  K  the Korean page. No page error, console error or policy violation, and no sideways overflow, in any of them.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8770';
const out = resolve(process.argv[3] || 'model3d-rotating-browser');
await mkdir(out, {recursive: true});
const example = JSON.parse(await readFile('examples/simcase/rotating_overhung_rotor.json', 'utf8'));
const blade = JSON.parse(await readFile('examples/simcase/rotating_blade_oblique.json', 'utf8'));
const edited = (doc, entry, size) => {
  const d = structuredClone(doc), p = Object.values(d.physics)[0];
  for (const [k, v] of Object.entries(entry)) if (v === null) delete p[k]; else p[k] = v;
  if (size) d.mesh.element_size = size;
  return d;
};
const fast = {element_order: 1, critical_speed_count: null, mode_shape_speed: null};
const flat = edited(example, {...fast, element_order: 2, axisymmetric_rotor: null, position: ['5 mm', '6 mm', '0 mm'], angular_velocity: {unit: 'rpm', values: [0, 55000]}}, '5 mm');
flat.geometry.components.rotor.domain.ymax = 12;                          // 10 x 12 mm: unstable between its critical speeds
const DOCS = {
  rotor: example, quick: edited(example, fast, '5 mm'), unstable: flat, bent: edited(blade, {...fast, static_deformation: 'small'}, '10 mm'),
  // the solve finds fewer critical speeds than asked
  refused: edited(example, {element_order: 1, axisymmetric_rotor: null, rotation_axis: [0, 1, 0], critical_speed_count: 20, mode_shape_speed: null}, '5 mm'),
  slow: edited(example, {mode_shape_speed: null, angular_velocity: {unit: 'rpm', values: Array.from({length: 100}, (_, k) => 100 * k)}}),
  heavy: edited(example, {mode_shape_speed: null, angular_velocity: {unit: 'rpm', values: Array.from({length: 100}, (_, k) => 100 * k)}}, '2.5 mm'),
};
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail).slice(0, 1500)}`);
};
async function summaryOf(name) {
  const file = join(out, name + '.json');
  await writeFile(file, JSON.stringify(DOCS[name]));
  const done = spawnSync(process.env.PYTHON || 'python', ['-m', 'simcase', 'run', file, '-o', join(out, `${name}-run-${Date.now()}`)], {encoding: 'utf8'});
  if (done.status !== 0) throw new Error(done.stderr.slice(-400));
  return JSON.parse(await readFile(join(/results written to (\S+?)\/? /.exec(done.stdout)[1], 'summary.json'), 'utf8'));
}
const six = v => String(Number(v.toPrecision(6)));
const browser = await chromium.launch();
const SIZES = {desktop: {width: 1440, height: 900}, laptop: {width: 1280, height: 800}, phone: {width: 390, height: 844}};
async function opened(doc, size = 'desktop', query = '') {
  const page = await browser.newPage({viewport: SIZES[size]}), errors = [];
  await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker; });
  page.on('pageerror', e => errors.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('dialog', d => d.accept());
  await page.goto(base + '/workspace' + query);
  await page.waitForSelector('[data-template="physics2d"]');
  await open(page, doc);
  return {page, errors};
}
const open = async (page, doc, ready = true) => {
  await page.setInputFiles('#session-file', {name: 'document.json', mimeType: 'application/json', buffer: Buffer.from(typeof doc === 'string' ? doc : JSON.stringify(doc))});
  if (ready) await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 30000});
};
const state = page => page.evaluate(() => {
  const line = document.querySelector('[data-run-state]'), step = document.querySelector('#m3-run-steps li:last-child');
  return {state: line?.dataset.runState ?? null, words: line?.textContent ?? null, colour: line ? getComputedStyle(line).color : null, step: step ? getComputedStyle(step).color : null,
    checks: [...document.querySelectorAll('[data-run-attention] li')].map(x => x.textContent), wide: document.documentElement.scrollWidth - innerWidth};
});
/** Whether a colour reads as green: green well over both others. */
const green = c => { const m = /(\d+), (\d+), (\d+)/.exec(c || ''); return !!m && +m[2] > +m[1] + 15 && +m[2] > +m[3] + 15; };
const waitRun = (page, n = 1) => page.waitForSelector(`[data-m3-node="run:${n}"]`, {timeout: 90000});
const click = async (page, node) => { await page.evaluate(k => document.querySelector(`[data-m3-node="${k}"]`).click(), node); };
const table = (page, id) => page.$$eval(`${id} tbody tr`, rows => rows.map(r => [...r.children].map(c => c.textContent)));
const messages = page => page.$$eval('.mp-message > p', p => p.map(x => x.textContent));
async function check(name, doc, options, body) {
  const {page, errors} = await opened(doc, options.size, options.query);
  let detail = {}, ok = false;
  try { ({ok, ...detail} = await body(page)); } catch (e) { detail = {error: String(e).slice(0, 600)}; }
  await page.screenshot({path: join(out, name + '.png'), fullPage: true});
  const wide = await page.evaluate(() => document.documentElement.scrollWidth - innerWidth);
  if (options.expected) for (let i = errors.length - 1; i >= 0; i--) if (options.expected.test(errors[i])) errors.splice(i, 1);     // the reply that the check itself makes
  record(name, ok && errors.length === 0 && wide <= 0, {...detail, errors, wide});
  await page.close();
}

const summary = await summaryOf('rotor');
for (const size of Object.keys(SIZES)) await check(`A-${size}`, DOCS.rotor, {size}, async page => {
  await page.click('#m3-run'); await waitRun(page); await click(page, 'run:1');
  await page.waitForSelector('#rk-modes');
  const s = await state(page), critical = await table(page, '#rk-critical'), wrong = [];
  summary.critical_speeds.forEach((c, i) => { if (critical[i][1] !== `${six(c.critical_angular_velocity.value * 30 / Math.PI)} rpm`) wrong.push(critical[i]); });
  for (let k = 0; k < summary.speeds.length; k++) {                        // by keyboard: the select keeps the focus
    await page.focus('#rk-speed'); await page.selectOption('#rk-speed', String(k));
    const rows = await table(page, '#rk-modes');
    summary.speeds[k].modes.forEach((m, j) => {
      const seen = m.stationary_frame, want = [String(j + 1), `${six(m.frequency.value)} Hz`, `${six(m.growth_rate.value)} 1/s`, null, seen ? `${six(seen.frequency.value)} Hz, ${seen.direction}` : '—', 'yes'];
      want.forEach((w, c) => { if (w !== null && rows[j][c] !== w) wrong.push([k, j, c, rows[j][c], w]); });
    });
  }
  const elsewhere = [await page.textContent('#rk-shape-words'), await page.textContent('#m3-frame-why'), await page.$('#rk-phase') === null];
  await page.selectOption('#rk-speed', '2');
  await page.focus('#rk-phase'); await page.keyboard.press('ArrowDown'); await page.keyboard.press('ArrowDown');
  await page.waitForFunction(() => /phase 30°/.test(document.querySelector('#rk-shape-words').textContent));
  const focused = await page.evaluate(() => document.activeElement.id);
  await page.focus('#m3-mode'); await page.keyboard.press('ArrowDown');
  await page.waitForFunction(() => /^Mode 2 at 30000 rpm/.test(document.querySelector('#rk-shape-words').textContent));
  await page.focus('[data-rk-frame][value="rotating"]'); await page.keyboard.press('ArrowRight');
  await page.waitForSelector('.rk-turn');
  const joined = await page.$$eval('#rk-diagram polyline, #rk-diagram polygon, #rk-diagram path:not([data-rk-point])', x => x.length), points = await page.$$eval('#rk-diagram [data-rk-point]', x => x.length);
  await page.locator('#rk-diagram [data-rk-point="1:1"]').click({force: true});   // the mark of mode 2 may lie over it: the same speed
  const speed = await page.inputValue('#rk-speed');
  const cut = await page.$$eval('.rk-scroll', x => x.map(y => y.scrollWidth - y.clientWidth).filter(w => w > 0));      // no column out of sight
  // save, open, save: the same text, and every speed without a new run
  const session = async () => {                                             // File > Save, with the name asked for the first time
    const done = page.waitForEvent('download', {timeout: 30000});
    await page.click('#file-menu-button'); await page.click('#menu-save');
    if (await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false)) await page.click('#save-name-download');
    return readFile(await (await done).path(), 'utf8');
  };
  const text = t => t?.replace(/"savedAt":"[^"]*"/, '');             // the time of the save is the one difference
  let saved = null, again = null, after = null;
  try { saved = await session(); await open(page, saved, false); await waitRun(page); await click(page, 'run:1'); await page.waitForSelector('#rk-modes'); again = await session(); after = await table(page, '#rk-modes'); } catch (e) { saved = String(e); }
  return {ok: wrong.length === 0 && cut.length === 0 && s.state === 'complete' && green(s.colour) && s.checks.length === 0 && /saved at 30000 rpm only/.test(elsewhere[0]) && elsewhere[1] === elsewhere[0] && elsewhere[2] &&
    focused === 'rk-phase' && joined === 0 && points === 16 && speed === '1' && text(saved) === text(again) && after?.length === 4,
  s, wrong, cut, elsewhere, focused, joined, points, speed, same: text(saved) === text(again), saved: saved?.slice(0, 200), after};
});

const setField = async (page, key, value) => { await page.fill(`[data-m3-heat="rk"][data-m3-key="${key}"]`, value); await page.keyboard.press('Tab'); };
await check('B-edit-while-running', DOCS.quick, {}, async page => {
  await click(page, 'wave'); await page.waitForSelector('#rk-settings');
  await page.click('#m3-run'); await setField(page, 'mode_count', '3');     // A runs, the model is B
  await waitRun(page); await click(page, 'run:1'); await page.waitForSelector('#rk-modes');
  const rows = (await table(page, '#rk-modes')).length, note = await page.evaluate(() => document.body.innerText.includes('inputs changed since this run'));
  await click(page, 'wave'); await setField(page, 'mode_count', '4');       // back to A
  await click(page, 'run:1');
  const back = await page.evaluate(() => document.body.innerText.includes('These are the current inputs') || document.body.innerText.includes('up to date'));
  return {ok: rows === 4 && note && back, rows, note, back};
});
await check('B-refusal-of-the-solve', DOCS.refused, {}, async page => {
  await click(page, 'wave'); await page.waitForSelector('#rk-settings');
  await page.click('#m3-run'); await page.waitForSelector('#m3-run-cancel'); await setField(page, 'critical_speed_count', '1');          // the refused run was of 20
  await page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !document.querySelector('#m3-run-cancel') && !b.disabled; }, null, {timeout: 60000});
  const onB = {refused: await page.$$eval('.m3-refused, [data-m3-run-failure]', x => x.map(y => y.textContent)), runs: (await page.$$('[data-m3-node^="run:"]')).length, blocked: await page.$eval('#m3-run', b => b.disabled)};
  await setField(page, 'critical_speed_count', '20');
  await page.waitForFunction(() => [...document.querySelectorAll('.m3-refused, [data-m3-run-failure]')].some(x => /critical speed/.test(x.textContent)), null, {timeout: 20000});
  const s = await state(page);
  return {ok: onB.refused.length === 0 && onB.runs === 0 && !onB.blocked && s.state === null && !green(s.step), onB, s, said: await messages(page)};
});
await check('B-refused-start', DOCS.quick, {expected: /status of 429/}, async page => {
  await click(page, 'wave'); await page.waitForSelector('#rk-settings');
  await page.route('**/api/model3d/run', async route => { await new Promise(r => setTimeout(r, 1500)); await route.fulfill({status: 429, contentType: 'application/json', body: JSON.stringify({detail: 'Busy for a check.'})}); }, {times: 1});
  await page.click('#m3-run'); await setField(page, 'mode_count', '3');
  await page.waitForFunction(() => /Busy for a check/.test(document.body.innerText), null, {timeout: 10000});
  const onB = await page.$$eval('.m3-refused, [data-m3-run-failure]', x => x.map(y => y.textContent)), can = !(await page.$eval('#m3-run', b => b.disabled));
  await setField(page, 'mode_count', '4');
  await page.waitForFunction(() => [...document.querySelectorAll('.m3-refused')].some(x => /Busy/.test(x.textContent)));
  return {ok: onB.length === 0 && can, onB, can, said: await messages(page)};
});
await check('B-cancel-then-run', DOCS.slow, {}, async page => {
  await click(page, 'wave'); await page.waitForSelector('#rk-settings');
  await page.click('#m3-run'); await page.waitForSelector('#m3-run-cancel'); await page.waitForTimeout(2500);
  const t0 = Date.now(); await page.click('#m3-run-cancel');
  await page.waitForFunction(() => /Run cancelled; nothing kept/.test(document.body.innerText), null, {timeout: 5000});
  const seconds = (Date.now() - t0) / 1000, s = await state(page);
  await setField(page, 'speeds', '0, 100 rpm'); await page.click('#m3-run'); await waitRun(page); await click(page, 'run:1');
  await page.waitForSelector('#rk-speed');
  const speeds = await page.$$eval('#rk-speed option', x => x.map(y => y.textContent)), runs = (await page.$$('[data-m3-node^="run:"]')).length;
  return {ok: seconds < 2 && !green(s.step) && s.state === null && runs === 1 && speeds.join() === '0 rpm,100 rpm', seconds, s, speeds, runs};
});
for (const [name, words, mesh] of [['unstable', /^Unstable at 55000 rpm/], ['bent', /static deformation is larger/, /^About [\d.]+ elements? across the thickness: linear tetrahedra bend too stiffly/]]) await check(`C-${name}`, DOCS[name], {}, async page => {
  await page.click('#m3-run'); await waitRun(page); await click(page, 'run:1'); await page.waitForSelector('[data-run-state]');
  const s = await state(page), said = (await messages(page)).join(' ');
  await click(page, 'study'); const after = await state(page), study = await page.innerText('#inspector');
  return {ok: s.state === 'attention' && !/complete/i.test(s.words) && !green(s.colour) && s.checks.length === (mesh ? 2 : 1) && s.checks.some(t => words.test(t)) && (!mesh || s.checks.some(t => mesh.test(t))) && !/complete/i.test(said) && !green(after.step) && /Rotation speeds/.test(study) && !/heat|temperature/i.test(study), s, after, said, study};
});
await check('D-over-the-limits', DOCS.heavy, {expected: /status of 400/}, async page => {
  await page.click('#m3-run');
  await page.waitForFunction(() => /simcase run model\.json/.test(document.body.innerText), null, {timeout: 60000});
  const s = await state(page), runs = (await page.$$('[data-m3-node^="run:"]')).length;
  return {ok: runs === 0 && s.state === null && !green(s.step), s, runs, said: await messages(page)};
});
await check('K-korean', DOCS.rotor, {query: '?lang=ko'}, async page => {
  await click(page, 'wave'); await page.waitForSelector('#rk-settings');
  const settings = await page.innerText('#rk-settings');
  await page.click('#m3-run'); await waitRun(page); await click(page, 'run:1'); await page.waitForSelector('.rk');
  const text = await page.innerText('.rk'), s = await state(page), english = ['Frame', 'Mode', 'Speed', 'joined', 'Phase', 'Growth', 'Nothing'].filter(w => text.includes(w) || settings.includes(w));
  await page.selectOption('#cad-language', 'en'); await page.waitForFunction(() => /Rotating frame/.test(document.querySelector('.rk').innerText));
  return {ok: s.words === '해석 1 완료' && english.length === 0 && /점을 잇지 않았습니다/.test(text), s, english};
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
