// Real-browser checks of Studio's 2D physics page with the electrochemistry adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_electrochem_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-23, with amendment 1), each at 1440 × 900 and 390 × 844:
//  B10 the secondary cell opened from the Problem types menu, run: φ the default field, the probe reads φ in V; the
//      electrode rows with the sign convention in the column title, the left electrode's current and overpotential;
//      the charge balance line; Save and Open keep the run; no horizontal scroll; no console error or CSP violation.
//  B11 the porous transient opened from the examples, run: a slider of five states; Home moves to the initial state,
//      whose rows read — and whose values say "initial state: nothing solved yet"; φ₁ masked outside the porous
//      electrode (the mask's line, a grey pixel, the probe's "no value"); the species fields; the current history
//      against time with the shown state marked.
//  B12 a transient whose estimate is over 30 s: Run shows the confirmation; Not now (and Escape) starts nothing; Run
//      starts it and Cancel stops it.
//  B13 a late answer (S0): a transient of a few seconds runs, the secondary cell is opened before it ends; after its
//      end the secondary cell shows no run and the status line says the earlier run's result was not kept.
// Registered 2026-12-23 (the run in time), at the same two sizes:
//  B20 the far cell in time (porous electrodes at U 0.1 / 3.9 V, collectors 0 / 3.6 V, times 0, 0.25, 0.5, 0.75 s): the
//      slider at t1 shows "First time step" and "First step checked against two half steps" among the values, and
//      I-FIRST-STEP-RESTARTED marks the physics entry's row and is listed at that instant (not at t2).
//  B21 the accelerating cell at U - 0.4 V with one 10 s step: refused, the physics entry's row selected, in the kind's
//      words with its next step; no run is kept.
// After review (post hoc): B20 also reads the steps checked against two half steps ("step 1 (to t = 0.25 s)") and the
// engine's rule beside the first step's rows; B21's next step is the kind's own (simcase.electrochemistry2d's
// NEXT_STEPS, read through Python: $PYTHON, else python), and the page shows the route's refusal word for word.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=10,11,12,13,20,21 runs a
// subset.
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-electrochem-browser';
const only = (process.env.B || '10,11,12,13,20,21').split(',');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const GREY = [0xd1, 0xd5, 0xdb];
/** The kind's words, from the kind (not retyped): its next steps and the page adapter's rule of the checked steps. */
const KIND = JSON.parse(execFileSync(process.env.PYTHON || 'python', ['-c',
  'import json; from simcase.electrochemistry2d import NEXT_STEPS; from simcase.studio import physics2d_electrochem as A; '
  + 'print(json.dumps({"next": NEXT_STEPS, "rule": A.JUDGING_RULE, "judged": A.JUDGED_ROW, "rule_row": A.RULE_ROW}))'],
  {encoding: 'utf8'}));

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], records: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => { if (/\/api\/physics2d\/runs\/[^/]+\/record$/.test(r.url())) seen.records.push(await r.json());
    else if (/\/api\/physics2d\/runs\/[^/]+$/.test(r.url())) { const j = await r.json().catch(() => null); if (j?.error) seen.error = j.error; } });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')].some(o => /Nernst layer/.test(o.textContent)), null, {timeout: 30000});
  return {page, seen};
}
async function openType(page, type, words) {
  await page.selectOption('[data-p2d-type]', type); await page.click('[data-p2d-type-open]');
  await page.waitForFunction(w => document.getElementById('view-detail')?.textContent.includes(w), words, {timeout: 10000});
  await settle(page, 600);
}
async function openExample(page, pattern) {
  const value = await page.$$eval('[data-p2d-example] option', (os, p) => os.find(o => new RegExp(p).test(o.textContent))?.value, pattern);
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]'); await settle(page, 800);
}
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
async function runAndWait(page, timeout = 300000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 600);
}
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);
const f32 = b64 => { const b = Buffer.from(b64, 'base64'); return new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
const f64 = b64 => { const b = Buffer.from(b64, 'base64'); return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
const six = v => String(Number(Number(v).toPrecision(6)));
const slider = async page => ({label: await page.textContent('[data-p2d-time-label]'), value: await page.$eval('[data-p2d-time]', i => i.value),
  max: await page.$eval('[data-p2d-time]', i => i.max), pixels: await pixels(page),
  rows: await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.map(r => [...r.children].map(c => c.textContent))),
  at: await page.$eval('[data-p2d-history-at]', l => l.getAttribute('x1')).catch(() => null)});
async function focusSlider(page) { await page.focus('[data-p2d-time]'); }
/** The canvas's screen point of a world point (the page's own transform: the domain fitted with a 12 px margin). */
const screenOf = (page, world) => page.$eval('[data-p2d-canvas]', (cv, [p, d]) => {
  cv.scrollIntoView({block: 'center'});
  const r = cv.getBoundingClientRect(), dpr = devicePixelRatio || 1, W = cv.width, H = cv.height, m = 12 * dpr;
  const s = Math.min((W - 2 * m) / (d.xmax - d.xmin), (H - 2 * m) / (d.ymax - d.ymin)), c = [(d.xmin + d.xmax) / 2, (d.ymin + d.ymax) / 2];
  return {x: r.left + (W / 2 + (p[0] - c[0]) * s) / dpr, y: r.top + (H / 2 - (p[1] - c[1]) * s) / dpr};
}, world);
function domainOf(rec) { const xy = f64(rec.mesh.nodes); let d = {xmin: Infinity, xmax: -Infinity, ymin: Infinity, ymax: -Infinity};
  for (let i = 0; i < xy.length; i += 2) { d.xmin = Math.min(d.xmin, xy[i]); d.xmax = Math.max(d.xmax, xy[i]); d.ymin = Math.min(d.ymin, xy[i + 1]); d.ymax = Math.max(d.ymax, xy[i + 1]); } return d; }
async function saveAndOpen(page, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-${name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 1000);
  return {saved, reopened: await page.textContent('[data-p2d-stale]')};
}


const writeDoc = async (name, doc) => { const file = join(out, name); await writeFile(file, JSON.stringify(doc)); return file; };
const example = async name => JSON.parse(await readFile(new URL(`../../examples/simcase/${name}.json`, import.meta.url), 'utf8'));

async function b10(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'electrochemistry.secondary2d', 'Electrochemistry (secondary)');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const d = {run: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value)};
  const dom = domainOf(seen.records.at(-1)), at = await screenOf(page, [[dom.xmin + 0.1 * (dom.xmax - dom.xmin), (dom.ymin + dom.ymax) / 2], dom]);
  await page.mouse.click(at.x, at.y); await settle(page, 300);                       // in the electrolyte, left of the rod
  d.probe = await page.textContent('[data-p2d-probe]');
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.left = await page.$eval('[data-p2d-boundaries] tr[data-p2d-row="left"]', r => [...r.children].map(c => c.textContent));
  d.balance = await page.textContent('[data-p2d-balance]');
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b10-${v.name}.png`), fullPage: true});
  const s = await saveAndOpen(page, `b10-${v.name}`);
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.run === 'Run 1 matches the model' && d.field === 'electric_potential' && /^φ = [-\d.e+]+ V at/.test(d.probe) &&
    d.head.includes('inward current per depth (+ into the electrolyte) (A/m)') && d.left[1] === 'electrodes' &&
    d.left[2] === '0.00287671' && d.left[4] === '0.0928394' &&
    /^Balance: inward currents sum to .* A\/m; relative charge balance /.test(d.balance) && d.noScroll &&
    s.saved.runs.length === 1 && s.saved.runs[0].adapter === 'electrochem2d' && s.reopened === 'Run 1 matches the model' &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B10 secondary cell ${v.name}`, ok, {...d, reopened: s.reopened, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b11(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'porous electrode');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  const rec = seen.records.at(-1);
  const d = {max: await page.$eval('[data-p2d-time]', i => i.max), fields: await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))};
  d.history = await page.$('svg.p2d-history [data-p2d-history-at]') !== null;
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.initial = {label: await page.textContent('[data-p2d-time-label]'),
    rows: await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.map(r => [...r.children].slice(2).map(c => c.textContent))),
    state: await page.$$eval('[data-p2d-values] tr', rs => rs.map(r => r.textContent))};
  await page.keyboard.press('End'); await settle(page, 500);
  await page.selectOption('[data-p2d-field]', 'electrode_potential'); await settle(page, 400);
  d.maskNote = await page.$eval('[data-p2d-mask-note]', p => p.hidden ? null : p.textContent);
  // a point of the separator (left of the porous electrode): x a quarter across, y at mid height
  const dom = domainOf(rec), sep = [dom.xmin + 0.1 * (dom.xmax - dom.xmin), (dom.ymin + dom.ymax) / 2];
  const at = await screenOf(page, [sep, dom]);
  d.grey = await page.$eval('[data-p2d-canvas]', (cv, [sx, sy]) => { const r = cv.getBoundingClientRect(), dpr = devicePixelRatio || 1;
    return [...cv.getContext('2d').getImageData(Math.round((sx - r.left) * dpr), Math.round((sy - r.top) * dpr), 1, 1).data].slice(0, 3); }, [at.x, at.y]);
  await page.mouse.click(at.x, at.y); await settle(page, 300);
  d.probe = await page.textContent('[data-p2d-probe]');
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b11-${v.name}.png`), fullPage: true});
  const ok = d.max === '4' && d.fields.join() === 'electric_potential,electrode_potential,concentration_M,concentration_A' && d.history &&
    /^t = 0 s \(instant 1 of 5\)$/.test(d.initial.label) && d.initial.rows.every(r => r.every(c => c === '—')) &&
    d.initial.state.some(t => /initial state: nothing solved yet/.test(t)) &&
    d.maskNote === 'outside the porous electrodes: no solid phase (grey)' && JSON.stringify(d.grey) === JSON.stringify(GREY) &&
    d.probe.startsWith('φ₁: no value (outside the porous electrodes: no solid phase)') && d.noScroll && !seen.pageErrors.length;
  record(`B11 porous transient ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}

async function b12(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  const doc = await example('electrochemistry_porous_transient');
  doc.study.time.values = Array.from({length: 401}, (_, k) => k * 0.01); doc.mesh.element_size = '0.015 mm';
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b12-${v.name}.json`, doc)); await settle(page, 1500);
  const d = {estimate: await page.textContent('[data-p2d-estimate]').catch(() => null)};
  await page.click('[data-p2d-run]'); await settle(page, 400);
  d.asked = await page.textContent('[data-p2d-confirm]').catch(() => null);
  await page.click('[data-p2d-confirm-no]'); await settle(page, 400);
  d.declined = {status: await page.textContent('[data-p2d-status]').catch(() => null), running: await page.$('[data-p2d-running]') !== null, gone: await page.$('[data-p2d-confirm]') === null};
  await page.click('[data-p2d-run]'); await settle(page, 300);
  await page.keyboard.press('Escape'); await settle(page, 300);
  d.escape = await page.$('[data-p2d-confirm]') === null && await page.$('[data-p2d-running]') === null;
  await page.click('[data-p2d-run]'); await settle(page, 300);
  await page.click('[data-p2d-confirm-run]');
  d.started = await page.waitForSelector('[data-p2d-running]', {timeout: 10000}).then(() => true, () => false);
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 10000});
  await settle(page, 1000);
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 20000});
  d.cancelled = await page.textContent('[data-p2d-status]').catch(() => null);
  d.records = seen.records.length;
  await page.screenshot({path: join(out, `b12-${v.name}.png`), fullPage: true});
  const ok = /about 3556 triangles, about \d+ s/.test(d.estimate ?? '') && /^This run takes about \d+ s \(an estimate from runs on one machine\)\. Run it\?Run Not now$/.test(d.asked ?? '') &&
    d.declined.status === 'Not run.' && !d.declined.running && d.declined.gone && d.escape && d.started &&
    /cancelled/.test(d.cancelled ?? '') && d.records === 0 && !seen.pageErrors.length;
  record(`B12 cost confirmation ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}

async function b13(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  const doc = await example('electrochemistry_porous_transient');
  doc.study.time.values = Array.from({length: 41}, (_, k) => k * 0.05); doc.mesh.element_size = '0.0125 mm';
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b13-${v.name}.json`, doc)); await settle(page, 1500);
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-running]', {timeout: 10000});
  await openType(page, 'electrochemistry.secondary2d', 'Electrochemistry (secondary)');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 300000});
  await settle(page, 800);
  const d = {status: await page.textContent('[data-p2d-status]').catch(() => null), label: await page.textContent('[data-p2d-stale]').catch(() => null),
    noRun: await page.$('[data-p2d-canvas]') === null, detail: await page.textContent('#view-detail'), refused: await page.$('[data-p2d-refused]') !== null};
  await page.screenshot({path: join(out, `b13-${v.name}.png`), fullPage: true});
  const ok = /cell with a rod/.test(d.detail) && d.status === 'A run of an earlier document finished; its result was not kept.' &&
    d.label === null && d.noRun && !d.refused && !seen.pageErrors.length;
  record(`B13 late answer ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}

/** The far cell in time: two porous electrodes (0.4 mm each) behind a 0.2 mm separator, U 0.1 / 3.9 V, collectors 0 /
 * 3.6 V, σ 100 S/m (tests/simcase/test_studio_physics2d_electrochem.py, _two_electrodes). */
async function farCell() {
  const doc = await example('electrochemistry_porous_transient'), p = Object.values(doc.physics)[0];
  doc.geometry.components.cell.features = [
    {type: 'rect', name: 'left_electrode', material: 'electrolyte', x: 0, y: 0, w: 0.4, h: 0.2},
    {type: 'rect', name: 'separator', material: 'electrolyte', x: 0.4, y: 0, w: 0.2, h: 0.2},
    {type: 'rect', name: 'electrode', material: 'electrolyte', x: 0.6, y: 0, w: 0.4, h: 0.2}];
  p.porous_electrodes.left_electrode = structuredClone(p.porous_electrodes.electrode);
  p.porous_electrodes.left_electrode.reaction.equilibrium_potential = '0.1 V';
  p.porous_electrodes.electrode.reaction.equilibrium_potential = '3.9 V';
  for (const pe of Object.values(p.porous_electrodes)) pe.electrical_conductivity = '100 S/m';
  p.prescribed_electrode_potential = {left: '0 V', right: '3.6 V'};
  delete p.bulk;
  doc.study.time.values = [0, 0.25, 0.5, 0.75];
  return doc;
}
/** The accelerating cell (tests/simcase/test_electrochemistry_start_review.py, accelerating): P made by M + 2e -> P,
 * cathodic orders M 1 and P 1, U = u, the collector at U + collector, one step to total s. */
async function accelerating(u, collector, total) {
  const doc = await example('electrochemistry_porous_transient'), p = Object.values(doc.physics)[0];
  p.species = {M: p.species.M, P: {charge_number: 0, diffusion_coefficient: '1e-9 m^2/s'}, A: p.species.A};
  const conc = {M: '100 mol/m^3', P: '1 mol/m^3', A: '200 mol/m^3'};
  p.bulk.left.concentration = {...conc}; p.initial_concentration = {...conc};
  Object.assign(p.porous_electrodes.electrode.reaction, {stoichiometry: {M: 1, P: -1}, cathodic_orders: {M: 1, P: 1},
    reference_concentration: {M: '100 mol/m^3', P: '1 mol/m^3'}, equilibrium_potential: `${u} V`});
  p.prescribed_electrode_potential = {right: `${u + collector} V`};
  doc.study.time.values = [0, total];
  return doc;
}
const valueLabels = page => page.$$eval('[data-p2d-values] tr th', rs => rs.map(r => r.textContent));
const warnedRow = page => page.$eval('#tree [data-p2d-select="type"]', r => r.dataset.p2dWarned ?? null).catch(() => null);
const hereCodes = page => page.$$eval('[data-p2d-instant-warnings] [data-p2d-warning]', ls => ls.map(l => l.dataset.p2dWarning));

async function b20(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b20-${v.name}.json`, await farCell())); await settle(page, 1500);
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  await focusSlider(page); await page.keyboard.press('Home'); await page.keyboard.press('ArrowRight'); await settle(page, 500);
  const d = {label: await page.textContent('[data-p2d-time-label]'), values: await valueLabels(page), warned: await warnedRow(page),
    here: await hereCodes(page)};
  d.firstStep = await page.$$eval('[data-p2d-values] tr', rs => rs.filter(r => /^(First |Steps checked|Which steps)/.test(r.children[0].textContent)).map(r => [...r.children].map(c => c.textContent)));
  await page.screenshot({path: join(out, `b20-${v.name}.png`), fullPage: true});
  await focusSlider(page); await page.keyboard.press('ArrowRight'); await settle(page, 500);
  d.later = {label: await page.textContent('[data-p2d-time-label]'), values: await valueLabels(page), here: await hereCodes(page)};
  d.noScroll = await noScroll(page);
  const ok = /^t = 0\.25 s \(instant 2 of 4\)$/.test(d.label) && d.values.includes('First time step') &&
    d.values.includes('First step checked against two half steps') &&
    d.firstStep.some(([l, t]) => l === 'First time step' && t.includes('; the first attempt: Factor is exactly singular')) &&
    d.firstStep.some(([l, t]) => l === 'First step checked against two half steps' && t === 'yes') &&
    d.firstStep.some(([l, t]) => l === KIND.judged && t === 'step 1 (to t = 0.25 s)') &&
    d.firstStep.some(([l, t]) => l === KIND.rule_row && t === KIND.rule) &&
    (d.warned ?? '').includes('I-FIRST-STEP-RESTARTED') && d.here.join() === 'I-FIRST-STEP-RESTARTED' &&
    /^t = 0\.5 s/.test(d.later.label) && !d.later.values.includes('First time step') && !d.later.here.length &&
    d.noScroll && !seen.pageErrors.length && !seen.console.length;
  record(`B20 far cell at t1 ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}

async function b21(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b21-${v.name}.json`, await accelerating(0, -0.4, 10))); await settle(page, 1500);
  await runAndWait(page);
  const d = {refused: await page.textContent('[data-p2d-refused]').catch(() => null),
    selected: await page.$eval('#tree [aria-selected="true"]', r => r.dataset.p2dSelect).catch(() => null),
    noRun: await page.$('[data-p2d-canvas]') === null, records: seen.records.length, noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b21-${v.name}.png`), fullPage: true});
  d.routeDetail = seen.error?.detail ?? null;
  const ok = (d.refused ?? '').includes('two half steps does not reproduce (the step is too coarse, or has more than one solution), which is refused') &&
    (d.refused ?? '').endsWith(KIND.next['step-halving']) && !!d.routeDetail && d.refused.includes(d.routeDetail) &&
    d.selected === 'type' && d.noRun && d.records === 0 && d.noScroll && !seen.pageErrors.length;
  record(`B21 accelerating cell refused ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('10')) await b10(browser, v);
    if (only.includes('11')) await b11(browser, v);
    if (only.includes('12')) await b12(browser, v);
    if (only.includes('13')) await b13(browser, v);
    if (only.includes('20')) await b20(browser, v);
    if (only.includes('21')) await b21(browser, v);
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
