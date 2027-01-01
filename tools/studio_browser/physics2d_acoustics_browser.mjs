// Real-browser checks of Studio's 2D physics page with the acoustics adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_acoustics_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-23, with the additions at approval), each at 1440 × 900 and 390 × 844:
//  B14 the lined duct opened from the Problem types menu, run: |p| the default field with the P2 note; the frequency
//      slider steps (its label "f = … Hz (frequency k of 4)", the field redrawn, the graph's mark moved); a probe in
//      the foam reads |p| in Pa; the boundary rows; the power balance "balances"; the graphs over frequency; Save and
//      Open keep the run; no horizontal scroll; no console error or CSP violation.
//  B15 the foam layer opened from the examples, its frequencies edited to 500, 1000, 2000 Hz in the form and run: the
//      absorption coefficient's graph has three points and the 2000 Hz row reads the run's value.
//  B16 a late answer: the resonator runs, the foam layer is opened before it ends; afterwards the layer shows no run
//      and the status line says the earlier run was cancelled (opening another document cancels it).
//  B17 a second drive (injection 13): on the foam layer, a condition put on the top boundary in the form; the
//      kind's refusal is shown at the absorption row (the tree marks it, its settings show the words), not a number.
//  B18 (gate U12) a tube of gas: a foam whose frame moves, with a film on its face, added in the one form by choices and
//      typed values alone; each choice shows its own fields, Tab reaches every one of them and each has a label; the run's
//      absorption coefficient is the shipped example's; |u| reads metres in the foam and no value in the gas; Remove says
//      what goes and takes the absorber out.
//  B19 one-third octave bands typed in the frequency row, run: ten steps in the graph and ten rows in the table, as recorded.
//  B20 (gates M2 to M5) bands chosen and typed in the frequency row, a plate's thickness on its own row, neither applied, and the
//      check's answer slow: the text is there after the answer; Run from a third row applies both, and the run has the bands;
//      a value the reader refuses stops Run on its row; Save session writes a value typed and not applied; a half-filled Add form neither stops Run nor is in the run.
//  B21 (gate M1) the numbers on the screen against `simcase run` of the same document on the command line (PYTHON, python):
//      an absorber with a plate, one with a cloth, the moving foam with its film, and the lined duct in bands.
//  B22 two runs compared: the lined duct in bands with its plate at 0.5 and at 0.8 mm: every band has a, b and b − a of the two
//      records; b − a on the map, and the level on its cut line stays within the difference's own size; then a run with another
//      number of frequencies per band: the page says the shown frequency was not solved, and still compares the bands.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=14,15 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, mkdtemp, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {execFileSync} from 'node:child_process';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-acoustics-browser';
const only = (process.env.B || '14,15,16,17,18,19,20,21,22').split(',');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const GREY = [0xd1, 0xd5, 0xdb];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], records: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => { if (/\/api\/physics2d\/runs\/[^/]+\/record$/.test(r.url())) seen.records.push(await r.json()); });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')].some(o => /Foam layer on a rigid wall/.test(o.textContent)), null, {timeout: 30000});
  return {page, seen};
}
async function openType(page, type, words) {
  await page.selectOption('[data-p2d-type]', type);
  await page.waitForFunction(w => document.getElementById('view-detail')?.textContent.includes(w), words, {timeout: 10000});
  await settle(page, 600);
}
async function openExample(page, pattern) {
  const value = await page.$$eval('[data-p2d-example] option', (os, p) => os.find(o => new RegExp(p).test(o.textContent))?.value, pattern);
  await page.selectOption('[data-p2d-example]', value); await settle(page, 800);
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


const errors = (seen, csp) => [...seen.console, ...seen.pageErrors, ...csp];
async function selectRow(page, key) { await page.click(`[data-p2d-select="${key}"]`); await settle(page, 300); }

async function b14(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'acoustics.thermoviscous2d', 'Acoustics (boundary-layer losses)');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const rec = seen.records.at(-1);
  const d = {run: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value),
    p2: await page.textContent('[data-p2d-p2-note]').catch(() => null)};
  d.last = await slider(page);
  await focusSlider(page); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = await slider(page);
  const dom = domainOf(rec), at = await screenOf(page, [[0.16, 0.03], dom]);      // in the foam lining
  await page.mouse.click(at.x, at.y); await settle(page, 300);
  d.probe = await page.textContent('[data-p2d-probe]');
  d.balance = await page.textContent('[data-p2d-balance]');
  d.graphs = await page.$$eval('[data-p2d-spectrum]', gs => gs.map(g => g.dataset.p2dSpectrum));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b14-${v.name}.png`), fullPage: true});
  const s = await saveAndOpen(page, `b14-${v.name}`);
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.run === 'Run 1 matches the model' && d.field === 'acoustic_pressure_magnitude' && /four sub-triangles/.test(d.p2 ?? '') &&
    d.last.label === 'f = 2000 Hz (frequency 4 of 4)' && d.first.label === 'f = 250 Hz (frequency 1 of 4)' && d.first.value === '0' &&
    d.first.pixels !== d.last.pixels && d.first.at !== d.last.at && d.first.rows.length === 2 && d.first.rows[0][0] === 'left' &&
    /^\|p\| = [\d.e+-]+ Pa at x = 0\.16 m/.test(d.probe) && /: balances \(at most 1e-9\)$/.test(d.balance) &&
    d.graphs.join('|') === 'Transmission loss|Porous dissipation' && d.noScroll && s.saved.runs?.length === 1 &&
    s.reopened === 'Run 1 matches the model' && !errors(seen, csp).length;
  record(`B14 lined duct ${v.name}`, ok, {...d, saved: s.reopened, errors: errors(seen, csp)});
  await page.close();
}

async function b15(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'Foam layer on a rigid wall');
  await selectRow(page, 'frequency');
  await page.fill('[data-ac-frequency] input[name="list"]', '500, 1000, 2000');
  await page.click('[data-ac-frequency] button[type="submit"]'); await settle(page, 800);
  await runAndWait(page);
  const rec = seen.records.at(-1);
  const series = rec.history.series.find(x => x.name.startsWith('Sound absorption coefficient'));
  const d = {points: await page.$$eval('[data-p2d-spectrum="Sound absorption coefficient at bottom"] [data-p2d-spectrum-point]', ps => ps.length),
    row: await page.$$eval('[data-p2d-values] tr', rs => rs.map(r => [r.children[0].textContent, r.children[1].textContent]).find(([a]) => a.startsWith('Sound absorption coefficient'))),
    label: await page.textContent('[data-p2d-time-label]'), noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b15-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.points === 3 && series?.values.length === 3 && d.row?.[1] === six(series.values[2]) &&
    d.label === 'f = 2000 Hz (frequency 3 of 3)' && d.noScroll && !errors(seen, csp).length;
  record(`B15 absorption graph ${v.name}`, ok, {...d, value: series?.values, errors: errors(seen, csp)});
  await page.close();
}

async function b16(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'Helmholtz resonator');
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-running]', {timeout: 10000});
  await openExample(page, 'Foam layer on a rigid wall');
  await page.waitForTimeout(5000);
  const d = {status: await page.textContent('[data-p2d-status]').catch(() => null),
    noRun: await page.$eval('[data-p2d-stale]', () => false).catch(() => true),
    detail: await page.textContent('#view-detail'), run: await page.$eval('[data-p2d-run]', b => b.disabled)};
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.noRun && /Foam layer/.test(d.detail) && d.run === false &&
    d.status === 'The run of the document open before was cancelled.' && !errors(seen, csp).length;
  record(`B16 late answer ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

async function b17(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'Foam layer on a rigid wall');
  await selectRow(page, 'add_boundary');
  await page.fill('[data-ac-add-boundary] input[name="tag"]', 'top');
  await page.selectOption('[data-ac-add-boundary] select[name="condition"]', 'outward_normal_velocity');
  await page.fill('[data-ac-add-boundary] input[name="value"]', '1 mm/s');
  await page.click('[data-ac-add-boundary] button[type="submit"]'); await settle(page, 1200);
  const marked = await page.textContent('[data-p2d-select="absorption"]');
  await selectRow(page, 'absorption');
  const refused = await page.textContent('[data-p2d-refused="absorption"]').catch(() => null);
  await page.click('[data-p2d-run]'); await settle(page, 1500);        // Run refuses with the same words; nothing starts
  const started = await page.$('[data-p2d-running]');
  const d = {marked, refused, started: !!started, records: seen.records.length, noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b17-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = /⚠/.test(marked) && /has to be the only source for the sound_absorption_coefficient/.test(refused ?? '') &&
    /outward_normal_velocity\.top also drives/.test(refused ?? '') && d.records === 0 && !d.started &&
    d.noScroll && !errors(seen, csp).length;
  record(`B17 second drive ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

/** U12: the moving foam with a film, built by clicks alone from a tube of gas, run, and read; a plate added and removed. */
async function b18(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  const doc = await example('bonded_film_absorber'), entry = Object.values(doc.physics)[0], tube = Object.values(doc.geometry.components)[0];
  for (const key of ['porous_regions', 'frame_mounting', 'bonded_sheets']) delete entry[key];
  delete doc.materials.foam; delete tube.selections; tube.features[0].material = 'air';
  await openType(page, 'acoustics.thermoviscous2d', 'Acoustics (boundary-layer losses)');
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`tube-${v.name}.json`, doc)); await settle(page, 1000);
  await selectRow(page, 'add_layer');
  const form = '[data-ac-add-layer]';
  const shown = () => page.$$eval(`${form} [name]`, els => els.filter(e => e.offsetParent !== null && !e.disabled && !e.closest('details:not([open])')).map(e => e.name));
  const d = {first: await shown()};
  const choose = (name, value) => page.selectOption(`${form} fieldset:not([hidden]) select[name="${name}"]`, value);
  await choose('what', 'absorber'); await choose('region', 'lining'); await choose('model', 'johnson_champoux_allard'); d.rigid = await shown();
  await choose('frame', 'moving'); d.moving = await shown();
  d.taller = await noScroll(page);
  await page.screenshot({path: join(out, `b18-form-${v.name}.png`), fullPage: true});
  // every field that shows is reached by Tab from the first one, and has a name for a screen reader
  await page.focus(`${form} select[name="what"]`); const reached = [];
  for (let i = 0; i < d.moving.length + 3; i++) { const at = await page.evaluate(() => ({name: document.activeElement?.name ?? '', tag: document.activeElement?.tagName, label: document.activeElement?.getAttribute('aria-label') ?? document.activeElement?.textContent ?? ''})); reached.push(at); await page.keyboard.press('Tab'); }
  d.keyboard = d.moving.every(name => reached.some(r => r.name === name && r.label)) && reached.some(r => r.tag === 'SUMMARY') && reached.some(r => r.tag === 'BUTTON');
  const fill = {porosity: '0.97', airflow_resistivity: '57000 Pa s/m^2', tortuosity: '1.54', viscous_characteristic_length: '24.6 um', thermal_characteristic_length: '73.8 um',
    frame_mass_density: '46 kg/m^3', frame_youngs_modulus: '214 kPa', poisson_ratio: '0.3', mechanical_loss_factor: '0.115', 'film:lining::background|lining': '0.5 kg/m^2'};
  for (const [name, value] of Object.entries(fill)) await page.fill(`${form} input[name="${name}"]`, value);
  for (const [name, value] of Object.entries({'wall:lining:right': 'bonded', 'wall:lining:bottom': 'sliding', 'wall:lining:top': 'sliding'})) await page.selectOption(`${form} select[name="${name}"]`, value);
  await page.click(`${form} button[type="submit"]`); await settle(page, 1200);
  d.row = await page.textContent('[data-p2d-select="porous.lining"]');
  await runAndWait(page);
  const rec = seen.records.at(-1), value = start => rec.values.find(([label]) => label.startsWith(start))?.[1];
  d.absorption = value('Sound absorption coefficient at left'); d.frame = value('Of the porous dissipation, in the porous frame');
  await page.selectOption('[data-p2d-field]', 'frame_displacement_magnitude'); await settle(page, 400);
  const dom = domainOf(rec), probe = async p => { const at = await screenOf(page, [p, dom]); await page.mouse.click(at.x, at.y); await settle(page, 300); return page.textContent('[data-p2d-probe]'); };
  d.inFoam = await probe([0.06, 0.01]); d.inGas = await probe([0.02, 0.01]);
  d.graphs = await page.$$eval('[data-p2d-spectrum]', gs => gs.map(g => g.dataset.p2dSpectrum));
  await selectRow(page, 'porous.lining');
  await page.click('details.p2d-more summary:has-text("Remove")'); await page.screenshot({path: join(out, `b18-${v.name}.png`), fullPage: true});
  await page.click('[data-ac-remove="porous_regions"]'); await settle(page, 800);
  d.removed = await page.$('[data-p2d-select="porous.lining"]') === null; d.noScroll = await noScroll(page);
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.first.join() === 'what' && !d.rigid.includes('frame_mass_density') && d.moving.includes('wall:lining:right') && d.moving.length === 18 && d.keyboard && d.taller &&
    /frame moves/.test(d.row) && rec.adapter === 'acoustics2d' && Math.abs(d.absorption - 0.23512841704411558) < 1e-9 && d.frame > 0 &&
    /^\|u\| of the moving frame = [\d.e+-]+ m at/.test(d.inFoam) && /no moving frame here/.test(d.inGas) && d.graphs.includes('Loss in the moving frame') &&
    d.removed && d.noScroll && !errors(seen, csp).length;
  record(`B18 a moving foam by clicks ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

/** One-third octave bands: typed in the frequency row of the lined duct with its plate, run, read from graph and table. */
async function b19(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'acoustics.thermoviscous2d', 'Acoustics (boundary-layer losses)');
  await selectRow(page, 'frequency');
  const form = '[data-ac-frequency]', visible = () => page.$$eval(`${form} [name]`, els => els.filter(e => e.offsetParent !== null && !e.disabled).map(e => e.name));
  const d = {list: await visible()};
  await page.selectOption(`${form} select[name="by"]`, 'bands'); d.bands = await visible();
  await page.selectOption(`${form} select[name="from"]`, '250'); await page.selectOption(`${form} select[name="to"]`, '2000');
  await page.fill(`${form} input[name="frequencies_per_band"]`, '4'); await page.click(`${form} button[type="submit"]`); await settle(page, 1000);
  d.row = await page.textContent('[data-p2d-select="frequency"]');
  await runAndWait(page);
  const series = seen.records.at(-1).history.series.find(s => s.name === 'Transmission loss');
  d.table = await page.$$eval('[data-p2d-bands="Transmission loss"] tbody tr', rs => rs.map(r => [...r.children].map(c => c.textContent)));
  d.steps = await page.$$eval('[data-p2d-spectrum="Transmission loss"] [data-p2d-band]', ls => ls.length);
  d.noScroll = await noScroll(page);
  await page.locator('[data-p2d-bands]').scrollIntoViewIfNeeded();
  await page.screenshot({path: join(out, `b19-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.list.join() === 'by,list,unit' && d.bands.join() === 'by,from,to,frequencies_per_band' && /250 to 2000 Hz in one-third octave bands, 4/.test(d.row) &&
    d.table.length === 10 && d.steps === 10 && d.table.every(([b, x], i) => Number(b) === series.bands[i].nominal && Number(x) === Number(series.bands[i].value.toPrecision(4))) &&
    d.noScroll && !errors(seen, csp).length;
  record(`B19 one-third octave bands ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

/** M2 to M5: what is typed and not applied is what runs, also where fields show only for a choice. */
async function b20(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  const sent = []; let slow = 0;
  page.on('request', r => { if (/\/api\/physics2d\/run$/.test(r.url())) sent.push(JSON.parse(r.postData()).doc); });
  await page.route('**/api/physics2d/check', async route => { if (slow) await new Promise(done => setTimeout(done, slow)); await route.continue(); });
  const source = await example('perforated_lined_duct'), d = {}, plate = `plate.${Object.keys(Object.values(source.physics)[0].perforated_plates)[0]}`;
  const form = '[data-ac-frequency]', typed = async () => page.$$eval(`${form} [name]`, els => els.filter(e => e.offsetParent !== null && !e.disabled).map(e => `${e.name}=${e.value}`));
  slow = 2000;                                                    // the check's answer, with the layout, comes late
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`slow-${v.name}.json`, source)); await settle(page, 300);
  await selectRow(page, plate); await page.fill('[data-ac-plate] input[name="plate_thickness"]', '0.8 mm');
  await selectRow(page, 'frequency'); await page.selectOption(`${form} select[name="by"]`, 'bands');
  await page.selectOption(`${form} select[name="from"]`, '250'); await page.selectOption(`${form} select[name="to"]`, '315'); await page.fill(`${form} input[name="frequencies_per_band"]`, '3');
  await page.evaluate(() => document.activeElement.blur()); d.before = await typed();
  await settle(page, 2600); d.after = await typed(); slow = 0;
  await selectRow(page, plate); d.plateBack = await page.inputValue('[data-ac-plate] input[name="plate_thickness"]');
  await selectRow(page, 'frequency'); d.again = await typed();
  await selectRow(page, 'mesh');                                  // Run from a third row
  d.marked = await page.$$eval('[data-p2d-select][data-typed]', bs => bs.map(b => b.dataset.p2dSelect).sort());
  await page.click('[data-p2d-run]'); await page.waitForSelector('[data-p2d-bands]', {timeout: 120000}); await settle(page, 600);
  const entry = doc => Object.values(doc.physics)[0], run = entry(sent.at(-1) ?? {physics: {x: {}}});
  d.ran = {frequency: run.frequency, plates: run.perforated_plates, screens: run.acoustic_screens ?? null, count: sent.length};
  d.bandsShown = await page.$$eval('[data-p2d-bands="Transmission loss"] tbody tr', rs => rs.length);
  await page.screenshot({path: join(out, `b20-${v.name}.png`), fullPage: true});
  await selectRow(page, plate); await page.fill('[data-ac-plate] input[name="plate_thickness"]', '0.8');       // no unit: refused
  await selectRow(page, 'mesh'); await page.click('[data-p2d-run]'); await settle(page, 1200);
  d.refused = {row: await page.$eval('[data-ac-plate]', () => true).catch(() => false), text: await page.inputValue('[data-ac-plate] input[name="plate_thickness"]').catch(() => null), count: sent.length,
    status: await page.textContent('[data-p2d-status]').catch(() => null)};
  await page.fill('[data-ac-plate] input[name="plate_thickness"]', '0.9 mm'); await selectRow(page, 'mesh');                    // the same for Save
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]), file = join(out, `b20-${v.name}.json`);
  await download.saveAs(file); d.saved = Object.values(entry(JSON.parse(await readFile(file, 'utf8')).document).perforated_plates)[0].plate_thickness;
  // M5: an Add form half filled is no value of the model
  const tube = await example('bonded_film_absorber'), own = entry(tube), part = Object.values(tube.geometry.components)[0], add = '[data-ac-add-layer]';
  for (const key of ['porous_regions', 'frame_mounting', 'bonded_sheets']) delete own[key];
  delete tube.materials.foam; delete part.selections; part.features[0].material = 'air';
  page.on('dialog', dialog => dialog.accept());
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b20-tube-${v.name}.json`, tube)); await settle(page, 1000);
  await selectRow(page, 'add_layer'); await page.selectOption(`${add} select[name="what"]`, 'absorber'); await page.fill(`${add} input[name="airflow_resistivity"]`, '57000');
  const answers = seen.records.length; await page.click('[data-p2d-run]'); await page.waitForFunction(() => document.querySelector('[data-p2d-stale]')?.textContent === 'Run 1 matches the model', null, {timeout: 60000});
  d.add = {status: await page.textContent('[data-p2d-status]'), porous: entry(sent.at(-1)).porous_regions ?? null, ran: seen.records.length - answers, kept: await page.inputValue(`${add} input[name="airflow_resistivity"]`)};
  const csp = await page.evaluate(() => window.__csp), bands = ['by=bands', 'from=250', 'to=315', 'frequencies_per_band=3'].join();
  const ok = d.before.join() === bands && d.after.join() === bands && d.again.join() === bands && d.plateBack === '0.8 mm' && d.marked.join() === ['frequency', plate].sort().join() &&
    JSON.stringify(d.ran.frequency) === '{"bands":{"from":"250 Hz","to":"315 Hz","frequencies_per_band":3}}' && Object.values(d.ran.plates)[0].plate_thickness === '0.8 mm' &&
    Object.keys(d.ran.plates).length === 1 && d.ran.screens === null && d.ran.count === 1 && d.bandsShown === 2 &&
    d.refused.row && d.refused.text === '0.8' && d.refused.count === 1 && /^Not run/.test(d.refused.status ?? '') && d.saved === '0.9 mm' && d.add.porous === null && d.add.ran === 1 && d.add.kept === '57000' && !/Applied first|Not run/.test(d.add.status) && !errors(seen, csp).length;
  record(`B20 typed is used ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

/** M1: the numbers on the screen, at every kept frequency, against the command line's summary.json of the same document. */
async function b21(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport), d = {}; let ok = true;
  page.on('dialog', dialog => dialog.accept());                       // another document takes the place of the one that ran
  const banded = await example('perforated_lined_duct'); Object.values(banded.physics)[0].frequency = {bands: {from: '250 Hz', to: '500 Hz', frequencies_per_band: 4}};
  const documents = {perforated_absorber: await example('perforated_absorber'), screen_absorber: await example('screen_absorber'), bonded_film_absorber: await example('bonded_film_absorber'), banded};
  for (const [name, doc] of Object.entries(documents)) {
    const file = await writeDoc(`m1-${name}.json`, doc), folder = join(await mkdtemp(join(out, `m1-${name}-`)), 'run');
    execFileSync(process.env.PYTHON || 'python', ['-m', 'simcase', 'run', file, '-o', folder, '-q'], {stdio: 'ignore'});
    const s = JSON.parse(await readFile(join(folder, 'summary.json'), 'utf8')), lost = (row, kind) => row[kind] && Object.values(row[kind]).reduce((t, p) => t + p.interior_impedance_dissipation_per_depth.value, 0);
    await page.setInputFiles('[data-p2d-file]', file); await settle(page, 800); await runAndWait(page);
    const wrong = [], read = [];
    const same = (what, text, value) => { read.push(what); if (!(Math.abs(parseFloat(text) - value) <= 0.51 * 10 ** (Math.floor(Math.log10(Math.abs(value) || 1)) - 3))) wrong.push([what, text, value]); };
    for (let k = 0; k < s.frequencies.length; k++) {
      await page.$eval('[data-p2d-time]', (i, n) => { i.value = n; i.dispatchEvent(new Event('input', {bubbles: true})); i.dispatchEvent(new Event('change', {bubbles: true})); }, k); await settle(page, 150);
      const row = s.frequencies[k], shown = Object.fromEntries(await page.$$eval('[data-p2d-values] tr', rs => rs.map(r => [r.children[0].textContent, r.children[1].textContent]))), at = start => shown[Object.keys(shown).find(l => l.startsWith(start))];
      const values = {'Acoustic input power': row.acoustic_input_power_per_depth, 'Porous dissipation': row.porous_dissipation_per_depth, 'Of the porous dissipation': row.frame_dissipation_per_depth,
        'Transmission loss': row.transmission_loss, 'Sound absorption coefficient': row.sound_absorption_coefficient};
      for (const [label, q] of Object.entries(values)) if (q) same(`${k} ${label}`, at(label), q.value);
      for (const [kind, label] of [['perforated_plates', 'Dissipation in the perforated plate'], ['acoustic_screens', 'Dissipation in the screen']]) if (lost(row, kind)) same(`${k} ${label}`, at(label), lost(row, kind));
    }
    if (s.bands) { const table = await page.$$eval('[data-p2d-bands="Transmission loss"] tbody tr', rs => rs.map(r => [r.children[0].textContent, r.children[1].textContent]));
      s.bands.transmission_loss.forEach((b, i) => { same(`band ${b.nominal_frequency.value} name`, table[i]?.[0], b.nominal_frequency.value); same(`band ${b.nominal_frequency.value}`, table[i]?.[1], b.value.value); }); }
    d[name] = {compared: read.length, wrong}; if (wrong.length || read.length < 2 * s.frequencies.length) ok = false;
  }
  const csp = await page.evaluate(() => window.__csp);
  record(`B21 screen against the command line ${v.name}`, ok && !errors(seen, csp).length, {...d, errors: errors(seen, csp)});
  await page.close();
}

/** Two runs compared on this page: bands, sound fields and a frequency one of them does not have. */
async function b22(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport), d = {}, source = await example('perforated_lined_duct');
  Object.values(source.physics)[0].frequency = {bands: {from: '250 Hz', to: '400 Hz', frequencies_per_band: 3}};
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b22-${v.name}.json`, source)); await settle(page, 1000); await runAndWait(page);
  const set = async (row, form, name, value) => { await selectRow(page, row); await page.fill(`${form} [name="${name}"]`, value); await page.click(`${form} button[type="submit"]`); await settle(page, 900); await runAndWait(page); };
  const bands = rec => rec.history.series.find(x => x.name === 'Transmission loss').bands, table = () => page.$$eval('[data-p2d-compare-bands="Transmission loss"] tbody tr', rs => rs.map(r => [...r.children].slice(0, 4).map(c => c.textContent)));
  const four = x => Number(x.toPrecision(4)), match = (rows, a, b) => rows.length === a.length && rows.every(([n, x, y, z], i) => Number(n) === a[i].nominal && Number(x) === four(a[i].value) && Number(y) === four(b[i].value) && Number(z) === four(b[i].value - a[i].value));
  await set('plate.facing', '[data-ac-plate]', 'plate_thickness', '0.8 mm'); await page.selectOption('[data-p2d-compare]', '1'); await settle(page);
  const [one, two] = seen.records.slice(-2); d.bands = await table(); d.paired = match(d.bands, bands(two), bands(one));
  await page.check('[data-p2d-compare-show]'); await settle(page); await page.selectOption('[data-p2d-field]', 'sound_pressure_level'); await settle(page);
  const dom = domainOf(two); for (const [name, value] of Object.entries({x0: dom.xmin, y0: 0.01, x1: dom.xmax, y1: 0.01})) await page.fill(`[data-p2d-cut] [name="${name}"]`, String(value));
  await page.click('[data-p2d-cut] button[type="submit"]'); await settle(page, 600);
  const last = r => f32(r.fields.find(f => f.name === 'sound_pressure_level').values), a = last(two), b = last(one); let size = 0; for (let i = 0; i < a.length; i++) if (Math.abs(b[i] - a[i]) > size) size = Math.abs(b[i] - a[i]);
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-cut-csv]')]), file = join(out, `b22-${v.name}.csv`); await download.saveAs(file);
  const lines = (await readFile(file, 'utf8')).trim().split(/\r?\n/).filter(l => !l.startsWith('#')).map(l => l.split(',')), column = lines[0].findIndex(h => /Δ SPL/.test(h));
  d.cut = {header: lines[0], samples: lines.length - 1, largest: Math.max(...lines.slice(1).map(l => Math.abs(Number(l[column])))), size};
  await page.locator('[data-p2d-compare-bands]').scrollIntoViewIfNeeded();
  await page.screenshot({path: join(out, `b22-${v.name}.png`), fullPage: true});
  await set('frequency', '[data-ac-frequency]', 'frequencies_per_band', '4'); await page.selectOption('[data-p2d-compare]', '2'); await settle(page);
  await focusSlider(page); await page.keyboard.press('Home'); await page.keyboard.press('ArrowRight'); await settle(page, 600);
  d.refused = await page.textContent('[data-p2d-compare-refused]').catch(() => null); d.still = match(await table(), bands(seen.records.at(-1)), bands(two)); d.noScroll = await noScroll(page);
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.paired && d.bands.length === 3 && d.cut.samples > 50 && d.cut.size > 0 && d.cut.largest <= 1.05 * d.cut.size && /was not solved at the shown frequency/.test(d.refused ?? '') && d.still && d.noScroll && !errors(seen, csp).length;
  record(`B22 two runs compared ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('14')) await b14(browser, v);
    if (only.includes('15')) await b15(browser, v);
    if (only.includes('16')) await b16(browser, v);
    if (only.includes('17')) await b17(browser, v);
    if (only.includes('18')) await b18(browser, v);
    if (only.includes('19')) await b19(browser, v);
    if (only.includes('20')) await b20(browser, v);
    if (only.includes('22')) await b22(browser, v);
    if (only.includes('21') && v.name === '1440') await b21(browser, v);      // the numbers do not depend on the width
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
