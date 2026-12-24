// Real-browser checks of Studio's 2D physics page with the contact adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_contact_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-23), each at 1440 × 900 and 390 × 844:
//  B14 the cylinder on the block, from the Problem types menu, run: the deformed outline at its scale ("deformed ×s"),
//      and the scale edited (the map changes); the pressure profile along the top with its peak at the centre; the
//      active marks counted as the row's active nodes; the force rows per metre of depth; the balance line.
//  B15 the sliding cylinder, from the examples: Run asks first (S9); the slider over its 20 steps; the stick and slip
//      counts change with the step; the tangential traction on the profile; σ_vM at the last step only, with its line
//      at an earlier step.
//  B16 a late answer (S0): the sliding cylinder runs, the cylinder on the block is opened before it ends; that document
//      shows no run and the status line says the earlier run's result was not kept.
//  B17 (a run that does not settle, with its step words and next step) is registered, not met: no document that does
//      not settle was found; the node tests and the pytest file check the words on a forced refusal.
//  B18 a refusal reached by an edit: a block on a rigid line, opened from a file; the pair's form turns the line
//      end-on (Point and Normal), Run: the kind's E-DOMAIN words in that pair's form, its tree row marked and selected;
//      then the line held at a contact node (left x, right x and y, the line moved up to the block): the redundant
//      refusal on the converged sets in the same form.
//  B19 the warnings on their pair rows: a half disk drawn from a 32-sided circle (W-CONTACT-CIRCLE-SIDES on the row
//      arc) and two blocks whose master faces away (W-CONTACT-NO-PAIRED on the row face): the boundary table's notes
//      and the tree's mark, on that row only.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=14,15,16 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-contact-browser';
const only = (process.env.B || '14,15,16,18,19').split(',');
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
  await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')].some(o => /Rigid cylinder pressed on an elastic block/.test(o.textContent)), null, {timeout: 30000});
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
const u32 = b64 => { const b = Buffer.from(b64, 'base64'); return new Uint32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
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

async function b14(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'mechanics.contact2d', 'Contact (2D)');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const rec = seen.records.at(-1);
  const d = {run: await page.textContent('[data-p2d-stale]'), deformed: await page.textContent('[data-p2d-deformed]'),
    scale: await page.$eval('[data-p2d-deform]', i => i.value), before: await pixels(page)};
  await page.fill('[data-p2d-deform]', '0'); await page.dispatchEvent('[data-p2d-deform]', 'change'); await settle(page, 500);
  d.after = await pixels(page); d.deformedZero = await page.textContent('[data-p2d-deformed]');
  d.profile = await page.$eval('[data-p2d-profile="top"]', s => ({chains: s.dataset.p2dChains, label: s.getAttribute('aria-label')}));
  d.legend = await page.textContent('[data-p2d-marks="top"]');
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.top = await page.$eval('[data-p2d-boundaries] tr[data-p2d-row="top"]', r => [...r.children].map(c => c.textContent));
  d.balance = await page.textContent('[data-p2d-balance]');
  d.noScroll = await noScroll(page);
  const p = rec.contact.pairs[0], nodes = u32(p.nodes), pr = f64(p.values.pressure), xy = f64(rec.mesh.nodes);
  let k = 0; for (let i = 1; i < pr.length; i++) if (pr[i] > pr[k]) k = i;
  d.peakAt = xy[2 * nodes[k]];
  const row = rec.boundary.rows.find(r => r.name === 'top');
  await page.screenshot({path: join(out, `b14-${v.name}.png`), fullPage: true});
  const ok = d.run === 'Run 1 matches the model' && /^deformed ×[\d.e+]+$/.test(d.deformed) && Number(d.scale) > 1 && d.before !== d.after &&
    d.deformedZero === 'deformed ×0' && d.profile.chains === '1' && Math.abs(d.peakAt) <= 0.125e-3 + 1e-12 &&
    d.profile.label.includes(`largest contact pressure ${six(row.pressure)} Pa`) && d.legend === `top: open ${pr.length - row.active}, in contact ${row.active}, unpaired 0` &&
    d.head.includes('force per depth, x (N/m)') && d.top[2] === six(row.fx) && d.top[3] === six(row.fy) &&
    /^Balance: applied \(0, 0\) N\/m, reaction \(.*\) N\/m, imbalance \(.*\) N\/m$/.test(d.balance) && d.noScroll &&
    !seen.console.length && !seen.pageErrors.length;
  record(`B14 cylinder on a block ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}
async function b15(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'slid with Coulomb friction');
  await page.click('[data-p2d-run]'); await settle(page, 400);
  const d = {asked: await page.textContent('[data-p2d-confirm]').catch(() => null)};
  await page.click('[data-p2d-confirm-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 400000});
  await settle(page, 800);
  d.max = await page.$eval('[data-p2d-time]', i => i.max);
  d.endLabel = await page.textContent('[data-p2d-time-label]');
  d.endLegend = await page.textContent('[data-p2d-marks="top"]');
  d.traction = await page.$('[data-p2d-profile-traction]') !== null;
  await page.selectOption('[data-p2d-field]', 'von_mises_stress'); await settle(page, 400);
  d.endAbsent = await page.$eval('[data-p2d-absent-note]', p => p.hidden);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 600);
  d.homeLabel = await page.textContent('[data-p2d-time-label]');
  d.homeLegend = await page.textContent('[data-p2d-marks="top"]');
  d.homeAbsent = await page.$eval('[data-p2d-absent-note]', p => p.hidden ? null : p.textContent);
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b15-${v.name}.png`), fullPage: true});
  const ok = /^This run takes about \d+ s .*Run it\?Run Not now$/.test(d.asked ?? '') && d.max === '19' &&
    /^step 20 of 20: load factor 1; top moved \(2, -0\.01\) mm$/.test(d.endLabel) && /^step 1 of 20: load factor 1; top moved \(0, -0\.01\) mm$/.test(d.homeLabel) &&
    /stick \d+, slip \d+/.test(d.endLegend) && d.endLegend !== d.homeLegend && d.traction && d.endAbsent === true &&
    d.homeAbsent === 'σ_vM is given at the last step only' && d.noScroll && seen.records.length === 1 && !seen.pageErrors.length;
  record(`B15 sliding cylinder ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}
async function b16(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'slid with Coulomb friction');
  await page.click('[data-p2d-run]'); await settle(page, 300);
  await page.click('[data-p2d-confirm-run]');
  await page.waitForSelector('[data-p2d-running]', {timeout: 10000});
  await settle(page, 1500);
  await openExample(page, 'pressed on an elastic block');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 400000});
  await settle(page, 1500);
  const d = {status: await page.textContent('[data-p2d-status]').catch(() => null), label: await page.textContent('[data-p2d-stale]').catch(() => null),
    noRun: await page.$('[data-p2d-canvas]') === null, detail: await page.textContent('#view-detail'), runEnabled: await page.$('[data-p2d-run]:not([disabled])') !== null};
  await page.screenshot({path: join(out, `b16-${v.name}.png`), fullPage: true});
  const ok = /Rigid cylinder pressed on an elastic block/.test(d.detail) && d.status === 'A run of an earlier document finished; its result was not kept.' &&
    d.label === null && d.noRun && d.runEnabled && seen.records.length === 0 && !seen.pageErrors.length;
  record(`B16 late answer ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}
const MM = '0 mm';
function blockOnLine(point = [MM, MM], normal = [0, 1]) {
  return {openphysics: '0.3', name: 'block on a line',
    geometry: {version: 1, components: {block: {dimension: '2d', length_unit: 'mm', depth: null,
      domain: {xmin: 0, xmax: 10, ymin: 0, ymax: 4}, background: {material: 'steel'}, features: [], finalize: 'later_wins', boundary_tags: []}}},
    materials: {steel: {youngs_modulus: '200 GPa', poisson_ratio: 0.3}}, mesh: {element_size: '1 mm'},
    physics: {press: {type: 'mechanics.contact2d', plane: 'strain', prescribed_displacement: {top: {y: '-0.004 mm'}, left: {x: MM}},
      contact: {floor: {slave: 'bottom', rigid_line: {point, normal}}}}}};
}
function heldOnLine(point) {
  const d = blockOnLine(point), p = d.physics.press;
  p.prescribed_displacement = {left: {x: MM}, right: {x: MM, y: MM}}; p.traction = {top: ['0 MPa', '-100 MPa']};
  return d;
}
function halfDisk(sides) {
  return {openphysics: '0.3', name: 'half disk',
    geometry: {version: 1, components: {c: {dimension: '2d', length_unit: 'mm', depth: null, domain: {xmin: -4, xmax: 4, ymin: 0, ymax: 4},
      background: {material: 'steel'}, features: [{name: 'air', type: 'rect', x: -5, y: -1, w: 10, h: 6, material: null},
        {name: 'disk', type: 'circle', cx: 0, cy: 4, r: 4, material: 'steel'}], finalize: 'later_wins',
      boundary_tags: [{tag: 'arc', select: {boundary: {between: ['disk', 'air']}}}]}}},
    materials: {steel: {youngs_modulus: '200 GPa', poisson_ratio: 0.3}},
    mesh: {element_size: '0.1 mm', controls: [{select: 'disk', circle_segment_count: sides}]},
    physics: {pair: {type: 'mechanics.contact2d', plane: 'strain', prescribed_displacement: {top: {x: MM, y: '-0.05 mm'}},
      contact: {arc: {slave: 'arc', rigid_line: {point: [MM, MM], normal: [0, 1]}}}}}};
}
function noPaired() {
  return {openphysics: '0.3', name: 'two blocks',
    geometry: {version: 1, components: {c: {dimension: '2d', length_unit: 'mm', depth: null, domain: {xmin: 0, xmax: 10, ymin: 0, ymax: 5.5},
      background: {material: 'steel'}, features: [
        {name: 'gap', type: 'rect', x: -1, y: 2.5, w: 12, h: 0.5, material: null},
        {name: 'upper', type: 'rect', x: 2, y: 3, w: 6, h: 2.5, material: 'brass'},
        {name: 'air_left', type: 'rect', x: -1, y: 3, w: 3, h: 3, material: null},
        {name: 'air_right', type: 'rect', x: 8, y: 3, w: 3, h: 3, material: null}], finalize: 'later_wins',
      boundary_tags: [{tag: 'lower_face', select: {boundary: {between: ['background', 'gap']}}},
        {tag: 'upper_face', select: {boundary: {between: ['upper', 'gap']}}}]}}},
    materials: {steel: {youngs_modulus: '200 GPa', poisson_ratio: 0.3}, brass: {youngs_modulus: '100 GPa', poisson_ratio: 0.34}},
    mesh: {element_size: '0.5 mm'},
    physics: {pair: {type: 'mechanics.contact2d', plane: 'strain',
      prescribed_displacement: {bottom: {x: MM, y: MM}, top: {x: MM, y: '-0.502 mm'}}, contact: {face: {slave: 'upper_face', master: 'bottom'}}}}};
}
async function editRow(page, row, values) {
  await page.click(`[data-p2d-select="${row}"]`); await settle(page, 300);
  for (const [name, value] of Object.entries(values)) await page.fill(`[data-ct-row="${row}"] input[name="${name}"]`, value);
  await page.click(`[data-ct-row="${row}"] button[type="submit"]`); await settle(page, 800);
}
const refusedAt = async (page, row) => ({form: await page.textContent(`[data-p2d-refused="${row}"]`).catch(() => null),
  others: await page.$$eval('[data-p2d-refused]', ps => ps.map(p => p.dataset.p2dRefused)),
  selected: await page.$eval(`[data-p2d-select="${row}"]`, l => l.getAttribute('aria-selected')),
  marked: await page.$$eval('[data-p2d-select]', ls => ls.filter(l => /⚠$/.test(l.textContent.trim())).map(l => l.dataset.p2dSelect))});
const refusalOf = (seen) => seen.statuses.filter(s => s.status === 'failed').at(-1)?.error ?? null;

async function b18(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  seen.statuses = [];
  page.on('response', async r => { if (/\/api\/physics2d\/runs\/[^/]+$/.test(r.url())) seen.statuses.push(await r.json()); });
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b18-line-${v.name}.json`, blockOnLine())); await settle(page, 1500);
  await editRow(page, 'contact.floor', {'Point (x, y)': '12 mm, 0 mm', 'Normal (x, y)': '-1, 0'});
  const d = {checked: await page.$('[data-p2d-refused]') === null};
  await runAndWait(page);
  const endOn = refusalOf(seen);
  d.endOn = {...await refusedAt(page, 'contact.floor'), code: endOn?.code, path: endOn?.path};
  await page.screenshot({path: join(out, `b18-end-on-${v.name}.png`), fullPage: true});
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b18-held-${v.name}.json`, heldOnLine([MM, '-1 mm']))); await settle(page, 1500);
  await runAndWait(page);
  d.before = await page.textContent('[data-p2d-stale]').catch(() => null);
  await editRow(page, 'contact.floor', {'Point (x, y)': '0 mm, 0 mm'});
  await runAndWait(page);
  const held = refusalOf(seen);
  d.held = {...await refusedAt(page, 'contact.floor'), code: held?.code, path: held?.path};
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b18-held-${v.name}.png`), fullPage: true});
  const ok = d.checked && d.endOn.code === 'E-DOMAIN' && d.endOn.path === 'physics.press.contact.floor.rigid_line.normal' &&
    d.endOn.form === endOn.detail && /the line is perpendicular to the slave \('bottom' has no extent along it\)/.test(d.endOn.form ?? '') &&
    JSON.stringify(d.endOn.others) === '["contact.floor"]' && d.endOn.selected === 'true' && JSON.stringify(d.endOn.marked) === '["contact.floor"]' &&
    d.before === 'Run 1 matches the model' && d.held.code === 'E-CONTRACT' && d.held.path === 'physics.press.contact' && d.held.form === held.detail &&
    /singular active-set system on the converged sets: redundant contact constraints/.test(d.held.form ?? '') &&
    JSON.stringify(d.held.others) === '["contact.floor"]' && d.held.selected === 'true' && JSON.stringify(d.held.marked) === '["contact.floor"]' &&
    d.noScroll && !seen.pageErrors.length;
  record(`B18 refusals reached by an edit ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}
async function warnedRow(page, row, pair) {
  return {notes: await page.$eval(`[data-p2d-boundaries] tr[data-p2d-row="${pair}"]`, r => r.lastElementChild.textContent),
    rows: await page.$$eval('[data-p2d-boundaries] tr.p2d-warned', rs => rs.map(r => r.dataset.p2dRow)),
    tree: await page.$$eval('[data-p2d-select][data-p2d-warned]', ls => ls.map(l => [l.dataset.p2dSelect, l.dataset.p2dWarned]))};
}
async function b19(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b19-disk-${v.name}.json`, halfDisk(32))); await settle(page, 1500);
  await runAndWait(page);
  const disk = seen.records.at(-1).warnings;
  const d = {disk: await warnedRow(page, 'contact.arc', 'arc'), diskErrors: seen.pageErrors.slice()};
  await page.screenshot({path: join(out, `b19-disk-${v.name}.png`), fullPage: true});
  await page.setInputFiles('[data-p2d-file]', await writeDoc(`b19-blocks-${v.name}.json`, noPaired())); await settle(page, 1500);
  await runAndWait(page);
  const blocks = seen.records.at(-1).warnings;
  d.blocks = await warnedRow(page, 'contact.face', 'face');
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b19-blocks-${v.name}.png`), fullPage: true});
  const one = (got, w, row, pair) => w.length === 1 && got.notes === `${w[0].code}: ${w[0].message}` && JSON.stringify(got.rows) === JSON.stringify([pair]) &&
    JSON.stringify(got.tree) === JSON.stringify([[row, w[0].code]]);
  const ok = disk[0]?.code === 'W-CONTACT-CIRCLE-SIDES' && one(d.disk, disk, 'contact.arc', 'arc') &&
    blocks[0]?.code === 'W-CONTACT-NO-PAIRED' && one(d.blocks, blocks, 'contact.face', 'face') && d.noScroll && !seen.pageErrors.length;
  record(`B19 warnings on their pair rows ${v.name}`, ok, {...d, diskWarnings: disk, blocksWarnings: blocks, pageErrors: seen.pageErrors});
  await page.close();
}
const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('14')) await b14(browser, v);
    if (only.includes('15')) await b15(browser, v);
    if (only.includes('16')) await b16(browser, v);
    if (only.includes('18')) await b18(browser, v);
    if (only.includes('19')) await b19(browser, v);
  }
  report.checks.B17 = {ok: null, note: 'registered, not met: no document that does not settle was found'};
  console.log('NOT RUN B17 (registered, not met: no document that does not settle was found)');
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
