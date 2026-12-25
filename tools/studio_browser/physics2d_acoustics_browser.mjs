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
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=14,15,16,17 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-acoustics-browser';
const only = (process.env.B || '14,15,16,17').split(',');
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

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('14')) await b14(browser, v);
    if (only.includes('15')) await b15(browser, v);
    if (only.includes('16')) await b16(browser, v);
    if (only.includes('17')) await b17(browser, v);
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
