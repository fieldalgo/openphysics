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
//      shows no run and the status line says the earlier run was cancelled (opening another document cancels it).
//  B17 (a run that does not settle, with its step words and next step) is registered, not met: no document that does
//      not settle was found; the node tests and the pytest file check the words on a forced refusal.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=14,15,16 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-contact-browser';
const only = (process.env.B || '14,15,16').split(',');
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
  const ok = /Rigid cylinder pressed on an elastic block/.test(d.detail) && d.status === 'The run of the document open before was cancelled.' &&
    d.label === null && d.noRun && d.runEnabled && seen.records.length === 0 && !seen.pageErrors.length;
  record(`B16 late answer ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}
const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('14')) await b14(browser, v);
    if (only.includes('15')) await b15(browser, v);
    if (only.includes('16')) await b16(browser, v);
  }
  report.checks.B17 = {ok: null, note: 'registered, not met: no document that does not settle was found'};
  console.log('NOT RUN B17 (registered, not met: no document that does not settle was found)');
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
