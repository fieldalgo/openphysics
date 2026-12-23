// Real-browser checks of Studio's 2D physics page with the variably saturated flow (Richards) adapter.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running on its own port:
//   python -m simcase.studio --no-browser --port 8791 &
//   node tools/studio_browser/physics2d_richards_browser.mjs http://127.0.0.1:8791 out-dir
// Pre-registered checks (2026-12-23, with amendment 1), each at 1440 × 900 and 390 × 844:
//  B22 the shipped example opened from the Problem types menu and run; the slider at the last time; the water balance
//      line shown in the values; the seepage face's active nodes shown at its row (count and graph against time).
//  B23 n changed on the soil row: both curves redraw, and Apply writes only that key (the saved session's document).
//  B24 rain without gravity: ĝ set to [0, 0] on the gravity row is refused there before a run (the tree marks it, its
//      settings show the kind's words, Run starts nothing).
//  B25 the pond column (the box ticked) on a 30 × 120 mesh: the check names the second solve's cost and the shared
//      confirmation asks first; after the run the resolution check's change is shown with the kind's meaning
//      sentence beside it.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=22,23,24,25 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8791';
const out = process.argv[3] || 'physics2d-richards-browser';
const only = (process.env.B || '22,23,24,25').split(',');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const MEANING = 'the run on this mesh may be off by about 2 to 3 times this change';

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], records: [], runs: 0};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/\/api\/physics2d\/run$/.test(r.url())) seen.runs++; });
  page.on('response', async r => { if (/\/api\/physics2d\/runs\/[^/]+\/record$/.test(r.url())) seen.records.push(await r.json()); });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')].some(o => /A pond over a soil column/.test(o.textContent)), null, {timeout: 30000});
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
async function runAndWait(page, timeout = 300000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 600);
}
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);
const errors = (seen, csp) => [...seen.console, ...seen.pageErrors, ...csp];
async function selectRow(page, key) { await page.click(`[data-p2d-select="${key}"]`); await settle(page, 300); }
const values = page => page.$$eval('[data-p2d-values] tr', rs => Object.fromEntries(rs.map(r => [r.children[0].textContent, r.children[1].textContent])));
async function savedDocument(page, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-${name}.json`);
  await download.saveAs(file);
  return JSON.parse(await readFile(file, 'utf8')).document;
}

async function b22(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'flow.richards2d', 'Variably saturated flow (Richards)');
  await runAndWait(page);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('End'); await settle(page, 400);
  const d = {run: await page.textContent('[data-p2d-stale]'), label: await page.textContent('[data-p2d-time-label]'),
    balance: (await values(page))['Water balance'] ?? null};
  await selectRow(page, 'boundary.right');
  d.seepage = await page.textContent('[data-r2d-seepage]').catch(() => null);
  d.graph = !!(await page.$('[data-r2d-seepage-graph]'));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b22-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.run === 'Run 1 matches the model' && d.label === 't = 21600 s (instant 73 of 73)' &&
    /^inflow -?[\d.e-]+ m², stored-water change -?[\d.e-]+ m², residual -?[\d.e-]+ of the step scale/.test(d.balance ?? '') &&
    /seepage: 1 of 11 nodes active at the end; first active at 0 s/.test(d.seepage ?? '') && d.graph && d.noScroll &&
    !errors(seen, csp).length;
  record(`B22 example ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

async function b23(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'Rain on a soil block');
  await selectRow(page, 'soil');
  const paths = () => page.$$eval('[data-r2d-curve-path]', ps => ps.map(p => p.getAttribute('points')));
  const before = await paths();
  await page.fill('[data-r2d-row="soil"] input[name="n, van Genuchten exponent"]', '1.6');
  await page.click('[data-r2d-row="soil"] button[type="submit"]'); await settle(page, 800);
  const after = await paths();
  const doc = await savedDocument(page, `b23-${v.name}`);
  const example = JSON.parse(await readFile(new URL('../../examples/simcase/richards_rain_ditch.json', import.meta.url), 'utf8'));
  example.physics.flow.soil_model.van_genuchten_exponent = 1.6;
  const d = {curves: [before.length, after.length], changed: before.map((p, i) => p !== after[i]), onlyThatKey: JSON.stringify(doc) === JSON.stringify(example),
    noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b23-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = before.length === 2 && after.length === 2 && d.changed.every(Boolean) && d.onlyThatKey && d.noScroll && !errors(seen, csp).length;
  record(`B23 soil n ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

async function b24(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'Rain on a soil block');
  await selectRow(page, 'gravity');
  await page.fill('[data-r2d-gravity] input[name="y"]', '0');
  await page.click('[data-r2d-gravity] button[type="submit"]'); await settle(page, 1200);
  const marked = await page.textContent('[data-p2d-select="gravity"]');
  const refused = await page.textContent('[data-p2d-refused="gravity"]').catch(() => null);
  await page.click('[data-p2d-run]'); await settle(page, 1500);
  const d = {marked, refused, runs: seen.runs, records: seen.records.length, noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b24-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = /⚠/.test(marked) && /rainfall_rate/.test(refused ?? '') && /gravity/.test(refused ?? '') && d.runs === 0 &&
    d.records === 0 && d.noScroll && !errors(seen, csp).length;
  record(`B24 rain without gravity ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

async function b25(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'A pond over a soil column');
  await selectRow(page, 'mesh');
  await page.fill('[data-r2d-subdivision] input[name="nx"]', '30');
  await page.fill('[data-r2d-subdivision] input[name="ny"]', '120');
  await page.click('[data-r2d-subdivision] button[type="submit"]'); await settle(page, 1200);
  const cost = await page.textContent('[data-p2d-check-line]').catch(() => null);
  await page.click('[data-p2d-run]'); await settle(page, 500);
  const confirm = await page.textContent('[data-p2d-confirm]').catch(() => null);
  await page.click('[data-p2d-confirm-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 300000});
  await settle(page, 600);
  const rows = await values(page);
  const rec = seen.records.at(-1);
  const d = {cost, confirm, change: rows['Resolution check: relative change'] ?? null, verdict: rows['Resolution check: verdict'] ?? null,
    meaning: rec?.richards?.resolution_check?.meaning ?? null, noScroll: await noScroll(page)};
  await page.screenshot({path: join(out, `b25-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = /about 9 times the run/.test(cost ?? '') && /This run takes about \d+ s/.test(confirm ?? '') &&
    d.meaning === MEANING && (d.change ?? '').endsWith(`: ${MEANING}`) && /the change (stayed below|exceeds) 5 %/.test(d.verdict ?? '') &&
    d.noScroll && !errors(seen, csp).length;
  record(`B25 resolution check ${v.name}`, ok, {...d, errors: errors(seen, csp)});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('22')) await b22(browser, v);
    if (only.includes('23')) await b23(browser, v);
    if (only.includes('24')) await b24(browser, v);
    if (only.includes('25')) await b25(browser, v);
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
