// Real-browser checks of Studio's 2D physics page with the conjugate heat adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_conjugate_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-22), each at 1440 × 900 and 390 × 844:
//  B1  the chip example opened from the Problem types menu, run: the run labelled current; the temperature the default
//      field and every field painted with its colour bar; arrows on and off; the probe reads T in K; the boundary
//      table (left, right, …) with W/m; the energy balance line; the values (relative energy balance); one warning, the
//      pressure drop's, accepted in the document (since the example accepts it); no other;
//      Save and Open give a version 1 session holding the run; no horizontal scroll; no console error or CSP violation.
//  B2  a warning: element order P1 set through its row, run: W-CELL-PECLET-P1-SUPG listed with its path, the
//      element order row marked in the tree, and the warning's button selects that row.
//  B2e the energy-balance warning (added 2026-12-22): the chip at 1 mm (P2) gives W-ENERGY-BALANCE at
//      mesh.element_size, and the element size row is marked; since 2026-12-23 also W-TEMPERATURE-OUTSIDE-DATA there
//      (the chip falls to 299.84 K below its 300 K inlet).
//  B1  also probes a point in the chip: u = (0, 0), and the speed's legend says a solid's 0 is not a fluid at rest.
//  B3  a refused document (the chip with silicon's thermal_conductivity removed) opened from a file: the reader's
//      words at materials.silicon, the tree row marked, and Run solves nothing (no run request is sent).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-conjugate-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const TYPE = 'thermal.conjugate2d';

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  page.on('dialog', d => d.accept());   // another document may take the place of an edited one
  const seen = {console: [], pageErrors: [], runs: 0};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (r.method() === 'POST' && r.url().endsWith('/api/physics2d/run')) seen.runs++; });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForSelector('[data-p2d-example] option[value="4"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
/** the chip example, opened by choosing its type in the Problem types menu (another adapter's first example) */
async function openChip(page) {
  await page.selectOption('[data-p2d-type]', TYPE);
  await page.waitForFunction(() => /Conjugate heat transfer/.test(document.getElementById('view-detail')?.textContent ?? ''), null, {timeout: 10000});
  await settle(page, 600);
}
const painted = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
async function runAndWait(page, timeout = 180000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
}
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);

// the warnings that the document does not accept; the example accepts W-PRESSURE-DROP-MESH with a reason
const openWarnings = async page => (await page.$$eval('[data-p2d-warning]', ws => ws.map(w => [w.dataset.p2dWarning, w.textContent])))
  .filter(([, text]) => !text.includes('(accepted in the document: '));

async function b1(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openChip(page);
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const d = {label: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value)};
  d.fields = {};
  for (const f of await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    d.fields[f] = {painted: await painted(page), bar: [await page.textContent('[data-p2d-bar-min]'), await page.textContent('[data-p2d-bar-max]')]};
  }
  await page.selectOption('[data-p2d-field]', 'temperature'); await settle(page);
  const withArrows = await pixels(page);
  await page.uncheck('[data-p2d-arrows]'); await settle(page);
  const without = await pixels(page);
  await page.check('[data-p2d-arrows]'); await settle(page);
  const box = await page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
  await page.mouse.click(box.x + box.w * 0.37, box.y + box.h * 0.5); await settle(page);
  d.probe = await page.textContent('[data-p2d-probe]');
  // a point in the chip (x 7.5 mm, y 0.5 mm): the solid carries no flow, and the speed's legend says so
  const box2 = await page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
  const scale = Math.min((box2.w - 24) / 20e-3, (box2.h - 24) / 3e-3);
  await page.mouse.click(box2.x + box2.w / 2 + (7.5e-3 - 10e-3) * scale, box2.y + box2.h / 2 - (0.5e-3 - 1.5e-3) * scale); await settle(page);
  d.solidProbe = await page.textContent('[data-p2d-probe]');
  await page.selectOption('[data-p2d-field]', 'speed'); await settle(page);
  d.speedNote = await page.$$eval('.p2d-menus ~ p.note', ps => ps.map(p => p.textContent).join(' | '));
  await page.selectOption('[data-p2d-field]', 'temperature'); await settle(page);
  d.boundaries = await page.$$eval('[data-p2d-boundaries] tbody tr th', rs => rs.map(r => r.textContent));
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.balance = await page.textContent('[data-p2d-balance]').catch(() => null);
  d.values = await page.$$eval('[data-p2d-values] th', rs => rs.map(r => r.textContent));
  // the chip accepts W-PRESSURE-DROP-MESH in its document (its pressure drop is not what it shows): listed as accepted,
  // and no other warning
  d.warnings = await page.$$eval('[data-p2d-warning]', ws => ws.map(w => [w.dataset.p2dWarning, w.textContent]));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b1-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.label === 'Run 1 matches the model' && d.field === 'temperature' && Object.keys(d.fields).length === 6 &&
    Object.values(d.fields).every(f => f.painted > 1000 && f.bar.every(Boolean)) && withArrows !== without &&
    /^T = [-\d.e+]+ K; u = \(/.test(d.probe) && /; u = \(0, 0\) m\/s at x = 0\.007\d* m, y = 0\.000[4-6]\d* m$/.test(d.solidProbe ?? '') &&
    /the solids carry no flow: the map shows 0 there, which is not a fluid at rest/.test(d.speedNote ?? '') && ['bottom', 'left', 'right', 'top'].every(n => d.boundaries.includes(n)) &&
    d.head.some(h => /\(W\/m\)/.test(h)) && /^Balance: source .* W\/m \+ heat in by conduction .* − enthalpy out .* = .*; .* of the largest term$/.test(d.balance ?? '') &&
    d.values.includes('Relative energy balance') && d.warnings.length === 1 && d.warnings[0][0] === 'W-PRESSURE-DROP-MESH' && /\(accepted in the document: /.test(d.warnings[0][1]) && d.noScroll &&
    saved.version === 1 && saved.application === 'physics2d' && saved.runs.length === 1 && saved.runs[0].adapter === 'conjugate2d' &&
    d.reopened === 'Run 1 matches the model' && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B1 chip ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b2(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openChip(page);
  await page.click('[data-p2d-select="element_order"]');
  await page.waitForSelector('[data-cj-order]');
  await page.selectOption('[data-cj-order] [name="order"]', '1');
  await page.click('[data-cj-order] button[type="submit"]'); await settle(page, 800);
  await runAndWait(page);
  const d = {warnings: await openWarnings(page)};
  d.marked = await page.$$eval('[data-p2d-warned]', rs => rs.map(r => [r.dataset.p2dSelect, r.dataset.p2dWarned])).then(notAcceptedRows);
  await page.click('[data-p2d-select="flow_model"]'); await settle(page);
  await page.click('[data-p2d-warning-row]'); await settle(page, 400);
  d.selected = await page.$eval('[data-p2d-select][aria-selected="true"]', e => e.dataset.p2dSelect);
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b2-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.warnings.length === 1 && d.warnings[0][0] === 'W-CELL-PECLET-P1-SUPG' && /P1 with SUPG/.test(d.warnings[0][1]) &&
    /at physics\.cooling\.element_order/.test(d.warnings[0][1]) &&
    d.marked.length === 1 && d.marked[0][0] === 'element_order' && d.marked[0][1] === 'W-CELL-PECLET-P1-SUPG' &&
    d.selected === 'element_order' && d.noScroll && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B2 warning ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b2e(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openChip(page);
  await page.click('[data-p2d-select="element_size"]');
  await page.waitForSelector('[data-cj-size]');
  await page.fill('[data-cj-size] [name="element_size"]', '1 mm');
  await page.click('[data-cj-size] button[type="submit"]'); await settle(page, 800);
  await runAndWait(page);
  const d = {warnings: await openWarnings(page),
    marked: await page.$$eval('[data-p2d-warned]', rs => rs.map(r => [r.dataset.p2dSelect, r.dataset.p2dWarned])).then(notAcceptedRows)};
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.warnings.length === 2 && d.warnings[1][0] === 'W-TEMPERATURE-OUTSIDE-DATA' && d.warnings[0][0] === 'W-ENERGY-BALANCE' && /at mesh\.element_size/.test(d.warnings[0][1]) &&
    d.marked.length === 1 && d.marked[0][0] === 'element_size' && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B2e energy warning ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b3(browser, v, chipDoc) {
  const {page, seen} = await openPage(browser, v.viewport);
  const bad = JSON.parse(JSON.stringify(chipDoc));
  delete bad.materials.silicon.thermal_conductivity;
  const file = join(out, 'refused-chip.json');
  await writeFile(file, JSON.stringify(bad), 'utf8');
  await page.setInputFiles('[data-p2d-file]', file);
  await page.waitForFunction(() => !!document.querySelector('[data-p2d-refused]'), null, {timeout: 10000});
  const runsBefore = seen.runs;
  await page.click('[data-p2d-select="materials.silicon"]'); await settle(page);
  const d = {refused: await page.$eval('[data-p2d-refused]', e => [e.dataset.p2dRefused, e.textContent]).catch(() => null)};
  d.row = await page.textContent('[data-p2d-select="materials.silicon"]');
  await page.click('[data-p2d-run]'); await settle(page, 1500);
  d.runRequests = seen.runs - runsBefore;
  d.run = await page.$('[data-p2d-stale]') !== null;
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b3-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = !!d.refused && d.refused[0] === 'materials.silicon' && /thermal_conductivity/.test(d.refused[1]) && /⚠/.test(d.row) &&
    d.runRequests === 0 && !d.run && d.noScroll && !seen.pageErrors.length && !csp.length;
  record(`B3 refused ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

/** The tree rows marked by a warning other than the pressure drop's, which the chip's document accepts. */
const notAcceptedRows = rs => rs.filter(([, codes]) => codes !== 'W-PRESSURE-DROP-MESH');
const browser = await chromium.launch();
try {
  const shipped = await (await fetch(base + '/static/physics2d-conjugate-examples.json')).json();
  for (const v of VIEWPORTS) {
    await b1(browser, v);
    await b2(browser, v);
    await b2e(browser, v);
    await b3(browser, v, shipped[0].document);
  }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
