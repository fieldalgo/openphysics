// Real-browser checks of Studio's 2D physics page with the porous-media adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_porous_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-22), each at 1440 × 900 and 390 × 844:
//  B4  the sheet-pile seepage opened from the Problem types menu, the upstream pressure edited through its row, run:
//      the run labelled current; the pore pressure the default field and every field painted with its colour bar;
//      the per-triangle arrows on and off; the probe reads p in Pa and q; a streamline from a seed in the ground;
//      the boundary table (upstream, downstream) in m²/s; the flow balance line; Save and Open give a version 1
//      session holding the run; no horizontal scroll; no console error or CSP violation.
//  B5  the drained layer (flow.darcy_transient2d) opened from the Problem types menu, run: a time slider of 101 kept
//      instants at the last one; Home moves it to the first instant with the keyboard (its words change, the map
//      and the boundary row change, the history marks the instant); End returns; the history draws the top's
//      outward flow rate against time; the probe reads p at the instant; "fields kept at 101 of 401 instants" beside the
//      slider and in the saved session; the colour range over all instants by default, at the instant when chosen,
//      the legend saying which; Save and Open keep the run; no horizontal
//      scroll; no console error or CSP violation.
//  B6  Terzaghi's column (mechanics.poroelasticity2d) opened from the Problem types menu, the top traction edited
//      through its Mechanics row, run: twelve fields, the vertical displacement and σ'yy painted; the boundary table
//      with the reactions, applied forces and mean displacements; the slider moves to the first instant and back;
//      Over time draws the largest displacement; Save and Open keep the run; no horizontal scroll; no console error.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-porous-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  page.on('dialog', d => d.accept());   // another document may take the place of an edited one
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForSelector('[data-p2d-example] option[value="5"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
async function openType(page, type, words) {
  await page.selectOption('[data-p2d-type]', type);
  await page.waitForFunction(w => document.getElementById('view-detail')?.textContent.includes(w), words, {timeout: 10000});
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
const canvasBox = page => page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });

async function b4(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'flow.darcy2d', 'Darcy flow (steady)');
  await page.click('[data-p2d-select="boundaries.upstream"]');
  await page.waitForSelector('[data-pm-boundary]');
  await page.fill('[data-pm-boundary] [name="value"]', '30 kPa');
  await page.click('[data-pm-boundary] button[type="submit"]'); await settle(page, 800);
  const edited = await page.textContent('[data-p2d-select="boundaries.upstream"]');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const d = {edited, label: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value), fields: {}};
  for (const f of await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    d.fields[f] = {painted: await painted(page), bar: [await page.textContent('[data-p2d-bar-min]'), await page.textContent('[data-p2d-bar-max]')]};
  }
  await page.selectOption('[data-p2d-field]', 'pore_pressure'); await settle(page);
  const withArrows = await pixels(page);
  await page.uncheck('[data-p2d-arrows]'); await settle(page);
  const without = await pixels(page);
  await page.check('[data-p2d-arrows]'); await settle(page);
  let box = await canvasBox(page);
  await page.mouse.click(box.x + box.w * 0.3, box.y + box.h * 0.5); await settle(page);
  d.probe = await page.textContent('[data-p2d-probe]');
  await page.check('[data-p2d-click][value="seed"]');
  box = await canvasBox(page);
  await page.mouse.click(box.x + box.w * 0.3, box.y + box.h * 0.5); await settle(page, 400);
  d.streamline = await page.textContent('[data-p2d-probe]');
  d.boundaries = await page.$$eval('[data-p2d-boundaries] tbody tr th', rs => rs.map(r => r.textContent));
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.balance = await page.textContent('[data-p2d-balance]').catch(() => null);
  d.values = await page.$$eval('[data-p2d-values] th', rs => rs.map(r => r.textContent));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b4-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-b4-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  const csp = await page.evaluate(() => window.__csp);
  const ok = /Pore pressure 30 kPa/.test(d.edited) && d.label === 'Run 1 matches the model' && d.field === 'pore_pressure' &&
    Object.keys(d.fields).length === 4 && Object.values(d.fields).every(f => f.painted > 1000 && f.bar.every(Boolean)) &&
    withArrows !== without && /^p = [-\d.e+]+ Pa; q = \(/.test(d.probe) && /Streamline from .*: [1-9]\d* steps/.test(d.streamline) &&
    d.boundaries.join() === 'upstream,downstream' && d.head.some(h => /m²\/s/.test(h)) &&
    /^Balance: sum of the outward flow rates .* m²\/s; .* of the largest inflow/.test(d.balance ?? '') &&
    d.values.includes('Balance residual (engine)') && d.noScroll &&
    saved.version === 1 && saved.runs.length === 1 && saved.runs[0].adapter === 'porous2d' && d.reopened === 'Run 1 matches the model' &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B4 sheet pile ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b5(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'flow.darcy_transient2d', 'Darcy flow in time (storage)');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  const state = async () => ({label: await page.textContent('[data-p2d-time-label]'), value: await page.$eval('[data-p2d-time]', i => i.value),
    text: await page.$eval('[data-p2d-time]', i => i.getAttribute('aria-valuetext')), pixels: await pixels(page),
    row: await page.$eval('[data-p2d-boundaries] tbody tr td', td => td.textContent), at: await page.$eval('[data-p2d-history-at]', l => l.getAttribute('x1'))});
  const d = {run: await page.textContent('[data-p2d-stale]'), last: await state(), kept: await page.textContent('[data-p2d-kept]').catch(() => null),
    rangeAll: await page.textContent('[data-p2d-range-note]')};
  await page.selectOption('[data-p2d-range]', 'instant'); await settle(page, 400);
  d.rangeInstant = await page.textContent('[data-p2d-range-note]');
  d.barInstant = await page.textContent('[data-p2d-bar-max]');
  await page.selectOption('[data-p2d-range]', 'all'); await settle(page, 400);
  d.barAll = await page.textContent('[data-p2d-bar-max]');
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = await state();
  d.focusKept = await page.evaluate(() => document.activeElement?.matches('[data-p2d-time]') ?? false);
  await page.keyboard.press('ArrowRight'); await settle(page, 400);
  d.second = await state();
  await page.keyboard.press('End'); await settle(page, 400);
  d.back = await state();
  d.series = await page.$$eval('svg.p2d-history polyline', ps => ps.length);
  d.historyLabel = await page.$eval('svg.p2d-history', s => s.getAttribute('aria-label'));
  const box = await canvasBox(page);
  await page.mouse.click(box.x + box.w * 0.5, box.y + box.h * 0.5); await settle(page);
  d.probe = await page.textContent('[data-p2d-probe]');
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b5-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-b5-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.kept === 'fields, boundary rows and values kept at 101 of 401 instants (evenly spaced); the Over time history has every instant' &&
    /^Colour range over all 101 instants: /.test(d.rangeAll ?? '') && /^Colour range at this instant: /.test(d.rangeInstant ?? '') &&
    d.barInstant !== d.barAll && saved.runs[0].time.note === d.kept &&
    d.run === 'Run 1 matches the model' && d.last.value === '100' && /^t = 40 s \(instant 101 of 101\)$/.test(d.last.label) &&
    d.first.value === '0' && /^t = 0 s \(instant 1 of 101\)$/.test(d.first.label) && d.first.text === d.first.label &&
    d.first.pixels !== d.last.pixels && d.first.row !== d.last.row && d.first.at !== d.last.at && d.focusKept &&
    /^t = 0\.4 s \(instant 2 of 101\)$/.test(d.second.label) && d.back.value === '100' && d.back.pixels === d.last.pixels &&
    d.series === 1 && /^Outward flow rate per depth of each named boundary: top from/.test(d.historyLabel ?? '') &&
    /^p = [-\d.e+]+ Pa; q = \(/.test(d.probe) && d.noScroll &&
    saved.runs.length === 1 && saved.runs[0].time.values.length === 101 && d.reopened === 'Run 1 matches the model' &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B5 drained layer ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b6(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'mechanics.poroelasticity2d', 'Poroelastic consolidation (Biot)');
  await page.click('[data-p2d-select="mechanics.top"]');
  await page.waitForSelector('[data-pm-mechanics]');
  await page.fill('[data-pm-mechanics] [name="y"]', '-20 kPa');
  await page.click('[data-pm-mechanics] button[type="submit"]'); await settle(page, 800);
  const edited = await page.textContent('[data-p2d-select="mechanics.top"]');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  const d = {edited, run: await page.textContent('[data-p2d-stale]'), fields: await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))};
  d.painted = {};
  for (const f of ['displacement_y', 'effective_stress_yy']) { await page.selectOption('[data-p2d-field]', f); await settle(page); d.painted[f] = {n: await painted(page), bar: await page.textContent('[data-p2d-bar-min]')}; }
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.bottom = await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.map(r => [...r.children].map(c => c.textContent)).find(r => r[0] === 'bottom'));
  const last = await pixels(page);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = {label: await page.textContent('[data-p2d-time-label]'), pixels: await pixels(page)};
  await page.keyboard.press('End'); await settle(page, 400);
  d.back = await pixels(page);
  d.history = await page.$eval('svg.p2d-history', s => s.getAttribute('aria-label'));
  d.heading = await page.$$eval('h3', hs => hs.map(h => h.textContent));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b6-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-b6-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  const csp = await page.evaluate(() => window.__csp);
  const ok = /Traction \(x 0 Pa, y -20 kPa\)/.test(d.edited) && d.run === 'Run 1 matches the model' && d.fields.length === 12 &&
    Object.values(d.painted).every(p => p.n > 1000 && p.bar) && d.head.length === 8 && d.head.includes('reaction force y per depth (N/m)') &&
    !!d.bottom && Math.abs(Number(d.bottom[3]) - 2500) < 1e-6 * 2500 &&
    /^t = 0 s \(instant 1 of 101\)$/.test(d.first.label) && d.first.pixels !== last && d.back === last &&
    /^Largest displacement \|u\|: largest \|u\| from 0 to /.test(d.history ?? '') && d.heading.includes('Over time') && d.noScroll &&
    saved.runs.length === 1 && saved.runs[0].kind === 'mechanics.poroelasticity2d' && d.reopened === 'Run 1 matches the model' &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B6 Terzaghi ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) { await b4(browser, v); await b5(browser, v); await b6(browser, v); }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
