// Real-browser checks of Studio's 2D physics page with Navier–Stokes flow in time (flow.transient_navier_stokes2d).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_transient_flow_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (B, 2026-12-22), at 1440 × 900, 1280 × 800 and 390 × 844:
//  the start-up example opened (its title names its study step); the initial velocity and the study grid edited
//  through their rows; run: the slider at the last instant; Home and End move it by keyboard (its words, the map, the
//  left boundary's row and the history's mark change); Over time draws three histories (flow rates, wall forces,
//  the Newton residual) and History → from the shown instant draws fewer points, all instants as before; every field painted at two instants (|u|, u_x and p differ
//  between them; u_y is zero by symmetry); Over time draws one series per
//  name; a run cancelled while it solves keeps no record; Save at the first instant and Open keep the run and that
//  instant (the same document reopened shows the instant shown when saved); no horizontal scroll; no
//  console error or CSP violation.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-transient-flow-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '1280', viewport: {width: 1280, height: 800}},
  {name: '390', viewport: {width: 390, height: 844}}];
const painted = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);

async function openStartup(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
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
  const value = await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => /^Start-up of channel flow/.test(o.textContent))?.value, null, {timeout: 30000}).then(h => h.jsonValue());
  const title = await page.$eval(`[data-p2d-example] option[value="${value}"]`, o => o.textContent);
  await page.selectOption('[data-p2d-example]', value);
  await page.waitForFunction(() => document.getElementById('view-detail')?.textContent.includes('Navier–Stokes flow in time'), null, {timeout: 10000});
  await settle(page, 600);
  return {page, seen, title};
}
async function editRow(page, row, form, values) {
  await page.click(`[data-p2d-select="${row}"]`);
  await page.waitForSelector(form);
  for (const [name, value] of Object.entries(values)) await page.fill(`${form} [name="${name}"]`, String(value));
  await page.click(`${form} button[type="submit"]`); await settle(page, 800);
  return page.textContent(`[data-p2d-select="${row}"]`);
}
async function runAndWait(page, timeout = 180000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
}

async function check(browser, v) {
  const {page, seen, title} = await openStartup(browser, v.viewport);
  const d = {title};
  d.initial = await editRow(page, 'initial_velocity', '[data-flow-initial]', {c0: '0.01 m/s', c1: '0 m/s'});
  d.study = await editRow(page, 'study', '[data-flow-study]', {start: 0, step: 0.05, count: 50});
  // a run cancelled while it solves keeps no record
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 10000});
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 20000}); await settle(page, 400);
  d.cancelled = await page.textContent('[data-p2d-status]').catch(() => null);
  d.cancelledTime = await page.$('[data-p2d-time]').then(Boolean);
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  const state = async () => ({label: await page.textContent('[data-p2d-time-label]'), value: await page.$eval('[data-p2d-time]', i => i.value),
    pixels: await pixels(page), row: await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.find(r => r.querySelector('th')?.textContent === 'left')?.querySelector('td')?.textContent),
    at: await page.$eval('[data-p2d-history-at]', l => l.getAttribute('x1'))});
  d.run = await page.textContent('[data-p2d-stale]');
  d.last = await state();
  d.fields = {};
  const fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  for (const f of fields) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    d.fields[f] = {last: await painted(page), lastHash: await pixels(page)};
  }
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = await state();
  for (const f of fields) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    d.fields[f].first = await painted(page); d.fields[f].firstHash = await pixels(page);
  }
  await page.selectOption('[data-p2d-field]', 'speed'); await settle(page);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('End'); await settle(page, 400);
  d.back = await state();
  d.series = await page.$$eval('svg.p2d-history polyline', ps => ps.length);
  d.histories = await page.$$eval('[data-p2d-history-title]', ps => ps.map(p => p.textContent));
  // the Newton residual history starts closed; opened, it stays open when the page draws again
  const details = () => page.$$eval('[data-p2d-history-details]', ds => ds.map(x => [x.open, x.querySelector('summary').textContent]));
  d.collapsed = await details();
  d.streamlineWords = await page.$$eval('[data-p2d-clear], [data-p2d-click][value="seed"]', es => es.map(e => (e.closest('label') ?? e).textContent.trim()));
  await page.click('[data-p2d-history-details] summary'); await settle(page, 200);
  await page.$eval('[data-p2d-time]', i => { i.value = '30'; i.dispatchEvent(new Event('input', {bubbles: true})); }); await settle(page, 400);
  d.reopenedDetails = await details();
  const points = () => page.$$eval('svg.p2d-history polyline', ps => ps.map(p => p.getAttribute('points').trim().split(' ').length));
  d.pointsAll = await points();
  // the history from the shown instant: the slider at instant 26 (t = 1.3 s), then all instants again
  await page.$eval('[data-p2d-time]', i => { i.value = '25'; i.dispatchEvent(new Event('input', {bubbles: true})); }); await settle(page, 400);
  await page.selectOption('[data-p2d-history-range]', 'from'); await settle(page, 400);
  d.from = await page.textContent('[data-p2d-history-from]').catch(() => null);
  d.pointsFrom = await points();
  await page.selectOption('[data-p2d-history-range]', 'all'); await settle(page, 400);
  d.pointsAgain = await points();
  d.fromAfterAll = await page.$('[data-p2d-history-from]').then(Boolean);
  d.note = await page.textContent('[data-p2d-boundary-note]').catch(() => page.textContent('[data-p2d-boundaries] + p').catch(() => null));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `transient-${v.name}.png`), fullPage: true});
  // the session is saved at the first instant: the same document reopened shows the instant shown when saved
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 400);
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-transient-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  d.reopenedSlider = await page.$eval('[data-p2d-time]', i => [i.min, i.max, i.value]).catch(() => null);
  // another example opened in the same tab after the run: the earlier map's resize observer is gone, so a resize
  // draws nothing of the earlier record (no page error)
  const other = await page.$$eval('[data-p2d-example] option', os => os.map(o => [o.value, o.textContent]).find(([v, t]) => v && !/^Start-up of channel flow/.test(t)));
  // the run is kept, so opening another example asks first: answered yes, and the page must then show that example
  let asked = 0; const accept = dl => { asked++; dl.accept(); }; page.on('dialog', accept);
  await page.selectOption('[data-p2d-example]', other[0]); await settle(page, 800);
  page.off('dialog', accept);
  const shown = await page.textContent('#view-detail').catch(() => '');
  await page.setViewportSize({width: v.viewport.width - 40, height: v.viewport.height}); await settle(page, 400);
  await page.setViewportSize(v.viewport); await settle(page, 400);
  d.otherExample = {title: other[1], errors: seen.pageErrors.length, asked, shown: shown.includes(other[1])};
  const csp = await page.evaluate(() => window.__csp);
  const ok = /step 0\.025 s, 100 steps/.test(d.title) && /\(0\.01 m\/s, 0 m\/s\)/.test(d.initial) &&
    /from 0 s, step 0\.05 s, 50 steps \(to 2\.5 s\)/.test(d.study) && /cancelled/i.test(d.cancelled ?? '') && !d.cancelledTime &&
    d.run === 'Run 1 matches the model' && d.last.value === '49' && /^t = 2\.5 s \(instant 50 of 50\)$/.test(d.last.label) &&
    d.first.value === '0' && /^t = 0\.05 s \(instant 1 of 50\)$/.test(d.first.label) && d.first.pixels !== d.last.pixels &&
    d.first.row !== d.last.row && d.first.at !== d.last.at && d.back.label === d.last.label &&
    fields.join() === 'speed,velocity_x,velocity_y,pressure' &&
    Object.values(d.fields).every(f => f.last > 1000 && f.first > 1000) &&
    d.histories.length === 3 && /flow rate/.test(d.histories[0]) && /Wall force/.test(d.histories[1]) && /Newton/.test(d.histories[2]) &&
    JSON.stringify(d.streamlineWords) === JSON.stringify(['places a seed of instantaneous streamlines', 'Clear instantaneous streamlines']) &&
    d.collapsed.length === 1 && d.collapsed[0][0] === false && /Newton/.test(d.collapsed[0][1]) && d.reopenedDetails[0]?.[0] === true &&
    /^from t = 1\.3 s \(instant 26 of 50\)$/.test(d.from ?? '') && d.pointsAll.join() === d.pointsAgain.join() && !d.fromAfterAll &&
    d.pointsFrom.length === d.pointsAll.length && d.pointsFrom.every((n, i) => n < d.pointsAll[i]) &&
    ['speed', 'velocity_x', 'pressure'].every(f => d.fields[f].firstHash !== d.fields[f].lastHash) && d.series === 4 + 4 + 1 && d.noScroll &&
    saved.runs.length === 1 && saved.runs[0].adapter === 'flow2d' && d.reopened === 'Run 1 matches the model' &&
    JSON.stringify(d.reopenedSlider) === JSON.stringify(['0', '49', '0']) &&
    d.otherExample.errors === 0 && d.otherExample.asked === 1 && d.otherExample.shown &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B transient flow ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

const browser = await chromium.launch(process.getuid?.() === 0 ? {args: ['--no-sandbox']} : {});
try {
  for (const v of VIEWPORTS) await check(browser, v);
} catch (e) {
  failed = true; report.error = String(e?.stack ?? e); console.log('FAIL error', e);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
