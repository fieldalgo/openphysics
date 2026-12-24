// Real-browser checks of Studio's 2D physics page with melting and freezing (thermal.phase_change2d).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_phase_change_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (B, 2026-12-23), at 1440 × 900, 1280 × 800 and 390 × 844:
//  both examples opened, edited and run: on the wax square a wall temperature (one that differs from the initial
//  temperature at t = 0 is refused at its row, then the wall is held at the initial temperature), the latent heat and
//  the subdivision count; on the strip the latent heat and the count (its wall is a table: an edit is refused in
//  named words and the table kept). The slider moved by pointer (to the first instant: no front, and the page says
//  so) and by keys (End, then ArrowLeft: the front drawn at two instants, the map differs); the front's checkbox hides
//  it; Over time draws the melted length; a run cancelled while it solves keeps no record; the confirmation of a run
//  estimated above two minutes (Not now: not run; Run: it runs, then Cancel); Save and Open keep the run; no
//  horizontal scroll; no console error or CSP violation. Each example runs on a fresh page. Reported, not counted:
//  opening another example after a run, on the same page (the shell's view keeps the earlier map's resize observer).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-phase-change-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '1280', viewport: {width: 1280, height: 800}},
  {name: '390', viewport: {width: 390, height: 844}}].filter(v => !process.env.ONLY || v.name === process.env.ONLY);
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);
const text = (page, sel) => page.$eval(sel, e => e.textContent.trim()).catch(() => null);   // no wait: null when absent

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e?.stack ?? e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  return {page, seen};
}
async function openExample(page, pattern) {
  const value = await page.waitForFunction(p => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => new RegExp(p).test(o.textContent))?.value, pattern, {timeout: 30000}).then(h => h.jsonValue());
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]');
  await page.waitForFunction(() => document.getElementById('view-detail')?.textContent.includes('Melting and freezing'), null, {timeout: 10000});
  await settle(page, 600);
}
async function editRow(page, row, form, values) {
  await page.click(`[data-p2d-select="${row}"]`);
  await page.waitForSelector(form);
  for (const [name, value] of Object.entries(values)) {
    const field = `${form} [name="${name}"]`;
    if (await page.$eval(field, e => e.tagName) === 'SELECT') await page.selectOption(field, String(value));
    else await page.fill(field, String(value));
  }
  await page.click(`${form} button[type="submit"]`); await settle(page, 800);
  return {row: await text(page, `[data-p2d-select="${row}"]`), status: await text(page, '[data-p2d-status]'),
    refused: await text(page, `[data-p2d-refused="${row}"]`)};
}
async function runAndWait(page, timeout = 180000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
}
const front = async page => ({text: await text(page, '[data-p2d-isoline]'), label: await text(page, '[data-p2d-time-label]'),
  value: await page.$eval('[data-p2d-time]', i => i.value), pixels: await pixels(page)});
/** The slider by keys: one press at a time (the page redraws and gives the slider its focus back after each). */
async function press(page, key, times) {
  for (let i = 0; i < times; i++) { await page.focus('[data-p2d-time]'); await page.keyboard.press(key); await settle(page, 120); }
}
/** The slider by pointer: a click at its left end goes to the first instant. */
async function sliderToStart(page) {
  await page.$eval('[data-p2d-time]', i => i.scrollIntoView({block: 'center'})); await settle(page, 200);
  const box = await page.$eval('[data-p2d-time]', i => { const r = i.getBoundingClientRect(); return {x: r.left, y: r.top, h: r.height}; });
  await page.mouse.click(box.x + 2, box.y + box.h / 2); await settle(page, 500);
}

async function square(page, v) {
  const d = {};
  await openExample(page, '^Wax square heated on one side');
  d.estimate = await text(page, '[data-p2d-check-line]');
  // a wall temperature: one that differs from the initial temperature at t = 0 is refused at its row (the check)
  d.wallRefused = await editRow(page, 'side.top', '[data-pc-side="top"]', {condition: 'temperature', value: '290 K'});
  d.wall = await editRow(page, 'side.top', '[data-pc-side="top"]', {condition: 'temperature', value: '295 K'});
  d.latent = await editRow(page, 'latent', '[data-pc-latent]', {latent: '1.5e8 J/m^3'});
  d.count = await editRow(page, 'mesh', '[data-pc-subdivisions]', {nx: 16, ny: 16});
  // a run cancelled while it solves keeps no record (a long one: 40 x 40 cells, 1500 steps)
  const kept = {...d.count};
  await editRow(page, 'times', '[data-pc-times]', {end: '1800 s', steps: 1500});
  await editRow(page, 'mesh', '[data-pc-subdivisions]', {nx: 40, ny: 40});
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 10000}); await settle(page, 1500);
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 20000}); await settle(page, 400);
  d.cancelled = await text(page, '[data-p2d-status]');
  d.cancelledSlider = await page.$('[data-p2d-time]').then(Boolean);
  await editRow(page, 'times', '[data-pc-times]', {end: '1800 s', steps: 100});
  await editRow(page, 'mesh', '[data-pc-subdivisions]', {nx: 16, ny: 16});
  d.countBack = await text(page, '[data-p2d-select="mesh"]');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  d.run = await text(page, '[data-p2d-stale]');
  d.last = await front(page);
  await sliderToStart(page);
  d.first = await front(page);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('End'); await settle(page, 400);
  d.end = await front(page);
  await press(page, 'ArrowLeft', 40); await settle(page, 300);
  d.middle = await front(page);
  await page.uncheck('[data-p2d-isoline-show="0"]'); await settle(page, 400);
  d.hidden = await pixels(page);
  await page.check('[data-p2d-isoline-show="0"]'); await settle(page, 400);
  d.shown = await pixels(page);
  d.histories = await page.$$eval('[data-p2d-history-title]', ps => ps.map(p => p.textContent));
  d.fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  d.note = await text(page, '[data-p2d-force-note]');
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `square-${v.name}.png`), fullPage: true});
  // Save and Open keep the run
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-phase-change-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  d.savedRuns = saved.runs.length; d.savedAdapter = saved.runs[0]?.adapter;
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await text(page, '[data-p2d-stale]');
  d.reopenedFront = await text(page, '[data-p2d-isoline]');
  // the confirmation: 100 x 100 cells and 800 steps are estimated above two minutes at the slow end
  await editRow(page, 'mesh', '[data-pc-subdivisions]', {nx: 100, ny: 100});
  await editRow(page, 'times', '[data-pc-times]', {end: '1800 s', steps: 800});
  d.bigEstimate = await text(page, '[data-p2d-check-line]');
  await page.click('[data-p2d-run]'); await settle(page, 400);
  d.asked = await text(page, '[data-p2d-confirm]');
  await page.click('[data-p2d-confirm-no]'); await settle(page, 400);
  d.declined = await text(page, '[data-p2d-status]');
  d.declinedRunning = await page.$('[data-p2d-running]').then(Boolean);
  await page.click('[data-p2d-run]'); await settle(page, 400);
  await page.click('[data-p2d-confirm-run]');
  await page.waitForSelector('[data-p2d-running]', {timeout: 10000});
  d.confirmedRunning = true;
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 20000}); await settle(page, 400);
  d.confirmedCancelled = await text(page, '[data-p2d-status]');
  d.noScrollEnd = await noScroll(page);
  const ok = /Estimated solve time: 0\.34 to 1\.1 s/.test(d.estimate ?? '') &&
    /initial t0 mismatch/.test(d.wallRefused.refused ?? '') && /Temperature 295 K/.test(d.wall.row ?? '') && !d.wall.refused &&
    /1\.5e8 J\/m\^3/.test(d.latent.row ?? '') && /16 × 16/.test(kept.row ?? '') && /16 × 16/.test(d.countBack ?? '') &&
    /cancelled/i.test(d.cancelled ?? '') && !d.cancelledSlider && d.run === 'Run 1 matches the model' &&
    /^t = 1800 s \(instant 101 of 101\)$/.test(d.last.label) && /^melt front: f = 0\.5/.test(d.last.text ?? '') &&
    d.first.value === '0' && d.first.text === 'No melt front here: f is below 0.5 everywhere.' &&
    d.end.value === '100' && d.end.pixels === d.last.pixels && d.middle.value === '60' && /^melt front: f = 0\.5/.test(d.middle.text ?? '') &&
    d.middle.pixels !== d.end.pixels && d.hidden !== d.shown && d.shown === d.middle.pixels &&
    d.histories.length === 1 && /^Melted length/.test(d.histories[0]) &&
    d.fields.join() === 'temperature,liquid_fraction,heat_flux,heat_flux_x,heat_flux_y' &&
    /A corner node belongs to two sides and counts in both/.test(d.note ?? '') && d.noScroll &&
    d.savedRuns === 1 && d.savedAdapter === 'phase_change2d' && d.reopened === 'Run 1 matches the model' &&
    /^melt front/.test(d.reopenedFront ?? '') && /to 170 s/.test(d.bigEstimate ?? '') && /about 170 s/.test(d.asked ?? '') &&
    d.declined === 'Not run.' && !d.declinedRunning && d.confirmedRunning && /cancelled/i.test(d.confirmedCancelled ?? '') && d.noScrollEnd;
  return {ok, d};
}

async function strip(page, v) {
  const d = {};
  await openExample(page, '^Two-phase Neumann melting of a strip');
  d.wallRefused = await editRow(page, 'side.left', '[data-pc-side="left"]', {condition: 'insulated'});
  d.timesRefused = await editRow(page, 'times', '[data-pc-times]', {end: '0.25 s', steps: 400});
  d.latent = await editRow(page, 'latent', '[data-pc-latent]', {latent: '12 J/m^3'});
  d.count = await editRow(page, 'mesh', '[data-pc-subdivisions]', {nx: 200, ny: 1});
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  d.run = await text(page, '[data-p2d-stale]');
  d.kept = await text(page, '[data-p2d-kept]');
  d.last = await front(page);
  await sliderToStart(page);
  d.first = await front(page);
  await page.focus('[data-p2d-time]'); await page.keyboard.press('End');
  await press(page, 'ArrowLeft', 50); await settle(page, 300);
  d.middle = await front(page);
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `strip-${v.name}.png`), fullPage: true});
  const ok = /^left: a temperature table per study time, edited in the document\.$/.test(d.wallRefused.status ?? '') &&
    /a table of 801 values/.test(d.wallRefused.row ?? '') &&
    /left: its temperature table has 801 values, one per study time; 401 study times would break it/.test(d.timesRefused.status ?? '') &&
    /801 times/.test(d.timesRefused.row ?? '') && /12 J\/m\^3/.test(d.latent.row ?? '') && /200 × 1/.test(d.count.row ?? '') &&
    d.run === 'Run 1 matches the model' && /101 of 801 instants/.test(d.kept ?? '') &&
    /^t = 0\.25 s \(instant 101 of 101\)$/.test(d.last.label) && /^melt front/.test(d.last.text ?? '') &&
    d.first.value === '0' && /^No melt front here/.test(d.first.text ?? '') &&
    d.middle.value === '50' && /^melt front/.test(d.middle.text ?? '') && d.middle.pixels !== d.last.pixels && d.noScroll;
  return {ok, d};
}

const browser = await chromium.launch(process.getuid?.() === 0 ? {args: ['--no-sandbox']} : {});
try {
  for (const v of VIEWPORTS) {
    for (const [name, fn] of [['wax square', square], ['strip', strip]]) {
      const {page, seen} = await openPage(browser, v.viewport);
      const t0 = Date.now();
      const {ok, d} = await fn(page, v);
      const csp = await page.evaluate(() => window.__csp);
      const clean = !seen.console.length && !seen.pageErrors.length && !csp.length;
      record(`B phase change, ${name} ${v.name}`, ok && clean, {...d, seconds: (Date.now() - t0) / 1000, console: seen.console,
        pageErrors: seen.pageErrors, csp});
      if (name === 'wax square') {
        // reported, not counted: opening another example after a run (the shell's view keeps the earlier map's resize
        // observer, which then draws with no field; a shell change)
        await openExample(page, '^Two-phase Neumann melting of a strip'); await page.setViewportSize({width: v.viewport.width - 40, height: v.viewport.height});
        await settle(page, 600);
        report.checks[`shell: another example opened after a run ${v.name}`] = {ok: !seen.pageErrors.length, counted: false, pageErrors: seen.pageErrors};
        console.log(`${seen.pageErrors.length ? 'KNOWN (shell)' : 'PASS'} shell: another example opened after a run ${v.name}`);
      }
      await page.close();
    }
  }
} catch (e) {
  failed = true; report.error = String(e?.stack ?? e); console.log('FAIL error', e);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
