// Real-browser checks of Studio's 2D physics page with phase-field fracture (mechanics.phase_field_fracture2d).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_fracture_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (B, 2026-12-23), at 1440 × 900, 1280 × 800 and 390 × 844:
//  the small example opened (the plate below cracking); Gc, the length scale and the ramp edited through their rows;
//  a fine element size makes Run ask (Not now runs nothing), then the size is set back; a run cancelled while it
//  solves keeps no record; run: the Load step slider at the last step, Home and End move it (its words, the damage
//  map, the top row and the curve's marker move together); the load–displacement curve names top in y; Save and Open
//  keep the run; no horizontal scroll; no console error or CSP violation. The curve's marker stands at the curve's x of
//  the shown step (history.x.at) and its axis reads "top u_y (m)".
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-fracture-browser';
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

async function openSmall(browser, viewport) {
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
    .find(o => /^Edge-cracked steel plate, two load factors below cracking/.test(o.textContent))?.value, null, {timeout: 30000}).then(h => h.jsonValue());
  const title = await page.$eval(`[data-p2d-example] option[value="${value}"]`, o => o.textContent);
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]');
  await page.waitForFunction(() => document.getElementById('view-detail')?.textContent.includes('Phase-field brittle fracture'), null, {timeout: 10000});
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
  const {page, seen, title} = await openSmall(browser, v.viewport);
  const d = {title};
  d.material = await editRow(page, 'material.steel', '[data-pf-material]', {critical_energy_release_rate: '3 kJ/m^2'});
  d.length = await editRow(page, 'length_scale', '[data-pf-length]', {length_scale: '0.07 mm'});
  d.ramp = await editRow(page, 'load_factors', '[data-pf-ramp]', {end: '0.8', count: '4'});
  // a fine mesh: the check's slow end is above 120 s, so Run asks; Not now runs nothing
  d.fine = await editRow(page, 'mesh', '[data-pf-size]', {element_size: '0.014 mm'});
  await page.click('[data-p2d-run]');
  d.asked = await page.waitForSelector('[data-p2d-confirm]', {timeout: 10000}).then(() => page.textContent('#p2d-confirm-text')).catch(() => null);
  await page.click('[data-p2d-confirm-no]'); await settle(page, 400);
  d.declined = await page.textContent('[data-p2d-status]').catch(() => null);
  d.declinedRun = await page.$('[data-p2d-time]').then(Boolean);
  d.size = await editRow(page, 'mesh', '[data-pf-size]', {element_size: '0.1 mm'});
  d.estimate = await page.$$eval('[data-p2d-check-line]', ps => ps.map(p => p.textContent));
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
    pixels: await pixels(page), painted: await painted(page),
    row: await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.find(r => r.querySelector('th')?.textContent === 'top')?.textContent),
    at: await page.$eval('[data-p2d-history-at]', l => l.getAttribute('x1')).catch(() => null),
    // the curve's x of the shown step (every step is kept here): its polyline point at the slider's value
    curveAt: await page.$eval('svg.p2d-history polyline', (p, k) => p.getAttribute('points').trim().split(' ')[k].split(',')[0],
      Number(await page.$eval('[data-p2d-time]', i => i.value))).catch(() => null)});
  d.run = await page.textContent('[data-p2d-stale]');
  d.slider = await page.$eval('label.p2d-time', l => l.textContent.trim());
  d.last = await state();
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = await state();
  await page.focus('[data-p2d-time]'); await page.keyboard.press('End'); await settle(page, 400);
  d.back = await state();
  d.fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  d.curve = await page.$$eval('[data-p2d-history-title]', ps => ps.map(p => p.textContent));
  d.polylines = await page.$$eval('svg.p2d-history polyline', ps => ps.map(p => p.getAttribute('points').trim().split(' ').length));
  d.axis = await page.$$eval('svg.p2d-history text', ts => ts.map(t => t.textContent).find(t => / to .*; N\/m$/.test(t)) ?? null);
  d.warnings = await page.$$eval('[data-p2d-warning]', ws => ws.map(w => w.dataset.p2dWarning));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `fracture-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-fracture-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  d.reopenedSlider = await page.$eval('[data-p2d-time]', i => [i.min, i.max, i.value]).catch(() => null);
  d.reopenedRamp = await page.textContent('[data-p2d-select="load_factors"]');
  const csp = await page.evaluate(() => window.__csp);
  // the marker of the shown step: at the curve's x of that step (history.x.at), moving with the slider
  d.markerMoves = d.first.at !== null && d.last.at !== null && d.first.at !== d.last.at &&
    d.first.at === d.first.curveAt && d.last.at === d.last.curveAt && d.back.at === d.last.at;
  const ok = /below cracking/.test(d.title) && /Gc 3 kJ\/m\^2/.test(d.material) && /0\.07 mm/.test(d.length) &&
    /uniform ramp to 0\.8 in 4 steps/.test(d.ramp) && /0\.014 mm/.test(d.fine) && /about \d+ s/.test(d.asked ?? '') &&
    d.declined === 'Not run.' && !d.declinedRun && /0\.1 mm/.test(d.size) && d.estimate.length === 2 && /^Estimated [\d.]+ to [\d.]+ s with one thread/.test(d.estimate[0] ?? '') &&
    /cancelled/i.test(d.cancelled ?? '') && !d.cancelledTime &&
    d.run === 'Run 1 matches the model' && /^Load step/.test(d.slider) && d.last.value === '3' &&
    /^step 4 of 4: load factor 0\.8$/.test(d.last.label) && d.first.value === '0' && /^step 1 of 4: load factor 0\.2$/.test(d.first.label) &&
    d.first.pixels !== d.last.pixels && d.first.painted > 1000 && d.last.painted > 1000 && d.first.row !== d.last.row &&
    d.back.label === d.last.label && d.markerMoves && /^top u_y \(m\), /.test(d.axis ?? '') &&
    d.fields.join() === 'damage,displacement,displacement_x,displacement_y,initial_damage' &&
    d.curve.length === 1 && /top in y/.test(d.curve[0]) && /length_scale/.test(d.curve[0]) && d.polylines.join() === '4' &&
    d.warnings.includes('W-RESOLUTION') && d.noScroll &&
    saved.runs.length === 1 && saved.runs[0].adapter === 'fracture2d' && d.reopened === 'Run 1 matches the model' &&
    JSON.stringify(d.reopenedSlider) === JSON.stringify(['0', '3', '3']) && /uniform ramp to 0\.8 in 4 steps/.test(d.reopenedRamp) &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B fracture ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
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
