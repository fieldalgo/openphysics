// Real-browser checks of Studio's 2D physics page with species transport (species.transport2d).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_species_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (B, 2026-12-23), at 1440 × 900, 1280 × 800 and 390 × 844:
//  the shipped tube and channel and the page's filling tube opened; the tube's diffusion coefficient edited, a rate
//  constant accepted and then refused for its unit (the refusal at the reaction's row), a mass transfer edited; run;
//  the species switched (the map and the probe follow it); the channel run (arrows of its flow, its pressure); the
//  filling tube run: the slider at the last instant, Home moves it (its words and the map change), Over time draws one
//  series per species; a long run asks first (Not now runs nothing; Run runs it) and Cancel keeps no record; Save and
//  Open keep the run; no horizontal scroll; no console error or CSP violation.
// Added 2027-01-01 with the page on main (B2, at the same sizes): the tube run twice with another rate constant and the two
//  runs compared: the values and boundaries of a against b with a difference, b − a on the map (painted, its words) and no
//  field without a difference; then the channel opened over it (the question answered yes) and the tube brought back with
//  its two runs, still compared.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-species-browser';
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

async function openPage(browser, viewport, seen) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  return {page};
}
async function openExample(page, pattern) {
  const value = await page.waitForFunction(p => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => new RegExp(p).test(o.textContent))?.value, pattern, {timeout: 30000}).then(h => h.jsonValue());
  const title = await page.$eval(`[data-p2d-example] option[value="${value}"]`, o => o.textContent);
  await page.selectOption('[data-p2d-example]', value);
  await page.waitForFunction(() => document.getElementById('view-detail')?.textContent.includes('Species transport'), null, {timeout: 10000});
  await settle(page, 600);
  return title;
}
async function editRow(page, row, form, values, selects = {}) {
  await page.click(`[data-p2d-select="${row}"]`);
  await page.waitForSelector(form);
  for (const [name, value] of Object.entries(selects)) await page.selectOption(`${form} [name="${name}"]`, value);
  for (const [name, value] of Object.entries(values)) await page.fill(`${form} [name="${name}"]`, String(value));
  await page.click(`${form} button[type="submit"]`); await settle(page, 900);
  return page.textContent(`[data-p2d-select="${row}"]`);
}
async function runAndWait(page, timeout = 180000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
}
async function clickCentre(page) {
  // the view scrolled into sight first: the bottom panel covers the pane's foot
  const box = await page.$eval('[data-p2d-canvas]', c => { c.scrollIntoView({block: 'center'}); const r = c.getBoundingClientRect(); return {x: r.x + r.width / 2, y: r.y + r.height / 2}; });
  await page.mouse.click(box.x, box.y); await settle(page, 300);
  return page.textContent('[data-p2d-probe]');
}

// Each example opens in a page of its own, so each check starts from a fresh page.
async function check(browser, v) {
  const d = {}, seen = {console: [], pageErrors: []}, csp = [];
  const fresh = async () => { if (page) { csp.push(...await page.evaluate(() => window.__csp)); await page.close(); }
    return (await openPage(browser, v.viewport, seen)).page; };
  let page = null;
  page = await fresh();
  // the tube: edits, a refused rate constant at its row, a run, the species choice
  d.tubeTitle = await openExample(page, '^Series reactions A → B → C in a tubular reactor \\(steady\\)');
  d.rows = await page.$$eval('[data-p2d-select^="boundaries."]', rs => rs.length);
  d.diffusion = await editRow(page, 'species.A', 'form[data-sp-species="A"]:not([data-sp-boundary])', {diffusion: '2 cm^2/s'});
  d.rateOk = await editRow(page, 'reactions.0', '[data-sp-reaction="0"]', {forward: '0.5 1/min'});
  d.rateOkRefused = await page.$('[data-p2d-refused]').then(Boolean);
  d.rateBad = await editRow(page, 'reactions.0', '[data-sp-reaction="0"]', {forward: '0.5 m^3/(mol s)'});
  await page.waitForSelector('[data-p2d-refused="reactions.0"]', {timeout: 10000}).catch(() => null);
  d.refused = await page.textContent('[data-p2d-refused="reactions.0"]').catch(() => null);
  d.refusedRun = await page.$('[data-p2d-run]').then(b => b.isEnabled());
  d.rateBack = await editRow(page, 'reactions.0', '[data-sp-reaction="0"]', {forward: '0.6 1/min'});
  d.transfer = await editRow(page, 'boundaries.left.B', '[data-sp-boundary="left"][data-sp-species="B"]', {k_m: '1 mm/s', c_b: '0.1 mol/m^3'}, {condition: 'mass_transfer'});
  await runAndWait(page);
  d.tubeRun = await page.textContent('[data-p2d-stale]');
  d.fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  d.mapA = await pixels(page); d.probeA = await clickCentre(page);
  await page.selectOption('[data-p2d-field]', 'concentration_B'); await settle(page, 400);
  d.mapB = await pixels(page); d.paintedB = await painted(page); d.probeB = await clickCentre(page);
  d.tableRows = await page.$$eval('[data-p2d-boundaries] tbody tr th', ts => ts.map(t => t.textContent));
  d.noScrollTube = await noScroll(page);
  await page.screenshot({path: join(out, `species-tube-${v.name}.png`), fullPage: true});
  // the channel with its Stokes flow: arrows and the pressure
  page = await fresh();
  d.channelTitle = await openExample(page, '^A \\+ B → C in a channel with its Stokes flow');
  await runAndWait(page);
  d.channelRun = await page.textContent('[data-p2d-stale]');
  d.channelFields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  d.arrows = await page.$('[data-p2d-arrows]').then(Boolean);
  await page.screenshot({path: join(out, `species-channel-${v.name}.png`), fullPage: true});
  // the filling tube in time
  page = await fresh();
  d.fillTitle = await openExample(page, '^The tubular reactor filling up');
  d.estimate = await page.textContent('[data-p2d-estimate]').catch(() => null);
  d.fastEnd = await page.textContent('[data-p2d-check-line]').catch(() => null);
  await runAndWait(page);
  d.fillRun = await page.textContent('[data-p2d-stale]');
  await page.waitForSelector('[data-p2d-time]');
  const state = async () => ({label: await page.textContent('[data-p2d-time-label]'), value: await page.$eval('[data-p2d-time]', i => i.value), pixels: await pixels(page)});
  d.last = await state();
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page, 500);
  d.first = await state();
  await page.keyboard.press('ArrowRight'); await settle(page, 400);
  d.second = await state();
  d.series = await page.$$eval('svg.p2d-history polyline', ps => ps.length);
  d.history = await page.$$eval('[data-p2d-history-title]', ps => ps.map(p => p.textContent));
  d.noScrollFill = await noScroll(page);
  await page.screenshot({path: join(out, `species-filling-${v.name}.png`), fullPage: true});
  // Save and Open keep the run and the shown instant (the second): the same document reopened shows the instant shown
  // when saved
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-species-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  d.reopenedSlider = await page.$eval('[data-p2d-time]', i => [i.min, i.max, i.value]).catch(() => null);
  // a long run asks first: 0.7 mm and 600 intervals (fast end about 600 s): Not now runs nothing; Run runs it; Cancel
  d.size = await editRow(page, 'element_size', '[data-sp-size]', {element_size: '0.7 mm'});
  d.times = await editRow(page, 'times', '[data-sp-times]', {end: '120 s', count: 600});
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-confirm]', {timeout: 10000}).catch(() => null);
  d.confirm = await page.textContent('[data-p2d-confirm]').catch(() => null);
  await page.click('[data-p2d-confirm-no]').catch(() => null); await settle(page, 400);
  d.declined = await page.textContent('[data-p2d-status]').catch(() => null);
  d.declinedRunning = await page.$('[data-p2d-running]').then(Boolean);
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-confirm-run]', {timeout: 10000});
  await page.click('[data-p2d-confirm-run]');
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 10000});
  await settle(page, 1500);
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 20000}); await settle(page, 400);
  d.cancelled = await page.textContent('[data-p2d-status]').catch(() => null);
  d.afterCancel = await page.textContent('[data-p2d-stale]').catch(() => null);
  d.noScroll = await noScroll(page);
  csp.push(...await page.evaluate(() => window.__csp));
  const ok = d.rows === 12 && /^D 2 cm\^2\/s/.test(d.diffusion.split('Species: A ')[1] ?? '') && /kf 0\.5 1\/min/.test(d.rateOk) && !d.rateOkRefused &&
    /total order n = 1/.test(d.refused ?? '') && /first_order_rate_constant/.test(d.refused ?? '') && /⚠/.test(d.rateBad) &&
    /kf 0\.6 1\/min/.test(d.rateBack) && /Mass transfer \(k_m 1 mm\/s, c_b 0\.1 mol\/m\^3\)/.test(d.transfer) &&
    d.tubeRun === 'Run 1 matches the model' && d.fields.join() === 'concentration_A,concentration_B,concentration_C,reaction_rate_0,reaction_rate_1' &&
    d.mapA !== d.mapB && d.paintedB > 1000 && /^c A = /.test(d.probeA) && /^c B = /.test(d.probeB) && d.probeA !== d.probeB &&
    d.tableRows.length === 12 && d.tableRows[0] === 'bottom · A' && d.tableRows[4] === 'bottom · B' &&
    /channel with its Stokes flow/.test(d.channelTitle) && d.channelRun === 'Run 1 matches the model' && d.channelFields.includes('pressure') && d.arrows &&
    /12 study intervals of 10 s/.test(d.fillTitle) && /^Estimate before the run: about \d+ triangles, at least about [\d.]+ s \(no estimate of the longest time\)$/.test(d.estimate ?? '') && /fast end, the engine's least 96 steps \(8 for each of the 12 study intervals\)/.test(d.fastEnd ?? '') &&
    d.fillRun === 'Run 1 matches the model' && d.last.value === '12' && /^t = 120 s \(instant 13 of 13\)$/.test(d.last.label) &&
    d.first.value === '0' && /^t = 0 s \(instant 1 of 13\)$/.test(d.first.label) && d.second.value === '1' && d.second.pixels !== d.first.pixels &&
    d.series === 3 && /Amount of each species/.test(d.history[0] ?? '') &&
    saved.runs.length === 1 && saved.runs[0].adapter === 'species2d' && /^Run 1 matches the model$/.test(d.reopened) &&
    JSON.stringify(d.reopenedSlider) === JSON.stringify(['0', '12', '1']) &&
    /about [1-9]\d\d s/.test(d.confirm ?? '') && /Not run\./.test(d.declined ?? '') && !d.declinedRunning &&
    /cancelled/i.test(d.cancelled ?? '') && /does not match the model/.test(d.afterCancel ?? '') &&
    d.noScrollTube && d.noScrollFill && d.noScroll && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B species transport ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

// B2: two runs of the tube compared, then the tube replaced by the channel and brought back with its runs.
async function compareAndBringBack(browser, v) {
  const d = {}, seen = {console: [], pageErrors: []};
  const {page} = await openPage(browser, v.viewport, seen);
  let asked = 0; page.on('dialog', x => { asked++; x.accept(); });
  d.title = await openExample(page, '^Series reactions A → B → C in a tubular reactor \\(steady\\)');
  await runAndWait(page);
  d.rate = await editRow(page, 'reactions.0', '[data-sp-reaction="0"]', {forward: '0.9 1/min'});
  await runAndWait(page);
  await page.selectOption('[data-p2d-compare]', '1'); await settle(page, 600);
  d.head = await page.textContent('[data-p2d-compare-head]').catch(() => null);
  d.differences = await page.$$eval('[data-p2d-compare-panel] table tbody tr', rs => rs.map(r => [...r.querySelectorAll('td')].map(c => c.textContent)).filter(c => c.length >= 3 && c[2] !== '' && Number(c[2]) !== 0).length);
  await page.check('[data-p2d-compare-show]'); await settle(page, 600);
  d.shown = await page.textContent('[data-p2d-compare-shown]').catch(() => null);
  d.left = await page.$('[data-p2d-compare-left]').then(Boolean);
  d.painted = await painted(page);
  d.probe = await clickCentre(page);
  await page.screenshot({path: join(out, `species-compare-${v.name}.png`), fullPage: true});
  // the channel over the tube and its two runs: asked first, answered yes; then the tube comes back with them
  await openExample(page, '^A \\+ B → C in a channel with its Stokes flow');
  d.asked = asked; d.note = await page.textContent('[data-replace-note]').catch(() => null);
  await page.click('[data-replace-back]'); await settle(page, 900);
  d.back = await page.textContent('#view-detail');
  d.stale = await page.textContent('[data-p2d-stale]').catch(() => null);
  d.compareOptions = await page.$$eval('[data-p2d-compare] option', os => os.map(o => o.value));
  d.noScroll = await noScroll(page);
  const csp = await page.evaluate(() => window.__csp);
  const ok = /Run 2 and Run 1|Run 2.*Run 1/.test(d.head ?? '') && d.differences > 0 && /b − a/.test(d.shown ?? '') && !d.left && d.painted > 1000 &&
    /\S/.test(d.probe ?? '') && d.asked === 1 && /replaced/.test(d.note ?? '') && /tubular reactor/.test(d.back) && /^Run 2 /.test(d.stale ?? '') &&
    d.compareOptions.includes('1') && d.noScroll && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B2 species compared and brought back ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

const browser = await chromium.launch(process.getuid?.() === 0 ? {args: ['--no-sandbox']} : {});
try {
  for (const v of VIEWPORTS) { await check(browser, v); await compareAndBringBack(browser, v); }
} catch (e) {
  failed = true; report.error = String(e?.stack ?? e); console.log('FAIL error', e);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
