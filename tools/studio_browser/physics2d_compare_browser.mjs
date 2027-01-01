// Real-browser checks of two runs compared on Studio's 2D pages (workspace-physics2d-compare.mjs).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_compare_browser.mjs http://127.0.0.1:8765 out-dir
// Checks (K6, registered before the implementation), at 1440 × 900 and 390 × 844, keyboard only for the choices:
//  K6a same mesh   the flow past a post run at 1 and at 2 mm/s: the comparison of run 2 (a) with run 1 (b) pairs the
//                  boundary table by name, the inlet's flow rate has b − a = −a/2 (a linear flow), the percent of a wall's zero flow
//                  rate is blank, and "Show b − a on the map" draws a colour bar symmetric about zero.
//  K6e cut line   with b − a shown, the cut line's CSV holds b − a (−a/2 at every sample) and says so; without, run a's own.
//  K6b out of date the model edited after both runs: the comparison names both runs as out of date.
//  K6c other mesh  a third run at a finer element size compared with run 1: no difference field and the words why;
//                  a cut line draws both runs' curves on one chart.
//  K6f sound       the lined duct with another far end: the CSV of the cut of b − a is the difference of the two runs' own CSVs.
//  K6g one run     the actuated beam at two stiffnesses: a field of one run only is named, both ways; on the map, at the probe
//                  and on the cut line it says that there is no difference and why, without a number.
//  K6d conjugate   the chip example run at two heat sources: its comparison is drawn (two runs of one adapter).
//  every viewport: no console error, no page error, no horizontal scroll.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-compare-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 400) => page.waitForTimeout(ms);
const LEFT = '[data-flow-boundary="left"]';

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('dialog', d => d.accept());
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForSelector('[data-p2d-example] option[value="2"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
async function runAndWait(page) {
  await page.click('[data-p2d-run]');
  await settle(page, 300);
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 180000});
  await settle(page, 500);
}
/** Choose the option of a select with the keyboard only: focus it, then arrow keys until its value is `value`. */
async function chooseByKeys(page, selector, value) {
  await page.focus(selector);
  for (let k = 0; k < 12; k++) {
    if (await page.$eval(selector, s => s.value) === String(value)) return true;
    await page.keyboard.press('ArrowDown'); await settle(page, 250);
  }
  return await page.$eval(selector, s => s.value) === String(value);
}
async function typeAndApply(page, select, form, name, value) {
  await page.click(`[data-p2d-select="${select}"]`); await page.waitForSelector(form);
  await page.fill(`${form} [name="${name}"]`, value);
  await page.press(`${form} [name="${name}"]`, 'Enter'); await settle(page, 800);
}
const noScroll = page => page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth + 1);
const panel = page => page.evaluate(() => {
  const p = document.querySelector('[data-p2d-compare-panel]');
  if (!p) return null;
  const table = [...p.querySelectorAll('[data-p2d-compare-boundary]')].map(t => ({key: t.dataset.p2dCompareBoundary,
    rows: [...t.querySelectorAll('tbody tr')].map(r => ({name: r.dataset.p2dCompareName, cells: [...r.querySelectorAll('td')].map(td => td.textContent)}))}));
  return {head: p.querySelector('[data-p2d-compare-head]')?.textContent ?? '', stale: p.querySelector('[data-p2d-compare-stale]')?.textContent ?? '',
    mesh: p.querySelector('[data-p2d-compare-mesh]')?.textContent ?? '', show: !!p.querySelector('[data-p2d-compare-show]'),
    chart: !!p.querySelector('[data-p2d-compare-chart] polyline'), polylines: p.querySelectorAll('[data-p2d-compare-chart] polyline').length, table};
});

/** The cut line's CSV: its comment, its header and its rows (an empty cell is null). */
const csvOf = async (page, name) => { const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-cut-csv]')]);
  const file = join(out, name); await download.saveAs(file); const all = (await readFile(file, 'utf8')).trim().split('\n');
  return {note: all[0], head: all[1].split(','), rows: all.slice(2).map(l => l.split(',').map(x => x === '' ? null : Number(x)))}; };
const VIEWPORTS = [{width: 1440, height: 900}, {width: 390, height: 844}];
const browser = await chromium.launch();
try {
  for (const viewport of VIEWPORTS) {
    const tag = viewport.width;
    const {page, seen} = await openPage(browser, viewport);
    await page.selectOption('[data-p2d-example]', '0'); await settle(page, 800);
    await runAndWait(page);
    await typeAndApply(page, 'boundaries.left', LEFT, 'c0', '2 mm/s');
    await runAndWait(page);
    // K6a: run 2 (shown) against run 1, chosen with the keyboard
    const chose = await chooseByKeys(page, '[data-p2d-compare]', '1');
    await settle(page, 600);
    const a = await panel(page);
    const rate = a?.table.find(t => /rate|flow/i.test(t.key)) ?? a?.table[0];
    const num = s => s === '' ? null : Number(s.replace(/[ %]/g, ''));
    const left = rate?.rows.find(r => r.name === 'left'), wall = rate?.rows.find(r => r.name === 'top');
    // a, b, b − a, percent: a is the shown run 2 (2 mm/s), b run 1 (1 mm/s); the flow is linear, so b − a = −a/2 and
    // the percent −50 % (|a| in the denominator; 6 digits shown)
    const linear = left && Math.abs(num(left.cells[2]) + num(left.cells[0]) / 2) <= 1e-5 * Math.abs(num(left.cells[0])) &&
      Math.abs(num(left.cells[3]) - 100 * num(left.cells[2]) / Math.abs(num(left.cells[0]))) <= 1e-3;
    await page.focus('[data-p2d-compare-show]'); await page.keyboard.press('Space'); await settle(page, 800);
    const bar = await page.evaluate(() => [document.querySelector('[data-p2d-bar-max]')?.textContent, document.querySelector('[data-p2d-bar-min]')?.textContent]);
    const symmetric = bar[0] && bar[1] && Math.abs(parseFloat(bar[0]) + parseFloat(bar[1])) <= 1e-6 * Math.abs(parseFloat(bar[0]));
    const shown = await page.textContent('[data-p2d-compare-shown]').catch(() => null);
    record(`K6a same mesh ${tag}`, chose && !!a && /Run 2 \(a\) against Run 1 \(b\)/.test(a.head) && a.show && !!linear && wall?.cells[3] === '' && !!symmetric && !!shown,
      {chose, head: a?.head, left, wall, bar, shown});
    await page.screenshot({path: join(out, `compare-${tag}.png`), fullPage: true});
    // K6e: the cut line reads what the map shows: b − a is −a/2 at every sample of this linear flow
    for (const [name, value] of Object.entries({x0: '0.001', y0: '0.0013', x1: '0.018', y1: '0.0031'})) await page.fill(`[data-p2d-cut] [name="${name}"]`, value);
    await page.press('[data-p2d-cut] [name="y1"]', 'Enter'); await settle(page, 600);
    const difference = await csvOf(page, `cut-${tag}.csv`); await page.focus('[data-p2d-compare-show]'); await page.keyboard.press('Space'); await settle(page, 600); const own = await csvOf(page, `cut-${tag}.csv`);
    const same = difference.rows.length === own.rows.length && own.rows.length > 50, sizes = own.head.map((_, k) => Math.max(...own.rows.map(x => Math.abs(x[k]))));
    const off = same ? Math.max(...difference.rows.flatMap((x, i) => x.slice(4).map((v, k) => Math.abs(v + own.rows[i][k + 4] / 2) / sizes[k + 4]))) : null;
    record(`K6e cut line of b − a ${tag}`, same && off < 1e-5 && difference.head.slice(4).every(h => /Δ/.test(h)) && !own.head.some(h => /Δ/.test(h)) && /Run 1 minus Run 2/.test(difference.note) && !/minus/.test(own.note), {off, head: difference.head, samples: own.rows.length});
    await page.click('[data-p2d-cut-clear]'); await settle(page);
    // K6b: an edit after both runs: both are out of date, named in the panel
    await typeAndApply(page, 'boundaries.left', LEFT, 'c0', '3 mm/s');
    const b = await panel(page);
    record(`K6b out of date ${tag}`, !!b && /Run 2/.test(b.stale) && /Run 1/.test(b.stale), {stale: b?.stale});
    // K6c: a finer mesh, run 3, against run 1, and a cut line across the channel
    await typeAndApply(page, 'element_size', '[data-flow-size]', 'element_size', '0.4 mm');
    await runAndWait(page);
    const chose3 = await chooseByKeys(page, '[data-p2d-compare]', '1');
    await settle(page, 600);
    await page.fill('[data-p2d-cut] [name="x0"]', '0'); await page.fill('[data-p2d-cut] [name="y0"]', '0.0013');
    await page.fill('[data-p2d-cut] [name="x1"]', '0.02'); await page.fill('[data-p2d-cut] [name="y1"]', '0.0031');
    await page.press('[data-p2d-cut] [name="y1"]', 'Enter'); await settle(page, 800);
    const c = await panel(page);
    record(`K6c other mesh ${tag}`, chose3 && !!c && /meshes differ/.test(c.mesh) && !c.show && c.chart && c.polylines >= 2, {chose3, mesh: c?.mesh, show: c?.show, polylines: c?.polylines});
    // K6d: the conjugate chip at two heat sources
    await page.selectOption('[data-p2d-type]', 'thermal.conjugate2d'); await settle(page, 1500);
    await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
    await runAndWait(page);
    await typeAndApply(page, 'source.chip', '[data-cj-source="chip"]', 'source', '2e7 W/m^3');
    await runAndWait(page);
    const chose4 = await chooseByKeys(page, '[data-p2d-compare]', '1'); await settle(page, 600);
    const d = {chose4, ...(await panel(page))};
    record(`K6d conjugate ${tag}`, !!d && d.chose4 && /Run 2 \(a\) against Run 1 \(b\)/.test(d.head ?? '') && d.show, {d});
    // K6f: two sound fields: the cut of b − a is the difference of the two runs' own cuts (|p| keeps its sign, no tens of dB)
    const openNamed = async pattern => { const value = await page.$$eval('[data-p2d-example] option', (os, p) => os.find(o => new RegExp(p, 'i').test(o.textContent))?.value, pattern); await page.selectOption('[data-p2d-example]', value); await settle(page, 1000); };
    const cutAt = async ends => { for (const [name, value] of Object.entries(ends)) await page.fill(`[data-p2d-cut] [name="${name}"]`, value); await page.press('[data-p2d-cut] [name="y1"]', 'Enter'); await settle(page, 600); };
    const duct = {x0: '0.001', y0: '0.011', x1: '0.19', y1: '0.013'};
    await openNamed('lined duct'); await runAndWait(page); await cutAt(duct); const first = await csvOf(page, `duct-1-${tag}.csv`);
    await typeAndApply(page, 'boundary.right', '[data-ac-boundary="right"]', 'value', '700 Pa s/m'); await runAndWait(page); await cutAt(duct); const second = await csvOf(page, `duct-2-${tag}.csv`);
    await page.selectOption('[data-p2d-compare]', '1'); await page.check('[data-p2d-compare-show]'); await settle(page, 600); const minus = await csvOf(page, `duct-d-${tag}.csv`);
    const column = h => minus.head.findIndex(x => x.startsWith(h)), turn = x => x - 360 * Math.round(x / 360), gap = (k, f) => Math.max(...minus.rows.map((x, i) => x[k] === null ? 0 : Math.abs(x[k] - f(first.rows[i][k] - second.rows[i][k]))));
    const sound = {samples: minus.rows.length, magnitude: gap(column('Δ |p|'), x => x), phase: gap(column('Δ phase'), turn), level: gap(column('Δ SPL'), x => x),
      signs: [...new Set(minus.rows.map(x => Math.sign(x[column('Δ |p|')])))], largest: Math.max(...minus.rows.map(x => Math.abs(x[column('Δ SPL')])))};
    record(`K6f sound fields ${tag}`, sound.samples > 50 && sound.magnitude === 0 && sound.phase < 1e-9 && sound.level === 0 && sound.signs.includes(-1), sound);
    await page.screenshot({path: join(out, `compare-sound-${tag}.png`), fullPage: true});
    // K6g: a field of one run only, both ways: the stiffer beam holds a third voltage, the softer one pulls in before it
    const text = selector => page.$eval(selector, e => e.hidden ? '' : e.textContent).catch(() => '');
    const words = async () => ({left: await text('[data-p2d-compare-left]'), absent: await text('[data-p2d-absent-note]'), cut: await text('[data-p2d-cut-absent]'), pair: await text('[data-p2d-compare-cut-none]'),
      chart: await page.$('[data-p2d-compare-chart]') !== null, bar: await text('[data-p2d-bar-max]'), shown: await text('[data-p2d-compare-shown]')});
    await openNamed('Clamped beam over an electrode'); await runAndWait(page);
    await typeAndApply(page, 'materials.silicon', '[data-act-material="silicon"]', 'youngs_modulus', '253.5 GPa'); await runAndWait(page);
    await page.selectOption('[data-p2d-compare]', '1'); await settle(page, 600); await page.check('[data-p2d-compare-show]'); await settle(page, 600);
    await page.selectOption('[data-p2d-group]', '1'); await settle(page, 400);              // 100 V: both runs have it
    const g = {both: await words(), groups: await page.$$eval('[data-p2d-group] option', os => os.map(o => [o.value, o.disabled, o.textContent]))};
    await page.selectOption('[data-p2d-group]', g.groups.filter(x => !x[1]).at(-1)[0]); await settle(page, 400);
    g.fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value)); g.name = g.fields.find(x => /displacement_magnitude/.test(x)); await page.selectOption('[data-p2d-field]', g.name); await settle(page, 400);
    await cutAt({x0: '0.00001', y0: '0.000002', x1: '0.00009', y1: '0.000002'}); g.onlyA = await words();
    const canvas = await page.$('[data-p2d-canvas]'); await canvas.scrollIntoViewIfNeeded(); const box = await canvas.boundingBox(); await page.mouse.click(box.x + box.width / 2, box.y + box.height / 2); await settle(page, 300); g.probe = await text('[data-p2d-probe]');
    await page.screenshot({path: join(out, `compare-only-${tag}.png`), fullPage: true});
    await typeAndApply(page, 'materials.silicon', '[data-act-material="silicon"]', 'youngs_modulus', '169 GPa'); await runAndWait(page);
    await page.selectOption('[data-p2d-compare]', '2'); await settle(page, 600); g.onlyB = (await words()).left;
    record(`K6g a field of one run only ${tag}`, /in Run 2 only/.test(g.onlyA.left) && /, 150 V has no difference b − a: in Run 2 only/.test(g.onlyA.absent) && /has no difference/.test(g.onlyA.cut) && /in Run 2 only/.test(g.onlyA.pair) && !g.onlyA.chart && g.onlyA.bar === '—' && !/The map shows/.test(g.onlyA.shown) && /150 V has no difference b − a: in Run 2 only\. The map, the probe and the cut line are empty for it/.test(g.onlyA.shown) && /^The map shows b − a/.test(g.both.shown) && g.both.bar !== '—' &&
      /has no difference/.test(g.probe) && /in Run 2 only/.test(g.onlyB), g);
    record(`no errors, no horizontal scroll ${tag}`, !seen.console.length && !seen.pageErrors.length && await noScroll(page), {console: seen.console, pageErrors: seen.pageErrors});
    await page.close();
  }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
