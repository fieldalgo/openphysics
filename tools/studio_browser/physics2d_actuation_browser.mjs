// Real-browser checks of the electrostatic actuation adapter of Studio's 2D physics page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository dependency).
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_actuation_browser.mjs http://127.0.0.1:8765 out-dir
// SA11, fixed before measuring, at 1440 × 900 and 1280 × 800: each shipped example opened, edited, run, cancelled, a voltage
// and a field chosen, the curve read by a click and by keys, a refusal at its row, Save and Open with equal files; no
// console error, no CSP violation, no horizontal overflow. SA12: the new words are in Korean on a Korean page. It also
// opens another document while a run goes on: the result must not appear there.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-actuation-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);
const RUN_MS = 240000;
// the cases: an example by the words of its title, an edit that changes the run, what its page must say, a refused edit
const CASES = [
  {example: 'Clamped beam over an electrode', name: 'pull-in', limit: 'pull_in', unsafe: false, states: 2, tables: 1,
    edit: {select: 'voltages', name: 'voltages', value: '50, 120, 150 V'},
    refuse: {select: 'voltages', name: 'voltages', value: '100, 50 V', words: /increasing order/}},
  {example: 'Soft layer that ripples', name: 'ripples', limit: 'another_mode_before_the_voltage_maximum', unsafe: true, states: 1, tables: 1,
    edit: {select: 'gap', name: 'relative_permittivity', value: '1.5'},
    refuse: {select: 'materials.elastomer', name: 'poisson_ratio', value: '0.5', words: /poisson_ratio/}},
  {example: 'Clamped beam with its natural', name: 'modes', limit: 'pull_in', unsafe: false, states: 2, tables: 2,
    edit: {select: 'voltages', name: 'voltages', value: '50, 100, 150 V'},
    refuse: {select: 'modes', name: 'mode_count', value: '21', words: /1 to 20 natural frequencies/}},
];
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data;
  let hash = 0, painted = 0; for (let i = 0; i < d.length; i += 4) { hash = (hash * 31 + d[i] * 7 + d[i + 2]) >>> 0;
    if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 3) painted++; } return {hash, painted}; });
async function open(browser, [width, height], query = '') {
  const page = await browser.newPage({viewport: {width, height}, acceptDownloads: true}), errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  await page.goto(base + '/workspace' + query);
  await page.click('[data-template="physics2d"]');
  await page.waitForFunction(() => document.querySelectorAll('[data-p2d-example] option').length > 4, null, {timeout: 30000});
  return {page, errors};
}
async function example(page, title) {
  const value = await page.$$eval('[data-p2d-example] option', (os, t) => os.find(o => o.textContent.startsWith(t))?.value, title);
  await page.selectOption('[data-p2d-example]', value);
  await page.waitForSelector('[data-p2d-select="voltages"]'); await settle(page, 600);
}
async function edit(page, {select, name, value}) {
  await page.click(`[data-p2d-select="${select}"]`);
  await page.fill(`#inspector [name="${name}"]`, value);
  await page.click('#inspector form button[type="submit"]');
  await settle(page, 700);
}
async function save(page, file) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  await download.saveAs(join(out, file));
  return readFile(join(out, file), 'utf8');
}
const overflow = page => page.evaluate(() => { const v = document.querySelector('[data-p2d-curve]'), c = document.querySelector('[data-p2d-canvas]'), r = v.getBoundingClientRect(), q = c.getBoundingClientRect();
  return {scroll: document.documentElement.scrollWidth - document.documentElement.clientWidth, canvas: document.getElementById('canvas').scrollWidth - document.getElementById('canvas').clientWidth,
    inside: r.left >= 0 && r.right <= innerWidth && q.left >= 0 && q.right <= innerWidth}; });

async function check(browser, c, size) {
  const {page, errors} = await open(browser, size), d = {};
  await example(page, c.example);
  await page.click('[data-p2d-run]'); await page.waitForSelector('[data-p2d-cancel]:not([hidden])'); await settle(page, 400);
  await page.click('[data-p2d-cancel]'); await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 20000});
  d.cancelled = await page.textContent('[data-p2d-status]') + ' ' + await page.$$eval('[data-p2d-limit]', x => x.length);
  await edit(page, c.edit);
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-limit]', {timeout: RUN_MS}); await settle(page);
  d.limit = await page.getAttribute('[data-p2d-limit]', 'data-p2d-limit');
  d.value = await page.textContent('[data-p2d-limit-value]');
  d.unsafe = await page.$$eval('[data-p2d-unsafe]', x => x.map(e => e.textContent));
  d.status = await page.textContent('[data-p2d-status]');
  d.first = await page.$eval('#canvas', host => { const at = s => host.querySelector(s)?.getBoundingClientRect().top; return at('[data-p2d-limit]') < Math.min(at('[data-p2d-curve]'), at('[data-p2d-voltages]'), at('[data-p2d-canvas]')); });
  d.warnings = await page.$$eval('[data-run-warnings] li', ls => ls.map(l => l.textContent.split(':')[0]));
  d.colour = await page.$eval('[data-p2d-stale]', e => getComputedStyle(e).color);
  d.tables = await page.$$eval('[data-p2d-voltages], [data-p2d-frequencies]', t => t.length);
  d.blank = await page.$$eval('[data-p2d-voltages] td, [data-p2d-frequencies] td', t => t.filter(x => !x.textContent.trim()).length);
  // the states and their fields
  const groups = await page.$$eval('[data-p2d-group] option', os => os.map(o => [o.value, o.disabled, o.textContent]));
  d.groups = groups.map(g => g[2]);
  d.states = groups.filter(g => !g[1]).length;
  d.painted = [];
  for (const [g] of groups.filter(x => !x[1])) { await page.selectOption('[data-p2d-group]', g); await settle(page, 150);
    for (const f of await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))) { await page.selectOption('[data-p2d-field]', f); await settle(page, 80); d.painted.push((await pixels(page)).painted); } }
  // the curve, by a click and by keys
  await page.$eval('[data-p2d-curve]', e => e.scrollIntoView({block: 'center'})); await settle(page, 150);
  const box = await (await page.$('[data-p2d-curve] svg')).boundingBox();
  await page.mouse.click(box.x + box.width * 0.4, box.y + box.height * 0.4); await settle(page, 100);
  d.point = await page.textContent('[data-p2d-point]');
  await page.focus('[data-p2d-curve]'); await page.keyboard.press('Home'); await page.keyboard.press('ArrowRight'); await settle(page, 100);
  d.second = await page.textContent('[data-p2d-point]');
  d.chosen = await page.$$eval('[data-chosen]', x => x.length);
  d.layout = await overflow(page);
  await page.$eval('[data-p2d-limit]', e => e.scrollIntoView({block: 'start'})); await settle(page, 150);
  await page.screenshot({path: join(out, `${c.name}-${size[0]}-top.png`)});
  await page.$eval('[data-p2d-canvas]', e => e.scrollIntoView({block: 'center'})); await settle(page, 150);
  await page.screenshot({path: join(out, `${c.name}-${size[0]}-field.png`)});
  const text = await save(page, 'session-a.json');
  await page.setInputFiles('[data-p2d-session]', join(out, 'session-a.json')); await settle(page, 800);
  d.session = text === await save(page, 'session-b.json') && JSON.parse(text).runs.length === 1;
  await edit(page, c.refuse);
  d.refused = await page.$eval('[data-p2d-refused]', e => [e.dataset.p2dRefused, e.textContent]).catch(() => null);
  d.stale = await page.getAttribute('[data-p2d-stale]', 'data-p2d-stale');
  d.errors = errors; d.csp = await page.evaluate(() => window.__csp);
  record(`SA11 ${c.name} ${size.join('x')}`, /cancelled.* 0$/.test(d.cancelled) && d.limit === c.limit && / V$/.test(d.value) && d.unsafe.length === (c.unsafe ? 1 : 0) && d.first &&
    !/complete/i.test(d.status) && d.status.includes(d.value) && d.colour !== 'rgb(66, 113, 93)' && d.warnings.length > 0 && d.tables === c.tables && d.blank === 0 && d.states === c.states &&
    d.painted.every(n => n > 1000) && /^Point \d+ of \d+: voltage /.test(d.point) && /^Point 2 of /.test(d.second) && d.chosen === 1 && d.layout.scroll <= 0 && d.layout.canvas <= 0 && d.layout.inside &&
    d.session && d.refused?.[0] === c.refuse.select && c.refuse.words.test(d.refused[1]) && d.stale === 'true' && !errors.length && !d.csp.length, d);
  await page.close();
}

/** A run goes on while another document is opened: its end is told, its result is shown nowhere. */
async function otherDocument(browser, size) {
  const {page, errors} = await open(browser, size), d = {};
  await example(page, 'Soft layer that ripples');
  await page.click('[data-p2d-run]'); await page.waitForSelector('[data-p2d-cancel]:not([hidden])');
  await example(page, 'Clamped beam over an electrode');
  d.running = await page.textContent('[data-p2d-running]').catch(() => null);
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: RUN_MS}); await settle(page);
  d.status = await page.textContent('[data-p2d-status]');
  d.shown = await page.$$eval('[data-p2d-limit]', x => x.length);
  record('a run of a document no longer open', /^Running Soft layer/.test(d.running) && /ended after another document was opened: it finished/.test(d.status) && d.shown === 0 && !errors.length, d);
  await page.close();
}

/** SA12: on a Korean page every element the adapter or its record puts there has Hangul, but numbers and the engine's own English. */
async function korean(browser, size) {
  const {page, errors} = await open(browser, size, '?lang=ko'), d = {};
  await example(page, 'Clamped beam with its natural');
  await edit(page, CASES[2].edit);
  await page.click('[data-p2d-run]'); await page.waitForSelector('[data-p2d-limit]', {timeout: RUN_MS}); await settle(page, 500);
  await page.focus('[data-p2d-curve]'); await page.keyboard.press('End'); await settle(page, 200);
  d.left = await page.evaluate(() => { const left = [];
    const parts = ['[data-p2d-limit]', '[data-p2d-legend]', '[data-p2d-voltages]', '[data-p2d-frequencies]', '[data-p2d-values]', '[data-p2d-status]', '[data-p2d-point]', '[data-p2d-group]', '.p2d-tree', '#inspector', '.p2d-menus', '.p2d-toolbar label', '#canvas h3', '#canvas p.note'];
    for (const s of parts) for (const root of document.querySelectorAll(s)) { const walk = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
      while (walk.nextNode()) { const t = walk.currentNode, x = t.data.trim(); if (!/[A-Za-z]{4}/.test(x) || /[\uac00-\ud7a3]/.test(x) || t.parentElement.closest('[translate=no]')) continue; left.push(`${s}: ${x}`); } }
    return [...new Set(left)]; });
  d.status = await page.textContent('[data-p2d-status]');
  await page.$eval('[data-p2d-limit]', e => e.scrollIntoView({block: 'start'})); await settle(page, 150);
  await page.screenshot({path: join(out, `korean-${size[0]}.png`)});
  d.expected = d.left.filter(x => /silicon|Clamped beam|Soft layer|Stokes|Lid|Planar|Creeping|beam; left/.test(x));   // names of the document, and the flow page's examples
  record('SA12 the page in Korean', d.left.length === d.expected.length && /^실행 1이/.test(d.status) && !errors.length, d);
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const size of [[1440, 900], [1280, 800]]) for (const c of CASES) await check(browser, c, size);
  await otherDocument(browser, [1440, 900]);
  await korean(browser, [1440, 900]);
} finally { await browser.close(); }
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
