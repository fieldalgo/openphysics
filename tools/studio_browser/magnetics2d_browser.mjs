// Real-browser checks of Studio's 2D magnetics in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/magnetics2d_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (thresholds fixed before measuring):
//  B  at 1440 × 900 and 390 × 844: each of the shipped examples opened, edited, run, every field at three instants,
//     the series panel, the probe; no console error or CSP violation, a drawn canvas, no horizontal scroll at 390,
//     units on the colour bar (T, Wb/m, A/m², W/m³, K) and the axes (s, N m, Wb, V, A, W, J); the tab heap <= 300 MB; Save and
//     Open give version 2 and equal digests.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'magnetics2d-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const HEAP_MB = 300;
// the example, a value edit through its settings form, and the units its colour bar and axes must show
const CASES = [
  {index: 0, name: 'busbar', select: 'materials.copper', form: '[data-mag-material]', fill: {electrical_conductivity: '5.8e7 S/m'},
   bar: /\((T|Wb\/m|A\/m\^2)\)/, axes: [/\(A\)/, /\(V\/m\)/, /\(W\/m\)/, /\(J\/m\)/]},
  {index: 1, name: 'coil', select: 'conductors', selectStart: 'coils.coil', form: '[data-mag-drive]', fill: {amplitude: '1 A'},
   bar: /\((T|Wb\/m|A\/m\^2)\)/, axes: [/\(A\)/, /\(V\)/, /\(W\)/, /\(J\)/]},
  {index: 2, name: 'slotless', select: 'speed', form: '[data-mag-speed]', fill: {speed: '9000 deg/s'},
   bar: /\((T|Wb\/m|A\/m\^2)\)/, axes: [/\(N m\)/, /\(Wb\)/, /\(V\)/, /\(A\)/, /\(W\)/, /\(J\)/]},
  {index: 3, name: 'cogging', select: 'magnets.pole', form: '[data-mag-magnet]', fill: {remanence: '1.2 T'},
   bar: /\((T|Wb\/m|A\/m\^2)\)/, axes: [/\(N m\)/, /\(J\)/]},     // no winding: no flux linkage graph
  {index: 4, name: 'harmonic', select: 'frequency', form: '[data-mag-frequency]', fill: {frequency: '50 Hz, 1 kHz, 2 kHz'},
   bar: /\((T|Wb\/m|A\/m\^2)\)/, axes: [/\(W\/m\)/, /\(Ohm\/m\)/, /\(H\/m\)/]},
  {index: 5, name: 'core-loss', select: 'conductors.a', form: '[data-mag-phasor]', fill: {amplitude: '100 A', phase: '30 deg'},
   bar: /\((T|Wb\/m|A\/m\^2|W\/m\^3)\)/, axes: []},                  // one frequency: no graph
  {index: 6, name: 'induction', select: 'materials.copper', form: '[data-mag-material]', fill: {thermal_conductivity: '60 W/(m K)'},
   bar: /\((T|Wb\/m|A\/m\^2|W\/m\^3|K)\)/, axes: []},
];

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
  await page.waitForSelector('[data-template="transient-magnetics"]');
  await page.click('[data-template="transient-magnetics"]');
  await page.waitForSelector('[data-mag-run]', {timeout: 30000});
  await page.waitForSelector('[data-mag-example] option[value="6"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
const heap = async page => { const c = await page.context().newCDPSession(page); await c.send('HeapProfiler.collectGarbage');
  const m = await c.send('Runtime.getHeapUsage'); return m.usedSize / 1048576; };

async function runCase(browser, viewport, c, tag) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport};
  await page.selectOption('[data-mag-example]', String(c.index));
  await page.waitForTimeout(600);
  const key = c.selectStart || c.select;
  await page.click(`[data-mag-select="${key}"]`);
  await page.waitForSelector(c.form);
  for (const [name, value] of Object.entries(c.fill)) await page.fill(`${c.form} [name="${name}"]`, value);
  await page.click(`${c.form} button[type="submit"]`);
  await page.waitForTimeout(800);
  await page.click('[data-mag-run]');
  await page.waitForSelector('[data-mag-canvas]', {timeout: 120000});
  await page.waitForTimeout(500);
  const fields = await page.$$eval('[data-mag-field] option', os => os.map(o => o.value));
  const instants = await page.$$eval('[data-mag-instant] option', os => os.map(o => o.value));
  const chosen = instants.length ? [instants[0], instants[Math.floor(instants.length / 2)], instants.at(-1)] : [null];   // no menu: one state
  detail.bars = []; detail.drawn = [];
  for (const f of fields) {
    await page.selectOption('[data-mag-field]', f);
    for (const k of chosen) {
      if (k !== null) await page.selectOption('[data-mag-instant]', k);
      await page.waitForTimeout(150);
      const label = await page.getAttribute('[data-mag-canvas]', 'aria-label');
      detail.bars.push(`${f}@${k}: ${label}`);
      const drawn = await page.$eval('[data-mag-canvas]', cv => { const g = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data;
        let n = 0; for (let i = 3; i < g.length; i += 4) if (g[i]) n++; return n; });
      detail.drawn.push(drawn);
    }
  }
  await page.selectOption('[data-mag-field]', fields[0]);
  if (instants.length) await page.selectOption('[data-mag-instant]', instants.at(-1));
  await page.waitForTimeout(200);
  const box = await page.$('[data-mag-canvas]').then(e => e.boundingBox());
  await page.click('[data-mag-canvas]', {position: {x: box.width / 2, y: box.height / 2 + 5}});
  detail.probe = await page.textContent('[data-mag-probe]');
  detail.axes = await page.$$eval('.mag-series svg', ss => ss.map(s => s.getAttribute('aria-label') + ' | ' + s.querySelector('text').textContent));
  detail.csp = await page.evaluate(() => window.__csp);
  detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  detail.heapMb = Math.round(await heap(page) * 10) / 10;
  await page.screenshot({path: join(out, `${c.name}-${viewport.width}.png`)});
  const barsOk = detail.bars.every(b => c.bar.test(b));
  const axesOk = c.axes.every(re => detail.axes.some(a => re.test(a)));
  const ok = !detail.console.length && !detail.pageErrors.length && !detail.csp.length && detail.drawn.every(n => n > 1000) &&
    barsOk && axesOk && /=|Outside/.test(detail.probe) && (viewport.width > 400 || !detail.hscroll) && detail.heapMb <= HEAP_MB;
  record(`B ${c.name}-${viewport.width}`, ok, {...detail, barsOk, axesOk});
  // Save and Open (once per case, at the large size)
  if (viewport.width > 400) {
    const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-mag-save]')]);
    const file = join(out, `${c.name}-session.json`);
    await download.saveAs(file);
    const text = await readFile(file, 'utf8'), saved = JSON.parse(text);
    await page.setInputFiles('[data-mag-session]', file);
    await page.waitForTimeout(1500);
    const [download2] = await Promise.all([page.waitForEvent('download'), page.click('[data-mag-save]')]);
    const file2 = join(out, `${c.name}-session-2.json`);
    await download2.saveAs(file2);
    const text2 = await readFile(file2, 'utf8');
    record(`B save/open ${c.name}`, saved.version === 2 && saved.application === 'magnetics2d' && sha(text) === sha(text2),
      {version: saved.version, digest: sha(text), again: sha(text2), bytes: text.length, runs: (saved.runs || []).length});
  }
  await page.close();
}

const browser = await chromium.launch();
report.versions = {chromium: browser.version(), node: process.version};
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}])
    for (const c of CASES) await runCase(browser, viewport, c);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
