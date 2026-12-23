// Real-browser checks of the 3D model's flow kinds (flow.stokes3d and flow.navier_stokes3d) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_flow3d_browser.mjs http://127.0.0.1:8765 out-dir
// Checks:
//  B  at 1440 × 900, 1280 × 800 and 390 × 844, the shipped Stokes duct set on screen from its geometry (Add Stokes flow, five
//     velocities, the outlet traction, the viscosity), Run: the estimate shows while it solves; every colour quantity
//     drawn with its unit (m/s, Pa); a cut along the duct and one across it drawn with arrows (their count and the
//     largest in-plane speed under the legend, in m/s); the probe gives u, |u| and p; the values show each
//     boundary's flow rate and force, the mass and force balances; no console error, no CSP violation, no horizontal
//     scroll at 390; the tab's JS heap after each choice <= 300 MB. Save and Open give version 2, equal digests and
//     the shipped document. The shipped Navier–Stokes duct opened and run (its estimate's slow end is above 2 minutes:
//     Run asks once, with the estimate's range, the memory and the Newton note, focus on Solve): its five fields drawn, the Newton steps and
//     the last residual shown, no force balance and the note why.
//  R  a mesh over the bound (0.2 mm) is refused with the count, the element size that fits (meshed and counted, within
//     the bound) and the words for Python
//     and the command line (after meshing, or at the check when the server keeps that mesh); Cancel of the shipped Navier–Stokes duct 3 s into its solve says
//     cancelled within 2 s.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-flow3d-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const EXAMPLES = join(ROOT, 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
const HEAP_MB = 300;
const example = async name => JSON.parse(await readFile(join(EXAMPLES, `${name}.json`), 'utf8'));
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: doc.physics ? 2 : 1, application: 'model3d', document: doc});
const BARS = {speed: / m\/s /, velocity_x: / m\/s /, velocity_y: / m\/s /, velocity_z: / m\/s /, pressure: / Pa /};

async function open(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const completed = (page, n, timeout = 900000) => page.waitForFunction(n => /Run \d+ done|complete/.test(document.getElementById('mp-messages')?.textContent || '')
  && (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n}`) && document.getElementById('m3-result-canvas'), n, {timeout});
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
const csp = page => page.evaluate(() => window.__csp);
async function canvasState(page, selector) {
  return page.evaluate(sel => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none', drawn,
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth,
      bar: document.querySelector('.m3-colourbar:not(.m3-cut-bar)')?.getAttribute('aria-label') ?? null};
  }, selector);
}
const heapMb = async page => { const c = await page.context().newCDPSession(page); await c.send('HeapProfiler.collectGarbage');
  const m = await c.send('Runtime.getHeapUsage'); return m.usedSize / 2 ** 20; };
async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  const asked = await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false);
  if (asked) await page.click('#save-name-download');
  return readFile(await (await done).path(), 'utf8');
}
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const entry = text => JSON.parse(text).models.find(m => m.kind === 'model3d');
const quantities = page => page.$$eval('#m3-quantity option', o => o.map(x => x.value));
async function field(page, kind, key, value) {
  const sel = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await checked(page);
}
async function submit(page, form, values) {
  for (const [name, value] of Object.entries(values)) await page.fill(`${form} [name=${name}]`, value);
  await page.click(`${form} button[type=submit]`); await checked(page);
}
async function bare() {
  const d = await example('flow_duct_stokes3d'); delete d.physics; delete d.materials.water.dynamic_viscosity; return d;
}
/** The duct's geometry opened, then the shipped duct's physics set on screen, as a person would. */
async function setOnScreen(page) {
  await openFile(page, 'duct.json', sessionText(await bare())); await checked(page);
  await node(page, 'heat'); await page.click('[data-m3-wave="flow.stokes3d"]'); await checked(page);
  await submit(page, '[data-m3-wave-velocity]', {name: 'z0', value: '0 m/s, 0 m/s, 1 mm/s'});
  for (const w of ['left', 'right', 'bottom', 'top']) { await node(page, 'wave'); await submit(page, '[data-m3-wave-velocity]', {name: w, value: '0 m/s, 0 m/s, 0 m/s'}); }
  await node(page, 'wave'); await submit(page, '[data-m3-wave-traction]', {name: 'z1', value: '0 Pa, 0 Pa, 0 Pa'});
  await node(page, 'wave:material'); await field(page, 'wmat', 'water:dynamic_viscosity', '1e-3 Pa s');
}
async function cutAt(page, axis, at) {
  await page.selectOption('#m3-section-axis', axis); await page.fill('#m3-section-at', at); await page.click('#m3-section-go');
  await page.waitForSelector('#m3-cut-bar', {timeout: 30000}); await page.waitForTimeout(300);
  return page.evaluate(() => ({bar: document.getElementById('m3-cut-bar')?.getAttribute('aria-label') || '',
    ends: [...document.querySelectorAll('#m3-cut-bar > span:not(.m3-ramp):not(.m3-cb-title)')].map(s => s.textContent),
    arrows: document.getElementById('m3-cut-arrows')?.textContent ?? null}));
}
/** The run's progress line, polled while it runs: the first one that names the estimate. */
async function estimateLine(page, timeout = 120000) {
  return page.waitForFunction(() => { const t = document.getElementById('m3-run-progress')?.textContent || '';
    return /estimate for [\d,]+ tetrahedra/.test(t) ? t : null; }, null, {timeout, polling: 50}).then(h => h.jsonValue(), () => null);
}

/** Run, then the one-time question of a long solve: its words, its buttons and where the focus is. */
async function confirmStep(page) {
  await page.click('#m3-run');
  await page.waitForSelector('#m3-run-confirm', {timeout: 120000});
  return page.evaluate(() => ({text: document.getElementById('m3-run-progress')?.textContent ?? '',
    buttons: [...document.querySelectorAll('.m3-run-job button')].map(b => b.textContent),
    focused: document.activeElement?.id === 'm3-run-confirm'}));
}

const browser = await chromium.launch();
try {
  const shipped = await example('flow_duct_stokes3d');
  for (const viewport of [{width: 1440, height: 900}, {width: 1280, height: 800}, {width: 390, height: 844}]) {
    const tag = `stokes-${viewport.width}`;
    const {page, seen} = await open(browser, viewport);
    await setOnScreen(page);
    await node(page, 'wave'); await page.screenshot({path: join(out, `${tag}-setup.png`)});
    await page.click('#m3-run');
    const estimate = await estimateLine(page);
    await completed(page, 1);
    const states = [], heaps = [await heapMb(page)];
    for (const q of await quantities(page)) {
      await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
      states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))}); heaps.push(await heapMb(page));
      await page.screenshot({path: join(out, `${tag}-${q}.png`)});
    }
    await page.selectOption('#m3-quantity', 'speed'); await page.waitForTimeout(150);
    const along = await cutAt(page, 'x', '0.43'); await page.screenshot({path: join(out, `${tag}-cut-x.png`)}); heaps.push(await heapMb(page));
    const across = await cutAt(page, 'z', '3'); await page.screenshot({path: join(out, `${tag}-cut-z.png`)});
    await page.selectOption('#m3-section-axis', ''); await page.click('#m3-section-go').catch(() => {});
    for (const [k, a] of ['x', 'y', 'z'].entries()) await page.fill(`[data-m3-probe] [name=${a}]`, ['0.5', '0.5', '3'][k]);
    await page.click('[data-m3-probe] button[type=submit]');
    await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
    const probe = await page.textContent('#m3-probe-result');
    const values = await page.evaluate(() => document.body.innerText);
    const violations = await csp(page);
    const narrow = viewport.width === 390 ? states.every(s => s.scrollWidth <= s.innerWidth) : true;
    const bars = Object.entries(BARS).every(([q, re]) => states.filter(s => s.field === q).every(s => s.bar && re.test(s.bar)));
    const cuts = /m\/s/.test(along.bar) && along.ends.every(e => / m\/s$/.test(e)) && /^Arrows: the in-plane velocity at \d+ points; the longest is .* m\/s\.$/.test(along.arrows || '')
      && /m\/s/.test(across.bar);
    const valuesOk = ['Flow rate (outward), z0', 'Force on the fluid, z1', 'Mass balance', 'Force balance (with the body force)', 'Viscous dissipation']
      .every(w => values.includes(w));
    const probeOk = /^u = \(.*\) m\/s, \|u\| = .* m\/s, p = .* Pa at \(0\.5, 0\.5, 3\) mm, in water\.$/.test(probe.trim());
    record(`B ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length && states.every(s => s.visible && s.drawn > 0)
      && narrow && bars && cuts && valuesOk && probeOk && !!estimate && Math.max(...heaps) <= HEAP_MB,
      {console: seen.console, pageErrors: seen.pageErrors, csp: violations, estimate, probe, along, across, valuesOk,
        bars: states.map(s => s.bar), maxHeapMb: Number(Math.max(...heaps).toFixed(1))});
    if (viewport.width === 1440) {
      const first = await save(page);
      await openFile(page, 'project.json', first); await checked(page);
      const again = await save(page);
      const a = entry(first), c = entry(again), s = a.session;
      const b = {version: s.version, result: s.runs?.[0]?.result, digestEqual: a.digest === c.digest,
        sameAsShipped: canonical(s.document) === canonical(shipped), bytes: first.length,
        valuesEqual: sha(canonical(s.runs[0].values)) === sha(canonical(c.session.runs[0].values))};
      record('B save/open', b.version === 2 && b.result === 'flow-stokes3d-run-v1' && b.digestEqual && b.sameAsShipped && b.valuesEqual, b);
    }
    await page.close();
  }

  // ---- B: the shipped Navier–Stokes duct opened and run -------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'ns.json', sessionText(await example('flow_duct_navier_stokes3d'))); await checked(page);
    const t0 = Date.now();
    const ask = await confirmStep(page);
    await page.screenshot({path: join(out, 'navier-stokes-confirm.png')});
    await page.click('#m3-run-confirm'); await completed(page, 1);
    const seconds = (Date.now() - t0) / 1000, states = [];
    for (const q of await quantities(page)) {
      await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
      states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))});
    }
    await page.screenshot({path: join(out, 'navier-stokes-1440.png')});
    const values = await page.evaluate(() => document.body.innerText);
    const ok = states.length === 5 && states.every(s => s.visible && s.drawn > 0) && /Newton steps/.test(values) && /Last Newton residual/.test(values)
      && !/Force balance/.test(values) && /no balance is computed for Navier–Stokes/.test(values);
    const asked = /^Waiting for you to confirm the solve · estimate for 6,144 tetrahedra: about .+ and up to [\d,]+ MB \(estimate from runs measured on one machine; more Newton steps take longer\)$/.test(ask.text)
      && ask.focused && ask.buttons.join() === 'Solve,Not now';
    record('B navier-stokes', ok && asked && !seen.console.length && !seen.pageErrors.length && !(await csp(page)).length,
      {seconds, ask, fields: states.map(s => s.field), console: seen.console});
    await page.close();
  }

  // ---- R: the bound and Cancel ------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    const over = {...shipped, mesh: {element_size: '0.2 mm'}};
    await openFile(page, 'over.json', sessionText(over)); await checked(page);
    // with the mesh kept (a run of this document before), the check route already applies the bound and Run waits;
    // else Run meshes and refuses before the solve
    const before = await page.$eval('#m3-run', b => b.disabled);
    if (!before) {
      await page.click('#m3-run');
      await page.waitForFunction(() => /Run failed: /.test(document.getElementById('mp-messages')?.textContent || '')
        || /Run failed: /.test(document.getElementById('m3-run-progress')?.textContent || ''), null, {timeout: 120000});
    }
    const words = await page.evaluate(() => document.body.innerText);
    const marked = await page.evaluate(() => !!document.querySelector('[data-m3-node="mesh"].problem, [data-m3-node="mesh"] .problem, [data-m3-node="mesh"][aria-invalid="true"]'));
    await page.screenshot({path: join(out, 'refused.png')});
    // the size that fits is meshed and counted by the server, and its count is within the bound
    const fit = words.match(/A mesh\.element_size of [\d.]+ mm fits \(([\d,]+) tetrahedra, meshed and counted\)/);
    const ok = /12,624 tetrahedra after the corner split; Studio solves 3D flow on at most 10,000/.test(words)
      && !!fit && +fit[1].replace(/,/g, '') <= 10000
      && /The Python API \(simcase\.run, simcase\.solve_flow3d\) and the command line have no such bound/.test(words);
    record('R bound', ok && !seen.pageErrors.length, {atCheck: before, marked, excerpt: (words.match(/mesh\.element_size: the mesh has[^\n]*/) || [''])[0]});
    const ns = await example('flow_duct_navier_stokes3d');
    await openFile(page, 'ns.json', sessionText(ns)); await checked(page);
    await confirmStep(page);
    await page.click('#m3-run-confirm');
    await page.waitForFunction(() => /^Solving/.test(document.getElementById('m3-run-progress')?.textContent || ''), null, {timeout: 120000, polling: 50});
    await page.waitForTimeout(3000);
    const t0 = Date.now();
    await page.click('#m3-run-cancel');
    await page.waitForFunction(() => /cancelled/i.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 10000, polling: 20});
    const seconds = (Date.now() - t0) / 1000;
    record('R cancel', seconds <= 2 && !seen.pageErrors.length && !seen.console.length, {seconds, console: seen.console});
    await page.close();
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
