// Large-document timings of Studio's 3D frames page (gate F9), in headless Chromium.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local measurement, not wired into CI (Playwright with a Chromium it can launch). From the repository root, with
// a Studio server running on one thread:
//   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/frame_large_browser.mjs http://127.0.0.1:8765 out-dir
// The documents (fixed before measuring): a space grid of 16 × 16 bays and 10 storeys (8,330 members, line loads on
// its beams) split into 24 parts each, 199,920 galerkin members (the kind's bound is 200,000); and, at Studio's run
// bound N_run = 21,000, the grid of 24 × 22 bays and 12 storeys in one part per member (20,124 members), static and
// with six modes. Times are wall-clock in headless Chromium, whose WebGL is software-rendered (the renderer string is
// recorded). Registered bounds: open and draw at most 5 s, check at most 5 s, a pointer pick under 100 ms; at N_run a
// static run at most 60 s, six modes at most 120 s, the drawing of results at most 5 s.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'frame-large';
await mkdir(out, {recursive: true});
const report = {base, documents: {}, times: {}, bounds: {open_draw: 5, check: 5, pick: 0.1, static_run: 60, modes_run: 120, result_drawing: 5}};

function grid(nx, ny, levels, kind, parts) {
  const nodes = {}, members = {}, name = (i, j, k) => `n${i}_${j}_${k}`;
  for (let k = 0; k <= levels; k++) for (let i = 0; i <= nx; i++) for (let j = 0; j <= ny; j++) nodes[name(i, j, k)] = [4 * i, 4.6 * j, 3.5 * k];
  const m = (key, a, b, o) => { members[key] = {start: a, end: b, section: 's', material: 'physmat:structural_steel', orientation: o}; };
  for (let k = 0; k <= levels; k++) for (let i = 0; i <= nx; i++) for (let j = 0; j <= ny; j++) {
    if (k < levels) m(`c${i}_${j}_${k}`, name(i, j, k), name(i, j, k + 1), [1, 0, 0]);
    if (k > 0 && i < nx) m(`x${i}_${j}_${k}`, name(i, j, k), name(i + 1, j, k), [0, 0, 1]);
    if (k > 0 && j < ny) m(`y${i}_${j}_${k}`, name(i, j, k), name(i, j + 1, k), [0, 0, 1]);
  }
  const held = {};
  for (let i = 0; i <= nx; i++) for (let j = 0; j <= ny; j++) held[name(i, j, 0)] = ['clamped'];
  const frame = {version: 1, length_unit: 'm', subdivision_count: parts, nodes,
    sections: {s: {shape: 'rectangle', width: '200 mm', height: '300 mm'}}, members};
  const entry = {type: kind, held};
  if (kind === 'mechanics.frame3d') entry.member_loads = Object.keys(members).filter(k => !k.startsWith('c'))
    .map(k => ({member: k, line_force_density: ['0 kN/m', '0 kN/m', '-5 kN/m']}));
  else entry.mode_count = 6;
  return {openphysics: '0.3', name: `grid_${nx}x${ny}x${levels}`, geometry: {frame}, physics: {frame: entry}, results: {save_fields: true}};
}

async function openPage(browser) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}});
  const errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  // each document replaces the one before, which holds a run: the page asks first, and the measurement opens it
  page.on('dialog', d => d.accept());
  await page.goto(base + '/workspace');
  await page.click('[data-template="frames"]');
  await page.waitForSelector('[data-frame-run]', {timeout: 60000});
  await page.waitForSelector('[data-frame-estimate]', {timeout: 60000});
  report.renderer = await page.evaluate(() => { const g = document.createElement('canvas').getContext('webgl');
    const x = g?.getExtension('WEBGL_debug_renderer_info'); return x ? g.getParameter(x.UNMASKED_RENDERER_WEBGL) : null; });
  return {page, errors};
}
/** the duration (s) of the last request to a path, from the page's resource timing */
const lastRequest = (page, path) => page.evaluate(p => { const e = performance.getEntriesByType('resource').filter(x => x.name.includes(p)).at(-1);
  return e ? {seconds: e.duration / 1000, end: e.responseEnd} : null; }, path);

async function openDocument(page, doc, file, count) {
  await writeFile(file, JSON.stringify(doc));
  await page.evaluate(() => performance.clearResourceTimings());
  const t0 = await page.evaluate(() => performance.now());
  await page.setInputFiles('[data-frame-file]', file);
  await page.waitForFunction(n => (document.querySelector('[data-frame-estimate]')?.textContent ?? '').startsWith(`${n} galerkin members`),
    count, {timeout: 600000, polling: 50});
  await page.waitForSelector('[data-frame-canvas]');
  const t1 = await page.evaluate(() => new Promise(r => requestAnimationFrame(() => r(performance.now()))));
  const check = await lastRequest(page, '/api/frame/check');
  return {total: (t1 - t0) / 1000, check: check?.seconds ?? null, drawAfterCheck: check ? (t1 - check.end) / 1000 : null};
}

async function pick(page) {
  return page.$eval('[data-frame-canvas]', cv => { const r = cv.getBoundingClientRect(), times = [];
    for (let k = 0; k < 20; k++) { const x = r.left + r.width * (0.3 + 0.02 * k), y = r.top + r.height * 0.5;
      const t = performance.now(); cv.dispatchEvent(new PointerEvent('pointermove', {clientX: x, clientY: y, bubbles: true})); times.push(performance.now() - t); }
    times.sort((a, b) => a - b); return {median: times[10] / 1000, worst: times.at(-1) / 1000, probe: document.querySelector('[data-frame-probe]')?.textContent}; });
}

async function runDocument(page, wait) {
  await page.evaluate(() => { performance.clearResourceTimings(); performance.setResourceTimingBufferSize(100000); });
  const t0 = await page.evaluate(() => performance.now());
  await page.click('[data-frame-run]');
  await page.waitForSelector(wait, {timeout: 1800000, polling: 200});
  const t1 = await page.evaluate(() => new Promise(r => requestAnimationFrame(() => r(performance.now()))));
  const rec = await page.evaluate(() => { const e = performance.getEntriesByType('resource').filter(x => x.name.includes('/record')).at(-1);
    return e ? {start: e.startTime, end: e.responseEnd, bytes: e.encodedBodySize} : null; });
  const status = await page.evaluate(() => { const e = performance.getEntriesByType('resource').filter(x => /\/api\/frame\/runs\/[^/]+$/.test(x.name)).at(-1); return e?.name; });
  const seconds = await page.evaluate(async u => (await (await fetch(u)).json()).seconds, status);
  return {click_to_results: (t1 - t0) / 1000, solve_in_child: seconds, record_fetch: rec ? (rec.end - rec.start) / 1000 : null,
    result_drawing: rec ? (t1 - rec.end) / 1000 : null, record_bytes: rec?.bytes ?? null};
}

const browser = await chromium.launch();
report.versions = {chromium: browser.version(), node: process.version};
try {
  const {page, errors} = await openPage(browser);
  const big = grid(16, 16, 10, 'mechanics.frame3d', 24);
  report.documents.limit = {members: Object.keys(big.geometry.frame.members).length, parts: 24, galerkin_members: 199920, bytes: JSON.stringify(big).length};
  report.times.limit = await openDocument(page, big, join(out, 'limit.json'), 199920);
  report.times.limit.pick = await pick(page);
  console.log('limit', JSON.stringify(report.times.limit));
  const run = grid(24, 22, 12, 'mechanics.frame3d', 1);
  report.documents.n_run = {members: Object.keys(run.geometry.frame.members).length, galerkin_members: 20124};
  report.times.n_run_open = await openDocument(page, run, join(out, 'n-run.json'), 20124);
  report.times.n_run_static = await runDocument(page, '[data-frame-end-rows]');
  console.log('n_run static', JSON.stringify(report.times.n_run_static));
  const modes = grid(24, 22, 12, 'mechanics.frame_modes3d', 1);
  report.times.n_run_modes_open = await openDocument(page, modes, join(out, 'n-run-modes.json'), 20124);
  report.times.n_run_modes = await runDocument(page, '[data-frame-modes]');
  console.log('n_run modes', JSON.stringify(report.times.n_run_modes));
  report.errors = errors;
  await page.screenshot({path: join(out, 'n-run-modes.png')});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
const t = report.times, b = report.bounds;
const verdict = {open_draw: t.limit.total <= b.open_draw, check: t.limit.check <= b.check, pick: t.limit.pick.worst < b.pick,
  static_run: t.n_run_static.click_to_results <= b.static_run, modes_run: t.n_run_modes.click_to_results <= b.modes_run,
  result_drawing: Math.max(t.n_run_static.result_drawing, t.n_run_modes.result_drawing) <= b.result_drawing};
report.verdict = verdict;
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
console.log(JSON.stringify({renderer: report.renderer, verdict}));
