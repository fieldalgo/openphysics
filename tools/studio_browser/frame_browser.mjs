// Real-browser checks of Studio's 3D frames page in the workspace (gate F8).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/frame_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (before measuring), at 1440 × 900 and 390 × 844:
//  F8 open/run   each of the four examples opened, a value edited, run, its results shown: the deformed shape and
//                the six diagrams (static) or the mode list with a selection (modes, buckling), each a drawn canvas;
//                no console error or CSP violation; at 390 × 844 no horizontal scroll and the view inside it.
//  F8 probe      the probe at a drawn station reads a station value and says so.
//  F8 save/open  an unedited example saves as its file; an edited document saved, opened and saved again gives the
//                same bytes; a session saved, opened and saved again gives the same bytes.
//  F8 keyboard   the model tree with the keyboard alone (one tab stop, arrows, Home/End, Enter); Tab moves on from
//                the tree into the settings, and the Run button and the 3D view are reached by Tab.
//  F8 refusal    a refusal shown at the field its path names, its tree row marked.
// Load paths (gate P13, mechanics.frame_large_displacement3d), at 1440 × 900 and 390 × 844:
//  P13 lee       Lee's frame opened from its file and run: the chart with its two limit markers and the λ = 1 line,
//                the state chooser moved by the keyboard alone (Home, ArrowRight, PageUp, End) with aria-valuetext,
//                the step row and the chart's marker naming the same state, the shape drawn.
//  P13 stopped   Lee by load control to λ = 2: a stopped run, its banner's three lines, the ✕ at its last state, the
//                run row "Run n stopped: S states kept".
//  P13 warnings  Lee at 2 kN: W-LOAD-ABOVE-LIMIT in the banner and the warnings list, visible without horizontal
//                scroll at 390.
//  P13 arch      (1440 only) the shallow arch: a marker per critical point of the record, the λ = 1 tick at the edge
//                and no λ = 1 line, the banner in W-LOAD-ABOVE-LIMIT's words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'frame-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
// the example, a value edit (tree group, field path, value)
const CASES = [
  {index: 0, name: 'portal', file: 'frame_portal_lateral_load', group: 'sections', field: 'geometry.frame.sections.beam.height', value: '450 mm', modes: false},
  {index: 1, name: 'cantilever', file: 'frame_cantilever_tip_load', group: 'sections', field: 'geometry.frame.sections.bar.width', value: '120 mm', modes: false},
  {index: 2, name: 'beam-modes', file: 'frame_beam_modes', group: 'study', field: 'physics.frame.mode_count', value: '6', modes: true},
  {index: 3, name: 'column-buckling', file: 'frame_column_buckling', group: 'study', field: 'physics.frame.mode_count', value: '3', modes: true},
];
const DIAGRAMS = ['N', 'Vy', 'Vz', 'T', 'My', 'Mz'];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="frames"]');
  await page.click('[data-template="frames"]');
  await page.waitForSelector('[data-frame-run]', {timeout: 30000});
  await page.waitForSelector('[data-frame-example] option[value="3"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
/** pixels of the WebGL canvas that differ from its background */
const drawnPixels = page => page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const settle = page => page.waitForTimeout(300);
/** the drawn pixel nearest the canvas centre, in page coordinates */
const drawnSpot = page => page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data, r = cv.getBoundingClientRect();
  let best = null; for (let y = 0; y < c.height; y += 2) for (let x = 0; x < c.width; x += 2) { const i = 4 * (y * c.width + x);
    if (d[i + 1] > d[i] + 40 && d[i + 1] > d[i + 2]) { const q = (x - c.width / 2) ** 2 + (y - c.height / 2) ** 2;     // a green diagram pixel
      if (!best || q < best.q) best = {q, x: r.left + x * r.width / c.width, y: r.top + y * r.height / c.height}; } }
  return best; });

async function save(page, selector, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click(selector)]);
  const file = join(out, name);
  await download.saveAs(file);
  return {file, text: await readFile(file, 'utf8')};
}

async function runCase(browser, viewport, c) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport};
  await page.selectOption('[data-frame-example]', String(c.index));
  await page.waitForSelector('[data-frame-canvas]', {timeout: 30000}); await page.waitForTimeout(800);
  if (viewport.width > 400) {                       // an unedited example saves as its file
    await page.click('[data-frame-select="document"]'); await settle(page);
    const saved = await save(page, '[data-frame-save-document]', `${c.name}-unedited.json`);
    detail.unedited = saved.text === await readFile(`examples/simcase/${c.file}.json`, 'utf8');
  }
  await page.click(`[data-frame-select="${c.group}"]`); await settle(page);
  const form = `[data-frame-field="${c.field}"]`;
  await page.fill(`${form} [name="value"]`, c.value);
  await page.click(`${form} button[type="submit"]`); await page.waitForTimeout(800);
  detail.estimate = await page.textContent('[data-frame-estimate]').catch(() => null);
  const t0 = Date.now();
  await page.click('[data-frame-run]');
  await page.waitForSelector(c.modes ? '[data-frame-modes]' : '[data-frame-end-rows]', {timeout: 180000});
  detail.runSeconds = (Date.now() - t0) / 1000;
  await page.waitForTimeout(500);
  detail.drawn = {};
  if (c.modes) {
    detail.drawn.mode1 = await drawnPixels(page);
    const label1 = await page.textContent('[data-frame-scale-label]');
    await page.check('[data-frame-mode][value="1"]'); await settle(page);
    detail.drawn.mode2 = await drawnPixels(page);
    detail.modeLabels = [label1, await page.textContent('[data-frame-scale-label]')];
    detail.modeRows = await page.$$eval('[data-frame-modes] tr', rs => rs.length - 1);
  } else {
    for (const show of ['deformed', ...DIAGRAMS]) {
      await page.selectOption('[data-frame-show]', show); await settle(page);
      detail.drawn[show] = await drawnPixels(page);
    }
    await page.selectOption('[data-frame-show]', 'My'); await settle(page);
    await page.$eval('[data-frame-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
    const spot = await drawnSpot(page);
    if (spot) { await page.mouse.move(spot.x, spot.y); await settle(page); }
    detail.probe = await page.textContent('[data-frame-probe]');
    detail.scaleLabel = await page.textContent('[data-frame-scale-label]');
    detail.tables = await page.$$eval('[data-frame-end-rows] tr', rs => rs.length - 1);
  }
  detail.canvasInside = await page.$eval('[data-frame-canvas]', cv => { const r = cv.getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth + 0.5; });
  detail.csp = await page.evaluate(() => window.__csp);
  detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  await page.screenshot({path: join(out, `${c.name}-${viewport.width}.png`), fullPage: false});
  const drawnOk = Object.values(detail.drawn).every(n => n > 500);
  const resultsOk = c.modes ? /^Mode 1: × /.test(detail.modeLabels[0]) && /^Mode 2: × /.test(detail.modeLabels[1]) && detail.modeRows >= 2
    : /, station .* m from its start: .* \(a station value; nothing between stations is computed\)/.test(detail.probe ?? '') &&
      /^Diagram My: 1 kN m = .* m$/.test(detail.scaleLabel) && detail.tables >= 2;
  const ok = !detail.console.length && !detail.pageErrors.length && !detail.csp.length && drawnOk && resultsOk &&
    (viewport.width > 400 ? detail.unedited : (!detail.hscroll && detail.canvasInside));
  record(`F8 open/run ${c.name}-${viewport.width}`, ok, detail);
  if (viewport.width > 400) {
    await page.click('[data-frame-select="document"]'); await settle(page);
    const one = await save(page, '[data-frame-save-document]', `${c.name}-edited.json`);
    await page.setInputFiles('[data-frame-file]', one.file); await page.waitForTimeout(1200);
    await page.click('[data-frame-select="document"]'); await settle(page);
    const two = await save(page, '[data-frame-save-document]', `${c.name}-edited-2.json`);
    const edited = JSON.parse(one.text), path = c.field.split('.');
    let v = edited; for (const k of path) v = v?.[k];
    const s1 = await save(page, '[data-frame-save]', `${c.name}-session.json`);
    await page.setInputFiles('[data-frame-session]', s1.file); await page.waitForTimeout(1500);
    const s2 = await save(page, '[data-frame-save]', `${c.name}-session-2.json`);
    const session = JSON.parse(s1.text);
    record(`F8 save/open ${c.name}`, sha(one.text) === sha(two.text) && String(v) === c.value && session.version === 1 &&
      session.application === 'frames' && sha(s1.text) === sha(s2.text),
      {document: sha(one.text), again: sha(two.text), edited: v, session: sha(s1.text), sessionAgain: sha(s2.text), runs: (session.runs || []).length});
  }
  await page.close();
}

async function keyboard(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await page.selectOption('[data-frame-example]', '0'); await page.waitForTimeout(800);
  await page.focus('[data-frame-select][tabindex="0"]');
  const focused = () => page.evaluate(() => document.activeElement?.dataset?.frameSelect ?? null);
  const steps = [];
  await page.keyboard.press('ArrowDown'); steps.push(await focused());
  await page.keyboard.press('End'); steps.push(await focused());
  await page.keyboard.press('Home'); steps.push(await focused());
  for (let i = 0; i < 3; i++) await page.keyboard.press('ArrowDown');
  await page.keyboard.press('Enter'); await page.waitForTimeout(400);
  steps.push(await page.evaluate(() => document.querySelector('[data-frame-select][aria-selected="true"]')?.dataset.frameSelect));
  const stops = await page.$$eval('[data-frame-select]', els => els.filter(e => e.tabIndex === 0).length);
  // Tab order from the selected tree row: into the settings, then on to the run button and the 3D view
  await page.focus('[data-frame-select][tabindex="0"]');
  const order = [];
  for (let i = 0; i < 400 && !(order.includes('run') && order.includes('canvas')); i++) {
    await page.keyboard.press('Tab');
    order.push(await page.evaluate(() => { const e = document.activeElement;
      return e?.matches('[data-frame-run]') ? 'run' : e?.matches('[data-frame-canvas]') ? 'canvas' : e?.closest('#inspector') ? 'settings' : e?.closest('#tree') ? 'tree' : e?.tagName ?? null; }));
  }
  const first = order.findIndex(x => x === 'settings'), run = order.indexOf('run'), canvas = order.indexOf('canvas');
  const ok = JSON.stringify(steps.slice(0, 3)) === JSON.stringify(['nodes', 'units', 'document']) && steps[3] === 'members' && stops === 1 &&
    first === 0 && run > first && canvas > run && !seen.console.length && !seen.pageErrors.length;
  record('F8 keyboard', ok, {steps, stops, order: order.slice(0, 60), first, run, canvas});
  // a refusal at its field: a negative section width
  await page.click('[data-frame-select="sections"]'); await settle(page);
  const form = '[data-frame-field="geometry.frame.sections.beam.width"]';
  await page.fill(`${form} [name="value"]`, '-200 mm'); await page.click(`${form} button[type="submit"]`); await page.waitForTimeout(1000);
  const at = await page.$eval('[data-frame-refused]', e => ({field: e.dataset.frameRefused, text: e.textContent})).catch(() => null);
  const marked = await page.$$eval('[data-frame-select]', els => els.filter(e => e.hasAttribute('data-frame-refused-row')).map(e => e.dataset.frameSelect));
  record('F8 refusal at its field', at?.field === 'geometry.frame.sections.beam.width' && /width must be > 0 m/.test(at?.text ?? '') &&
    JSON.stringify(marked) === JSON.stringify(['sections']), {at, marked});
  await page.screenshot({path: join(out, 'refusal-1440.png')});
  await page.close();
}

// -- load paths (P13)
const LEE = 'examples/simcase/frame_lee_large_displacement.json';
async function pathDocuments() {
  const lee = JSON.parse(await readFile(LEE, 'utf8')), docs = {lee: LEE};
  const write = async (name, doc) => { const file = join(out, `${name}.json`); await writeFile(file, JSON.stringify(doc, null, 2) + '\n'); docs[name] = file; };
  const past = structuredClone(lee); past.name = 'lee_past';
  past.physics.frame.path = {control: 'load', load_factors: {values: [0.5, 1.0, 1.5, 2.0]}};
  await write('lee_past', past);
  const two = structuredClone(lee); two.name = 'lee_2kn';
  two.physics.frame.nodal_loads = [{node: 'load', force: ['0 kN', '-2 kN', '0 kN']}];
  two.physics.frame.path = {control: 'arc_length', arc_length: {initial: '7 cm', maximum: '28 cm', max_steps: 400, stop_load_factor: 1}};
  await write('lee_2kn', two);
  // the shallow arch of the kind's tests (frame_large_cases.parabolic_arch): 20 chords, pinned in its plane
  const nodes = {}, members = {}, held = {}, n = 20;
  for (let i = 0; i <= n; i++) { const x = (2 * i) / n - 1; nodes[`n${i}`] = [x, 0.15 * (1 - x * x), 0]; held[`n${i}`] = ['uz', 'rx', 'ry']; }
  held.n0 = held[`n${n}`] = ['ux', 'uy', 'uz', 'rx', 'ry'];
  for (let i = 0; i < n; i++) members[`m${i + 1}`] = {start: `n${i}`, end: `n${i + 1}`, section: 'square', material: 'steel', orientation: [0, 0, 1]};
  await write('arch', {openphysics: '0.3', name: 'arch', geometry: {frame: {version: 1, length_unit: 'm', nodes,
    sections: {square: {shape: 'rectangle', width: '20 mm', height: '20 mm'}}, members}},
    materials: {steel: {youngs_modulus: '200 GPa', poisson_ratio: 0.3}},
    physics: {frame: {type: 'mechanics.frame_large_displacement3d', held, nodal_loads: [{node: 'n10', force: ['10 N', '-10 kN', '0 N']}],
      path: {control: 'arc_length', arc_length: {}}}}, results: {save_fields: true}});
  return docs;
}
async function runPath(page, file) {
  await page.setInputFiles('[data-frame-file]', file); await page.waitForTimeout(1200);
  await page.waitForSelector('[data-frame-estimate]', {timeout: 30000});
  const t0 = Date.now();
  await page.click('[data-frame-run]');
  await page.waitForSelector('[data-frame-path-chart]', {timeout: 300000});
  await page.waitForSelector('[data-frame-run]:not([disabled])', {timeout: 60000});
  await page.waitForTimeout(600);
  return (Date.now() - t0) / 1000;
}
const stateNow = page => page.evaluate(() => { const i = document.querySelector('[data-frame-state]');
  return {value: Number(i.value), text: i.getAttribute('aria-valuetext'), row: document.querySelector('[data-frame-step-row]').textContent,
    marker: Number(document.querySelector('[data-frame-state-at]')?.dataset.frameStateAt ?? -1)}; });
const noHscroll = page => page.evaluate(() => document.documentElement.scrollWidth <= document.documentElement.clientWidth + 1);
async function paths(browser, viewport, docs) {
  const wide = viewport.width > 400, tag = viewport.width;
  {
    const {page, seen} = await openPage(browser, viewport);
    const seconds = await runPath(page, docs.lee);
    const marks = await page.$$eval('[data-frame-critical]', els => els.map(e => e.dataset.kind));
    const full = await page.$$eval('[data-frame-full-load]', els => els.length);
    await page.focus('[data-frame-state]');
    const states = [];
    for (const key of ['Home', 'ArrowRight', 'ArrowRight', 'ArrowRight', 'PageUp', 'End']) { await page.keyboard.press(key); await page.waitForTimeout(150); states.push(await stateNow(page)); }
    await page.selectOption('[data-frame-show]', 'shape'); await page.waitForTimeout(500);
    const pixels = await drawnPixels(page);
    const S = states.at(-1).value + 1;
    const want = [0, 1, 2, 3, 13, S - 1];
    const same = states.every((s, i) => s.value === want[i] && s.marker === want[i] && s.text.startsWith(`state ${want[i]} of ${S - 1}: `) && s.row.startsWith(`State ${want[i]} of ${S - 1}: `));
    const ok = JSON.stringify(marks) === '["limit","limit"]' && full === 1 && same && pixels > 500 && !seen.console.length && !seen.pageErrors.length &&
      (wide || await noHscroll(page));
    record(`P13 lee-${tag}`, ok, {seconds, marks, full, states, pixels, console: seen.console, pageErrors: seen.pageErrors});
    await page.screenshot({path: join(out, `path-lee-${tag}.png`), fullPage: true});
    await page.close();
  }
  {
    const {page, seen} = await openPage(browser, viewport);
    await runPath(page, docs.lee_past);
    await page.waitForSelector('[data-frame-stopped]', {timeout: 30000});
    const lines = await page.$$eval('[data-frame-stopped-line]', els => els.map(e => e.textContent));
    const mark = await page.$$eval('[data-frame-stopped-mark]', els => els.length);
    const role = await page.$eval('[data-frame-stopped]', e => e.getAttribute('role'));
    const status = await page.textContent('[data-frame-status]').catch(() => null);
    const ok = lines.length === 3 && /^The path stopped at λ = 1\.500 \(state 3\)\.$/.test(lines[0]) && lines[1] === 'It was going to: λ = 2.000' &&
      lines[2].startsWith('Reason: ') && mark === 1 && role === 'alert' && /^Run \d+ stopped: 4 states kept\.$/.test(status ?? '') &&
      !seen.pageErrors.length && (wide || await noHscroll(page));
    record(`P13 stopped-${tag}`, ok, {lines, mark, role, status, pageErrors: seen.pageErrors});
    await page.screenshot({path: join(out, `path-stopped-${tag}.png`), fullPage: true});
    await page.close();
  }
  {
    const {page, seen} = await openPage(browser, viewport);
    await runPath(page, docs.lee_2kn);
    const banner = await page.textContent('[data-frame-limit-banner]').catch(() => null);
    const listed = await page.$$eval('[data-frame-warning-item]', els => els.map(e => ({code: e.dataset.frameWarningItem, inside: e.getBoundingClientRect().right <= innerWidth + 0.5})));
    const tree = await page.$$eval('[data-frame-warned-row]', els => els.map(e => [e.dataset.frameSelect, e.dataset.frameWarnedRow]));
    const ok = /^This frame does not carry the load you gave it/.test(banner ?? '') && listed.some(w => w.code === 'W-LOAD-ABOVE-LIMIT') &&
      listed.every(w => w.inside) && JSON.stringify(tree) === '[["loads","1"]]' && await noHscroll(page) && !seen.pageErrors.length;
    record(`P13 warnings-${tag}`, ok, {banner, listed, tree, pageErrors: seen.pageErrors});
    await page.screenshot({path: join(out, `path-warnings-${tag}.png`), fullPage: true});
    await page.close();
  }
  if (wide) {
    const {page, seen} = await openPage(browser, viewport);
    await runPath(page, docs.arch);
    const marks = await page.$$eval('[data-frame-critical]', els => els.length);
    const rows = await page.$$eval('[data-frame-critical-table] tr', rs => rs.length - 1);
    const line = await page.$$eval('[data-frame-full-load]', els => els.length);
    const edge = await page.$$eval('[data-frame-full-load-edge]', els => els.length);
    const banner = await page.textContent('[data-frame-limit-banner]').catch(() => null);
    const first = await page.textContent('[data-frame-critical-label="0"]').catch(() => null);
    const ok = marks === rows && marks >= 1 && first === 'limit λ = 0.8931' && line === 0 && edge === 1 &&
      /λ = 1 is not reached on the computed path$/.test(banner ?? '') && !seen.pageErrors.length;
    record(`P13 arch-${tag}`, ok, {marks, rows, line, edge, banner, first, pageErrors: seen.pageErrors});
    await page.screenshot({path: join(out, `path-arch-${tag}.png`), fullPage: true});
    await page.close();
  }
}

const browser = await chromium.launch();
report.versions = {chromium: browser.version(), node: process.version};
try {
  const only = process.argv[4];                     // "paths": the load-path checks alone
  const docs = await pathDocuments();
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    if (only !== 'paths') for (const c of CASES) await runCase(browser, viewport, c);
    await paths(browser, viewport, docs);
  }
  if (only !== 'paths') await keyboard(browser);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
