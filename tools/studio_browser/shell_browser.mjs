// Real-browser checks of Studio's plates and shells in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/shell_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (thresholds fixed before measuring):
//  B   at 1440 × 900 and 390 × 844: each of the four examples opened, edited, run; every field and component shown;
//      the deformed view at another scale; the ply editor and sketch (laminates); the probe; no console error or CSP
//      violation; a drawn canvas; units on the colour bar; Save and Open give version 1 and equal digests.
//  K2  the model tree and the ply editor with the keyboard alone (arrows, Home/End, Enter; move, add, remove).
//  K3  at 390 × 844: no horizontal scroll; the 3D view and the ply sketch inside the viewport.
//  P6  a refusal shown at the field its path names (a laminated shell without its material axis).
//  M8  the mesh check at both sizes: the switch by keyboard, a run above the limit (the roof on 8 × 8 cells) with its
//      verdict and next step, a ply stack without a stress number, a session from before the check, no horizontal scroll.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'shell-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
// the example, a value edit through its settings form
const CASES = [
  {index: 0, name: 'mindlin', select: 'section', form: '[data-shell-isotropic]', fill: {thickness: '12 mm'}, plies: false},
  {index: 1, name: 'angle-ply', select: 'cells', form: '[data-shell-cells]', fill: {nx: '24', ny: '24'}, plies: true},
  {index: 2, name: 'cross-ply', select: 'loads', form: '[data-shell-pressure]', fill: {gauge_pressure: '15 kPa'}, plies: true},
  {index: 3, name: 'roof', select: 'cells', form: '[data-shell-cells]', fill: {nx: '16', ny: '16'}, plies: false},
];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="plates-shells"]');
  await page.click('[data-template="plates-shells"]');
  await page.waitForSelector('[data-shell-run]', {timeout: 30000});
  await page.waitForSelector('[data-shell-example] option[value="3"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
/** pixels of the WebGL canvas that differ from its background */
const drawnPixels = page => page.$eval('[data-shell-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const settle = page => page.waitForTimeout(250);

async function runCase(browser, viewport, c) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport};
  await page.selectOption('[data-shell-example]', String(c.index));
  await page.waitForTimeout(600);
  await page.click(`[data-shell-select="${c.select}"]`);
  await page.waitForSelector(c.form);
  for (const [name, value] of Object.entries(c.fill)) await page.fill(`${c.form} [name="${name}"]`, value);
  await page.click(`${c.form} button[type="submit"]`);
  await page.waitForTimeout(800);
  detail.estimate = await page.textContent('[data-shell-run-estimate]').catch(() => null);
  await page.click('[data-shell-run]');
  await page.waitForSelector('[data-shell-canvas]', {timeout: 180000});
  await page.waitForTimeout(500);
  const fields = await page.$$eval('[data-shell-field] option', os => os.map(o => o.value));
  detail.bars = []; detail.drawn = [];
  for (const f of fields) {
    await page.selectOption('[data-shell-field]', f); await settle(page);
    const comps = await page.$$eval('[data-shell-component] option', os => os.map(o => o.value));
    for (const k of comps) {
      await page.selectOption('[data-shell-component]', k); await settle(page);
      const bar = `${await page.textContent('[data-shell-bar-min]')} … ${await page.textContent('[data-shell-bar-max]')}`;
      detail.bars.push(`${f}|${k}: ${bar}`);
      detail.drawn.push(await drawnPixels(page));
    }
  }
  await page.selectOption('[data-shell-field]', fields[0]); await settle(page);
  const image = () => page.$eval('[data-shell-canvas]', cv => cv.toDataURL());
  await page.fill('[data-shell-scale]', '0'); await page.press('[data-shell-scale]', 'Enter'); await settle(page);
  const flat = await image();
  await page.fill('[data-shell-scale]', '5000'); await page.press('[data-shell-scale]', 'Enter'); await settle(page);
  detail.scaled = {differs: flat !== await image()};
  // the probe: a click on a drawn pixel nearest the canvas centre
  await page.$eval('[data-shell-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
  const spot = await page.$eval('[data-shell-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
    const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data, r = cv.getBoundingClientRect();
    let best = null; for (let y = 0; y < c.height; y += 4) for (let x = 0; x < c.width; x += 4) { const i = 4 * (y * c.width + x);
      if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 60) { const q = (x - c.width / 2) ** 2 + (y - c.height / 2) ** 2;
        if (!best || q < best.q) best = {q, x: r.left + x * r.width / c.width, y: r.top + y * r.height / c.height}; } }
    return best; });
  await page.mouse.click(spot.x, spot.y);
  await settle(page);
  detail.probe = await page.textContent('[data-shell-probe]');
  if (c.plies) {
    await page.click('[data-shell-select="section"]'); await settle(page);
    detail.sketch = await page.$eval('.shell-sketch', s => { const r = s.getBoundingClientRect(); return {rects: s.querySelectorAll('rect').length, inside: r.left >= 0 && r.right <= innerWidth + 0.5}; });
    detail.strainLine = await page.textContent('[data-shell-strain-line]').catch(() => null);
  }
  detail.canvasInside = await page.$eval('[data-shell-canvas]', cv => { const r = cv.getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth + 0.5; });
  detail.csp = await page.evaluate(() => window.__csp);
  detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  await page.screenshot({path: join(out, `${c.name}-${viewport.width}.png`)});
  const barsOk = detail.bars.every(b => /\d (m|rad|N|1\/m|1|N\/m|N m\/m) … .*\d (m|rad|N|1\/m|1|N\/m|N m\/m)$/.test(b));
  const ok = !detail.console.length && !detail.pageErrors.length && !detail.csp.length && detail.drawn.every(n => n > 1000) &&
    barsOk && / = .* at (vertex|triangle) \d+/.test(detail.probe) && detail.scaled.differs &&
    (!c.plies || (detail.sketch.rects >= 2 && detail.sketch.inside)) && (c.name !== 'angle-ply' || /ε\(z\)|Strain/.test(detail.strainLine ?? '')) &&
    (viewport.width > 400 || (!detail.hscroll && detail.canvasInside));
  record(`B ${c.name}-${viewport.width}`, ok, {...detail, barsOk});
  if (viewport.width > 400) {
    const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-shell-save]')]);
    const file = join(out, `${c.name}-session.json`);
    await download.saveAs(file);
    const text = await readFile(file, 'utf8'), saved = JSON.parse(text);
    await page.setInputFiles('[data-shell-session]', file);
    await page.waitForTimeout(1500);
    const [download2] = await Promise.all([page.waitForEvent('download'), page.click('[data-shell-save]')]);
    const file2 = join(out, `${c.name}-session-2.json`);
    await download2.saveAs(file2);
    const text2 = await readFile(file2, 'utf8');
    record(`B save/open ${c.name}`, saved.version === 1 && saved.application === 'plates-shells' && sha(text) === sha(text2),
      {version: saved.version, digest: sha(text), again: sha(text2), bytes: text.length, runs: (saved.runs || []).length});
  }
  await page.close();
}

async function keyboard(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await page.selectOption('[data-shell-example]', '1'); await page.waitForTimeout(600);
  // K2: the tree, one tab stop, arrows, End, Home, Enter
  await page.focus('[data-shell-select][tabindex="0"]');
  const focused = () => page.evaluate(() => document.activeElement?.dataset?.shellSelect ?? null);
  const steps = [];
  await page.keyboard.press('ArrowDown'); steps.push(await focused());
  await page.keyboard.press('End'); steps.push(await focused());
  await page.keyboard.press('Home'); steps.push(await focused());
  for (let i = 0; i < 3; i++) await page.keyboard.press('ArrowDown');
  await page.keyboard.press('Enter'); await page.waitForTimeout(400);
  steps.push(await page.evaluate(() => document.querySelector('[data-shell-select][aria-selected="true"]')?.dataset.shellSelect));
  const stops = await page.$$eval('[data-shell-select]', els => els.filter(e => e.tabIndex === 0).length);
  // the ply editor: move ply 1 down, add after ply 1, remove ply 2, by keyboard
  const layers = () => page.evaluate(() => [...document.querySelectorAll('[data-shell-ply]')].map(p => p.querySelector('[name=rotation]').value));
  const start = await layers();
  await page.focus('[data-shell-ply-down="0"]'); await page.keyboard.press('Enter'); await page.waitForTimeout(500);
  const moved = await layers(), said = await page.textContent('[data-shell-status]').catch(() => '');
  await page.focus('[data-shell-ply-add="0"]'); await page.keyboard.press('Enter'); await page.waitForTimeout(500);
  const added = await layers();
  await page.focus('[data-shell-ply-remove="1"]'); await page.keyboard.press('Enter'); await page.waitForTimeout(500);
  const removed = await layers();
  const ok = JSON.stringify(steps.slice(0, 3)) === JSON.stringify(['planform', 'loads', 'kind']) && steps[3] === 'section' && stops === 1 &&
    JSON.stringify(moved) === JSON.stringify([...start].reverse()) && /moved/.test(said) && added.length === 3 && removed.length === 2 &&
    !seen.console.length && !seen.pageErrors.length;
  record('K2 keyboard', ok, {steps, stops, start, moved, said, added, removed});
  // P6: a laminated shell without its axis, the refusal at the axis field
  await page.selectOption('[data-shell-example]', '2'); await page.waitForTimeout(600);
  await page.evaluate(() => { const i = document.querySelector('[data-shell-select="axis"]'); i.click(); });
  await page.waitForSelector('[data-shell-axis]');
  for (const k of ['x', 'y', 'z']) await page.fill(`[data-shell-axis] [name="${k}"]`, '0');
  await page.click('[data-shell-axis] button[type="submit"]'); await page.waitForTimeout(500);
  const setterRefusal = await page.textContent('[data-shell-status]').catch(() => '');
  await page.click('[data-shell-select="surface"]'); await page.waitForSelector('[data-shell-surface]');
  await page.selectOption('[data-shell-surface] [name="type"]', 'plane'); await page.click('[data-shell-surface] button[type="submit"]');
  await page.waitForTimeout(800);
  await page.click('[data-shell-select="cells"]'); await page.waitForTimeout(300);
  await page.fill('[data-shell-cells] [name="nx"]', '70'); await page.fill('[data-shell-cells] [name="ny"]', '64');
  await page.click('[data-shell-cells] button[type="submit"]'); await page.waitForTimeout(400);
  const bound = await page.textContent('[data-shell-status]').catch(() => '');
  await page.close();
  // the check's refusal at its field: a laminated shell document without its material axis
  const p3 = await openPage(browser, {width: 1440, height: 900});
  const doc = JSON.parse(await readFile('examples/simcase/shell_cross_ply_panel.json', 'utf8'));
  delete doc.physics.panel.material_axis;
  const file = join(out, 'refused-document.json'); await writeFile(file, JSON.stringify(doc, null, 2));
  await p3.page.setInputFiles('[data-shell-file]', file); await p3.page.waitForTimeout(1200);
  const marked = await p3.page.$$eval('[data-shell-select]', els => els.filter(e => e.textContent.includes('⚠')).map(e => e.dataset.shellSelect));
  await p3.page.click('[data-shell-select="axis"]'); await p3.page.waitForTimeout(400);
  const at = await p3.page.$eval('[data-shell-refused]', e => ({field: e.dataset.shellRefused, text: e.textContent})).catch(() => null);
  record('P6 refusal at its field', JSON.stringify(marked) === JSON.stringify(['axis']) && at?.field === 'material_axis' &&
    /laminated shell needs material_axis/.test(at?.text ?? '') && /nonzero length/.test(setterRefusal) && /Studio solves at most 8192/.test(bound),
    {marked, at, setterRefusal, bound});
  await p3.page.close();
}

async function meshCheck(browser, viewport) {
  const {page, seen} = await openPage(browser, viewport);
  const section = async wanted => { await page.waitForSelector(`[data-shell-mesh-check="${wanted}"]`, {timeout: 60000}); return page.textContent('[data-shell-mesh-check]'); };
  const openCells = async (index, nx) => {
    await page.selectOption('[data-shell-example]', String(index)); await page.waitForTimeout(600);
    await page.click('[data-shell-select="cells"]'); await page.waitForSelector('[data-shell-cells]');
    await page.fill('[data-shell-cells] [name="nx"]', nx); await page.fill('[data-shell-cells] [name="ny"]', nx);
    await page.click('[data-shell-cells] button[type="submit"]'); await page.waitForTimeout(500);
  };
  await openCells(3, '8');
  await page.focus('[data-shell-mesh-check-switch]'); await page.keyboard.press('Space'); await page.waitForTimeout(600);
  const on = await page.isChecked('[data-shell-mesh-check-switch]'), estimate = await page.textContent('[data-shell-run-estimate]');
  await page.click('[data-shell-run]');
  const large = await section('large');
  await page.$eval('[data-shell-mesh-check]', e => e.scrollIntoView({block: 'center'}));
  await page.screenshot({path: join(out, `mesh-check-${viewport.width}.png`)});
  const inside = await page.$eval('[data-shell-mesh-check]', e => { const r = e.getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth + 0.5; });
  const hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  await openCells(3, '33'); await page.check('[data-shell-mesh-check-switch]'); await page.waitForTimeout(600);
  const refused = await page.$eval('[data-shell-refused="mesh_check"]', e => e.textContent).catch(() => '');
  await openCells(1, '8'); await page.check('[data-shell-mesh-check-switch]'); await page.waitForTimeout(600);
  await page.click('[data-shell-run]');
  await page.waitForFunction(() => /every ply/.test(document.querySelector('[data-shell-mesh-check]')?.textContent ?? ''), null, {timeout: 60000});
  const plies = await page.textContent('[data-shell-mesh-check]');
  const old = JSON.parse(await readFile('tests/simcase/studio_session_fixtures/shell-shell-roof-run-record.json', 'utf8'));
  const file = join(out, 'before-the-check-session.json');
  await writeFile(file, JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'plates-shells', document: old.document, runs: [old]}));
  await page.setInputFiles('[data-shell-session]', file);
  const before = await section('none');
  const csp = await page.evaluate(() => window.__csp);
  const ok = on && /128 triangles, and 32 more for the mesh check/.test(estimate) && /not shown to be right/.test(large) && /Next, try 16 × 16 cells/.test(large) &&
    /66 x 66 cells/.test(refused) && /Stresses and reserve factors were not compared: every ply/.test(plies) && /Not checked/.test(before) && inside && (viewport.width > 400 || !hscroll) &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`M8 mesh check ${viewport.width}`, ok, {on, estimate, large, refused, plies, before, inside, hscroll, csp, ...seen});
  await page.close();
}

const browser = await chromium.launch();
report.versions = {chromium: browser.version(), node: process.version};
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}])
    for (const c of CASES) await runCase(browser, viewport, c);
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) await meshCheck(browser, viewport);
  await keyboard(browser);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
