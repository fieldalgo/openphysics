// Real-browser checks of the 3D model's Large-strain plasticity (mechanics.finite_strain_plasticity3d) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository
// dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_finite_plasticity_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered (B1; fixed before measuring), at 1440 × 900 and 390 × 844:
//  - the bar example (examples/simcase/finite_plasticity_bar_stretch.json at physics.solid): Run; the
//    force-displacement curve is drawn with a dot per converged factor; a click on the third dot shows step 3
//    (the step select reads 3, its dot is the current one, the colour bar's range changes from step 5's);
//    the von Mises stress at step 3 is said to be kept at the end of the load path, and is drawn at step 5;
//  - the stopping bar (a perfectly plastic bar under 1.2 σy of nominal traction, P1): the banner reads
//    "Stopped at load factor 0.831702 of 1" and the run row says it, never "done";
//  - the P1 bar: the W-P1-LOCKING warning on the run page and at the tree's element order row;
//  - no console error, no CSP violation, the result canvas drawn, no horizontal scroll at 390; screenshots kept.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-finite-plasticity-browser';
const EXAMPLES = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function barDoc(change = d => d) {
  const data = JSON.parse(await readFile(join(EXAMPLES, 'finite_plasticity_bar_stretch.json'), 'utf8'));
  const [entry] = Object.values(data.physics);
  data.physics = {solid: entry};
  return change(data);
}
const stopping = d => { const p = d.physics.solid; delete p.prescribed_displacement;
  p.traction = {right: ['300 MPa', '0 Pa', '0 Pa']}; p.load_factors = {values: [0.5, 1]}; p.element_order = 1;
  delete d.materials.steel.isotropic_hardening_modulus; return d; };
// its left end held: on rollers the bar strains uniformly, where linear tetrahedra do not lock and nothing is said
const p1 = d => { d.physics.solid.element_order = 1; d.physics.solid.supports = {left: 'fixed'}; return d; };
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: doc});

async function open(browser, viewport) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const runFinished = page => page.waitForFunction(() => document.getElementById('m3-result-canvas') && document.getElementById('m3-steps'),
  null, {timeout: 900000});
const csp = page => page.evaluate(() => window.__csp);
async function canvasState(page) {
  return page.evaluate(() => {
    const c = document.querySelector('#m3-result-canvas'), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0, drawn, scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth,
      bar: document.querySelector('.m3-colourbar')?.getAttribute('aria-label') ?? null,
      why: document.getElementById('m3-field-why')?.textContent ?? null};
  });
}
async function runDoc(page, doc) {
  await openFile(page, 'model.json', sessionText(doc)); await checked(page);
  await page.click('#m3-run'); await runFinished(page);
}

const browser = await chromium.launch();
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = viewport.width;
    // ---- the bar: the curve, a dot click, a field kept at the end only -----------------------------------
    {
      const {page, seen} = await open(browser, viewport);
      await runDoc(page, await barDoc());
      const dots = await page.$$eval('#m3-curve-graph [data-m3-curve-step]', d => d.map(x => x.dataset.m3CurveStep));
      const last = await canvasState(page);
      await page.screenshot({path: join(out, `bar-${tag}-step-5.png`), fullPage: true});
      await page.click('#m3-curve-graph [data-m3-curve-step="3"]');
      await page.waitForFunction(() => document.getElementById('m3-step')?.value === '3', null, {timeout: 60000});
      await page.waitForTimeout(300);
      const third = await canvasState(page);
      const current = await page.$$eval('#m3-curve-graph [aria-current="true"]', d => d.map(x => x.dataset.m3CurveStep));
      await page.screenshot({path: join(out, `bar-${tag}-step-3.png`), fullPage: true});
      await page.selectOption('#m3-quantity', 'von_mises_stress'); await page.waitForTimeout(300);
      const vm3 = await canvasState(page);
      await page.selectOption('#m3-step', '5'); await page.waitForTimeout(300);
      const vm5 = await canvasState(page);
      const violations = await csp(page);
      const narrow = [last, third, vm3, vm5].every(s => s.scrollWidth <= s.innerWidth);
      record(`B1 bar ${tag}`, dots.join() === '1,2,3,4,5' && current.join() === '3' && last.bar !== third.bar
        && /kept at the end of the load path/.test(vm3.why || '') && /Pa/.test(vm5.bar || '') && !vm5.why
        && [last, third, vm5].every(s => s.visible && s.drawn > 0) && narrow
        && !seen.console.length && !seen.pageErrors.length && !violations.length,
        {dots, current, bars: [last.bar, third.bar, vm5.bar], why: vm3.why, narrow, console: seen.console, pageErrors: seen.pageErrors, csp: violations});
      await page.close();
    }
    // ---- the stopping bar --------------------------------------------------------------------------------
    {
      const {page, seen} = await open(browser, viewport);
      await runDoc(page, await barDoc(stopping));
      const banner = await page.textContent('#m3-stopped').catch(() => '');
      const row = await page.textContent('[data-m3-node="run:1"]').catch(() => '');
      const state = await canvasState(page);
      await page.screenshot({path: join(out, `stop-${tag}.png`), fullPage: true});
      const violations = await csp(page);
      record(`B1 stop ${tag}`, /Stopped at load factor 0\.831702 of 1/.test(banner) && /Stopped at load factor 0\.831702 of 1/.test(row)
        && !/done/i.test(row) && state.visible && state.drawn > 0 && state.scrollWidth <= state.innerWidth
        && !seen.console.length && !seen.pageErrors.length && !violations.length,
        {banner, row, console: seen.console, pageErrors: seen.pageErrors, csp: violations});
      await page.close();
    }
    // ---- the P1 bar: the warning --------------------------------------------------------------------------
    {
      const {page, seen} = await open(browser, viewport);
      await runDoc(page, await barDoc(p1));
      const warning = await page.textContent('#m3-run-warning').catch(() => '');
      const order = await page.textContent('[data-m3-node="nl:order"]').catch(() => '');
      await page.screenshot({path: join(out, `p1-${tag}.png`), fullPage: true});
      const violations = await csp(page);
      record(`B1 p1 ${tag}`, /W-P1-LOCKING: 384 of 384 tetrahedra/.test(warning) && /W-P1-LOCKING/.test(order)
        && !seen.console.length && !seen.pageErrors.length && !violations.length,
        {warning, order, console: seen.console, pageErrors: seen.pageErrors, csp: violations});
      await page.close();
    }
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
