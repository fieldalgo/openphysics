// Real-browser checks of the 3D model's Electric currents (J1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_joule_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (Studio 3D physics draft §5; thresholds fixed before measuring):
//  JH6  (browser half) the four refusals in the draft's words with their tree marks: a missing
//       conductivity (card 1, SiO2's not set) and an inner face (a fixed potential on via.z1) marked from the check; two
//       potentials sharing nodes (z1 and x0) and a group without a fixed potential (two separate boxes,
//       opened from a session file) marked after the failed run: 4 / 4;
//  PX6  W12 (1440 × 900 and 390 × 844) for the Electric currents page, the conductivity page and the
//       Joule run page with each of its four quantities: no console error, no CSP violation, the
//       result canvas visible and not empty, no horizontal scroll at 390; screenshots kept. W13
//       keyboard only: Add Electric currents, a ground, Run and the Quantity selector, no pointer event;
//  PX7  Compare: a Joule pair (two runs of card 2 at two potentials): its Joule power and resistance
//       cells equal the pair helper on /values; a mixed pair (a steady heat run and a Joule run): the
//       draft's words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-joule-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], runs: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => { if (r.request().method() === 'POST' && new URL(r.url()).pathname === '/api/model3d/run') { const id = (await r.json().catch(() => ({}))).run; if (id) seen.runs.push(id); } });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    // a file opened over edits asks first (open_asks_browser.mjs checks the question): here it opens without saving
    new MutationObserver(() => { if (document.getElementById('leave-confirm')?.open) document.getElementById('leave-go').click(); })
      .observe(document, {subtree: true, childList: true, attributes: true, attributeFilter: ['open']});
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
    window.__pointer = 0;
    for (const type of ['pointerdown', 'pointerup', 'mousedown', 'mouseup', 'click', 'wheel', 'touchstart'])
      document.addEventListener(type, e => { if (e.isTrusted && (type !== 'click' || e.detail > 0)) window.__pointer++; }, true);
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 60000});
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 300000});
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
const marked = page => page.evaluate(() => [...document.querySelectorAll('[data-m3-node].has-problem')].map(b => b.dataset.m3Node).sort());
async function canvasState(page, selector) {
  return page.evaluate(sel => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none', drawn, pixels: d.length / 4,
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth};
  }, selector);
}
async function heatField(page, kind, key, value) {
  const sel = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await checked(page);
}
/** A card as a Joule model: Electric currents, σ per material, a fixed potential and a ground. */
async function jouleCard(page, cardId, sigma, {potential = ['z0', '1'], ground = 'z1'} = {}) {
  await page.click(`[data-model3d-card="${cardId}"]`); await checked(page);
  await node(page, 'heat'); await page.click('[data-m3-electric="add"]'); await checked(page);
  for (const [m, s] of Object.entries(sigma)) { await node(page, 'elec:sigma'); await heatField(page, 'sigma', m, s); }
  await node(page, 'elec');
  await page.fill('[data-m3-add-potential] [name=name]', potential[0]); await page.fill('[data-m3-add-potential] [name=value]', potential[1]);
  await page.click('[data-m3-add-potential] button[type=submit]'); await checked(page);
  if (ground) {
    await node(page, 'elec');
    await page.fill('[data-m3-add-ground] [name=name]', ground); await page.click('[data-m3-add-ground] button[type=submit]'); await checked(page);
  }
}
const CARD2_SIGMA = {slab: '1', copper: '100'};
const CARD1_SIGMA = {Si: '10', 'Si (top)': '10', SiO2: '1e-6', Cu: '6e7'};

const browser = await chromium.launch();
try {
  // ---- JH6: the four refusals and their marks ------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    const results = {};
    // (2) a missing conductivity, from the check: every material's set but SiO2's
    const {SiO2: _sio2, ...noSiO2} = CARD1_SIGMA;
    await jouleCard(page, 'layer-stack-3d', noSiO2, {potential: ['z1', '1'], ground: 'z0'});
    results.missing = {words: await page.evaluate(() => document.getElementById('m3-run-why')?.textContent || ''), marks: await marked(page)};
    // (1) an inner face, from the check: SiO2's set, a fixed potential on via.z1
    await node(page, 'elec:sigma'); await heatField(page, 'sigma', 'SiO2', CARD1_SIGMA.SiO2);
    await node(page, 'elec');
    await page.fill('[data-m3-add-potential] [name=name]', 'via.z1'); await page.fill('[data-m3-add-potential] [name=value]', '0.5');
    await page.click('[data-m3-add-potential] button[type=submit]'); await checked(page);
    results.innerFace = {words: await page.evaluate(() => document.getElementById('m3-run-why')?.textContent || ''), marks: await marked(page)};
    await node(page, 'elec:fixed:via.z1'); await page.click('[data-m3-unpot="via.z1"]'); await checked(page);
    // (3) two potentials sharing nodes: z1 (1 V) and a ground on x0 (the edge between them), after the run
    await node(page, 'elec:fixed:z0'); await page.click('[data-m3-unpot="z0"]'); await checked(page);
    await node(page, 'elec'); await page.fill('[data-m3-add-ground] [name=name]', 'x0'); await page.click('[data-m3-add-ground] button[type=submit]'); await checked(page);
    await page.click('#m3-run');
    await page.waitForFunction(() => /share nodes/.test(document.getElementById('m3-run-why')?.textContent || ''), null, {timeout: 300000});
    results.shared = {words: await page.evaluate(() => document.getElementById('m3-run-why')?.textContent || ''), marks: await marked(page)};
    await page.screenshot({path: join(out, 'jh6-shared.png'), fullPage: true});
    // (4) a connected group without a fixed potential: two separate boxes, from a session file
    const two = {openphysics: '0.3', name: 'Two pieces', geometry: {version: 1, components: {c: {dimension: '3d', length_unit: 'mm',
      domain: {xmin: 0, xmax: 10, ymin: 0, ymax: 10, zmin: 0, zmax: 1}, background: {material: null},
      features: [{name: 'pad', type: 'box', xmin: 0, xmax: 4, ymin: 0, ymax: 10, zmin: 0, zmax: 1, material: 'cu'},
                 {name: 'via', type: 'box', xmin: 6, xmax: 10, ymin: 0, ymax: 10, zmin: 0, zmax: 1, material: 'cu'}]}}},
      materials: {cu: {electrical_conductivity: '6e7 S/m', thermal_conductivity: '400 W/(m K)'}},
      physics: {heat: {type: 'joule.steady3d', prescribed_electric_potential: {'pad.x0': '1 V', 'pad.x1': '0 V'},
                       prescribed_temperature: {z0: '300 K'}}}, mesh: {element_size: '1 mm'}};
    const session = JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: two});
    await page.setInputFiles('#session-file', {name: 'two-pieces.json', mimeType: 'application/json', buffer: Buffer.from(session)});
    await checked(page);
    await page.click('#m3-run');
    await page.waitForFunction(() => /has no fixed potential/.test(document.getElementById('m3-run-why')?.textContent || ''), null, {timeout: 300000});
    results.group = {words: await page.evaluate(() => document.getElementById('m3-run-why')?.textContent || ''), marks: await marked(page)};
    const want = {
      innerFace: ['Fixed potential needs an outer face; via.z1 is inside.', ['elec:fixed:via.z1']],
      missing: ['Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).', ['elec:sigma']],
      shared: ['Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch.', ['elec:fixed:x0', 'elec:fixed:z1']],
      group: ["The connected group of regions via has no fixed potential.", ['elec']]};
    const matched = Object.entries(want).filter(([k, [w, m]]) => results[k].words.includes(w) && JSON.stringify(results[k].marks) === JSON.stringify(m)).length;
    record('JH6 browser', matched === 4 && !seen.pageErrors.length, {matched, of: 4, results, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX6: W12 at both sizes, then W13 keyboard only ------------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `${viewport.width}x${viewport.height}`;
    const {page, seen} = await open(browser, viewport);
    await jouleCard(page, 'via-slab-3d', CARD2_SIGMA);
    await node(page, 'elec'); await page.screenshot({path: join(out, `px6-electric-${tag}.png`), fullPage: true});
    await node(page, 'elec:sigma'); await page.screenshot({path: join(out, `px6-sigma-${tag}.png`), fullPage: true});
    await page.click('#m3-run'); await completed(page, 1);
    const states = {};
    for (const q of ['temperature', 'electric_potential', 'current_density_magnitude', 'joule_power_density']) {
      await page.selectOption('#m3-quantity', q); await page.waitForTimeout(400);
      states[q] = await canvasState(page, '#m3-result-canvas');
      await page.screenshot({path: join(out, `px6-run-${q}-${tag}.png`), fullPage: true});
    }
    const c = await page.evaluate(() => window.__csp);
    const ok = !seen.console.length && !seen.pageErrors.length && !c.length
      && Object.values(states).every(s => s.visible && s.drawn > 0.02 * s.pixels && (viewport.width !== 390 || s.scrollWidth <= s.innerWidth));
    record(`PX6 W12 ${tag}`, ok, {states, console: seen.console, pageErrors: seen.pageErrors, csp: c});
    await page.close();
  }
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await page.focus('[data-model3d-card="via-slab-3d"]'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('[data-m3-node="heat"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-electric="add"]'); await page.keyboard.press('Enter'); await checked(page);
    for (const [m, s] of Object.entries(CARD2_SIGMA)) {
      await page.focus('[data-m3-node="elec:sigma"]'); await page.keyboard.press('Enter');
      await page.focus(`[data-m3-heat="sigma"][data-m3-key="${m}"]`); await page.keyboard.press('Control+A'); await page.keyboard.type(s); await page.keyboard.press('Enter'); await checked(page);
    }
    await page.focus('[data-m3-node="elec"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-add-potential] [name=name]'); await page.keyboard.press('Control+A'); await page.keyboard.type('z0'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('[data-m3-node="elec"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-add-ground] [name=name]'); await page.keyboard.press('Control+A'); await page.keyboard.type('z1'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('#m3-run'); await page.keyboard.press('Enter'); await completed(page, 1);
    await page.focus('#m3-quantity'); await page.keyboard.press('ArrowDown'); await page.waitForTimeout(400);
    const shown = await page.evaluate(() => document.querySelector('.m3-colourbar .m3-cb-title')?.textContent);
    const pointer = await page.evaluate(() => window.__pointer);
    record('PX6 W13', pointer === 0 && shown === 'Electric potential' && !seen.pageErrors.length, {pointer, shown, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX7: Compare -----------------------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await jouleCard(page, 'via-slab-3d', CARD2_SIGMA);
    await page.click('#m3-run'); await completed(page, 1);
    await node(page, 'elec:fixed:z0'); await heatField(page, 'pot', 'z0', '2');
    await page.click('#m3-run'); await completed(page, 2);
    await page.click('[data-page="Compare"]');
    await page.waitForSelector('#m3-compare-values');
    const cells = await page.evaluate(() => Object.fromEntries([...document.querySelectorAll('#m3-compare-values tbody tr')].map(r => [r.querySelector('th').textContent, [...r.querySelectorAll('td')].map(d => d.textContent)])));
    const want = await page.evaluate(async ids => {
      const C = await import('/workspace-assets/workspace-model3d-compare.mjs');
      const [a, b] = await Promise.all(ids.map(async id => ({values: await (await fetch(`/api/model3d/runs/${id}/values`)).json()})));
      return Object.fromEntries(C.jouleCompareRows(a, b).map(r => [r[0], r.slice(1)]));
    }, seen.runs.slice(-2));
    const same = ['Joule power', 'Resistance', 'Current into z0'].every(k => JSON.stringify(cells[k]) === JSON.stringify(want[k]));
    // a mixed pair: remove Electric currents, run steady heat, compare Run 2 (Joule) with Run 3 (heat)
    await page.click('[data-page="Model"]');
    await node(page, 'elec'); await page.click('[data-m3-electric="remove"]'); await checked(page);
    await page.click('#m3-run'); await completed(page, 3);
    await page.click('[data-page="Compare"]');
    await page.waitForSelector('#m3-compare-a');
    await page.selectOption('#m3-compare-a', '1'); await page.selectOption('#m3-compare-b', '2');   // Run 2 (Joule), Run 3 (heat)
    await page.waitForSelector('#m3-compare-kind');
    const mixed = await page.evaluate(() => document.getElementById('m3-compare-kind')?.textContent);
    await page.screenshot({path: join(out, 'px7-mixed.png'), fullPage: true});
    record('PX7', same && mixed === 'Compare takes two runs of one kind; Run 3 is heat transfer, Run 2 is Joule heating.' && !seen.pageErrors.length,
      {cells: Object.fromEntries(['Joule power', 'Resistance', 'Current into z0'].map(k => [k, cells[k]])), want, mixed, pageErrors: seen.pageErrors});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
