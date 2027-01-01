// Real-browser walk of the 3D chain with a loop on Studio's multiphysics page: the temperature goes back into the
// electric conduction (a resistivity that follows it).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check: it does not run in CI and not in the default pytest. It needs Playwright with a Chromium it can
// launch. From the repository root, with a Studio server running:
//   python -m simcase.studio --workspace --no-browser --port 8791 &
//   node tools/studio_browser/multiphysics_feedback3d_browser.mjs http://127.0.0.1:8791 out-dir
// At 1440 × 900 and at 390 × 844:
//  L1  the model opens from its file and Run is enabled; the iteration step and the mesh say what a loop costs.
//  L2  while it runs, the Study sequence shows the iteration going on, and its number grows.
//  L3  Stop answers at once that the run ends with this iteration, in the notice and on the row; the run ends with
//      nothing kept, and no result is asked for.
//  L4  run again: the Coupling check page has the two temperatures, the iterations and every change of the reply; the
//      sequence says "Settled in"; the evidence fold of the run has the check of two materials in series.
//  L5  a loop cut at 3 iterations fails in the engine's words; the button under them opens the iteration step, the
//      limit is raised there and the run settles.
//  L6  a voltage above the end of the steady states fails in the engine's words, which say to lower the potentials; the
//      button opens the electric conduction, the potential is lowered there and the run settles.
//  L7  the session saved and opened in a new page shows the same coupling page.
//  L8  no page error, no CSP violation, no console error, no horizontal scroll at any step.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile, readFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8791', out = process.argv[3] || 'multiphysics-feedback3d-browser';
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const report = {base, checks: {}, timing: {}};
let failed = false;
const check = (name, ok, detail = {}) => { report.checks[name] = {ok: !!ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail).slice(0, 500)}`); };

const bar = JSON.parse(await readFile(join(root, 'examples', 'simcase', 'multiphysics_joule_thermoelastic_bar3d.json'), 'utf8'));
async function model(name, size, alpha, volts) {
  const d = structuredClone(bar);
  d.name = 'Bar with a resistivity that follows the temperature'; d.mesh.element_size = `${size} mm`;
  d.materials.alloy.electrical_conductivity = {model: 'linear_resistivity', reference_conductivity: '1e5 S/m', reference_temperature: '300 K',
    resistivity_temperature_coefficient: `${alpha} 1/K`, valid: {temperature: ['200 K', alpha < 0 ? '545 K' : '1500 K']}};
  d.physics.dc.initial_temperature = '300 K'; d.physics.dc.prescribed_electric_potential.left = `${volts} V`;
  d.couplings.feedback = {from: 'heat.temperature', to: 'dc.temperature', transfer: 'same_mesh'};
  d.study = {type: 'single', loops: [{physics: ['dc', 'heat'], method: 'fixed_point', tolerance: {port: 'heat.temperature', norm: 'max_abs', value: '1e-6 K'}, max_iterations: 60, relaxation: 0.5}]};
  const path = join(out, name + '.json'); await writeFile(path, JSON.stringify(d, null, 2)); return path;
}
const FINE = await model('fine', 0.625, 0.004, 0.2), COARSE = await model('coarse', 2.5, -0.004, 0.2);

async function openPage(browser, viewport) {
  const context = await browser.newContext({viewport, deviceScaleFactor: 2, acceptDownloads: true}), page = await context.newPage();
  const seen = {errors: [], replies: []};
  page.on('console', m => { if (m.type() === 'error') seen.errors.push(m.text()); });
  page.on('pageerror', e => seen.errors.push(String(e)));
  page.on('response', async r => { if (/\/api\/multiphysics\/jobs\/[^/]+\/result$/.test(r.url()) && r.ok()) { try { seen.replies.push(await r.json()); } catch {} } });
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="heated-waveguide"]');
  const text = sel => page.$eval(sel, e => e.textContent.replace(/\s+/g, ' ').trim()).catch(() => null);
  const press = sel => page.$eval(sel, e => { e.scrollIntoView({block: 'center'}); e.click(); });      // a narrow window folds the tree
  const openFile = async path => {
    await page.setInputFiles('#session-file', path);
    await page.waitForFunction(() => document.querySelector('#leave-confirm')?.open || document.querySelector('[data-geometry-3d]') || document.querySelector('[data-mp-run-line]'), null, {timeout: 20000});
    if (await page.$eval('#leave-confirm', d => d.open)) { await page.click('#leave-go'); await page.waitForFunction(() => !document.querySelector('#leave-confirm').open); }
    await page.waitForTimeout(500);
  };
  const ready = () => page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  const start = async () => { await ready(); await page.click('#run-multiphysics'); await page.waitForSelector('#mp-stop', {timeout: 15000}); };
  const ended = () => page.waitForFunction(() => !document.querySelector('#mp-stop'), null, {timeout: 180000});
  const set = async (sel, value) => { await page.fill(sel, String(value)); await page.press(sel, 'Tab'); await page.waitForTimeout(400); };
  const wide = () => page.evaluate(() => document.documentElement.scrollWidth > innerWidth + 1);
  return {page, context, seen, text, press, openFile, ready, start, ended, set, wide};
}
const js = v => String(v);

const browser = await chromium.launch();
try {
  for (const [label, viewport] of [['wide', {width: 1440, height: 900}], ['narrow', {width: 390, height: 844}]]) {
    const s = await openPage(browser, viewport), {page} = s, scrolls = [], shot = name => page.screenshot({path: join(out, `${label}-${name}.png`)});
    const mark = async step => { if (await s.wide()) scrolls.push(step); };
    await s.openFile(FINE); await s.ready();
    await s.press('#tree [data-mp-node="loop:0"]'); await page.waitForTimeout(300);
    const cost = await page.evaluate(() => document.body.textContent.includes('Every iteration solves the electric conduction and the heat once more'));
    check(`L1 ${label}: the model opens and says what its loop costs`, cost); await mark('open');

    await s.start();
    const iteration = async least => { await page.waitForFunction(n => Number(/Iteration (\d+) of up to/.exec(document.querySelector('#sequence').textContent)?.[1] || 0) >= n, least, {timeout: 60000}); return s.text('#sequence'); };
    const one = await iteration(2), two = await iteration(5);
    await page.evaluate(() => document.querySelector('#sequence').scrollIntoView({block: 'end'})); await shot('1-running'); await mark('running');
    check(`L2 ${label}: the iteration going on is shown`, one !== two, {one, two});

    const asked = await page.evaluate(async () => { const t = performance.now(); document.querySelector('#mp-stop').click(); while (!/stopping after this iteration/.test(document.querySelector('#sequence').textContent)) { if (performance.now() - t > 5000 || !document.querySelector('#mp-stop')) return {ms: null}; await new Promise(r => setTimeout(r, 5)); } return {ms: performance.now() - t, notice: document.querySelector('#file-status').textContent, row: document.querySelector('#sequence').textContent.replace(/\s+/g, ' ')}; });
    const t0 = Date.now(); await shot('2-stopping'); await s.ended(); const stop_ms = Date.now() - t0;
    await page.waitForTimeout(300); const after = await s.text('#sequence');
    check(`L3 ${label}: Stop answers at once, ends after the iteration and keeps nothing`, asked.ms !== null && asked.ms <= 1000 && /Stopping after this iteration finishes/.test(asked.notice) && /Stopped/.test(after) && s.seen.replies.length === 0 && !(await page.$('[data-mp-stopped]')), {asked, stop_ms, after, notice: await s.text('#file-status')});
    await mark('stopped');

    await s.start(); await s.ended(); await page.waitForFunction(() => document.querySelector('[data-mp-run-line]'), null, {timeout: 20000});
    await s.press('#canvas [data-mp-node="results:check"]'); await page.waitForSelector('[data-mp-chain-loop]');
    const reply = s.seen.replies.at(-1), [loop] = reply.loops, h = reply.handed_over.feedback;
    const shown = await page.$$eval('[data-mp-chain-loop] [data-residual]', a => a.map(e => e.textContent)), sent = await s.text('[data-coupling="feedback"] [data-sent]'), received = await s.text('[data-coupling="feedback"] [data-received]');
    await page.$eval('[data-mp-chain-loop]', e => e.scrollIntoView({block: 'end'})); await page.waitForTimeout(200); await shot('3-coupling-check'); await mark('check');
    const fold = await page.$('#canvas details.run-evidence'); await fold.evaluate(d => { d.querySelector('summary').click(); }); await page.waitForSelector('#canvas details.run-evidence [data-evidence-check]', {timeout: 15000});
    const evidence = await page.$eval('#canvas details.run-evidence', e => e.textContent); await mark('evidence');
    check(`L4 ${label}: the coupling page has the loop's record`, shown.join() === loop.residuals.map(r => js(r.value) + ' K').join() && sent.startsWith(`${js(h.sent.values[0].value)} K to ${js(h.sent.values[1].value)} K`) && received.startsWith(`${js(h.received.values[0].value)} K to ${js(h.received.values[1].value)} K`) && (await s.text('#sequence')).includes(`Settled in ${loop.iterations} iterations`) && /TF13/.test(evidence), {iterations: loop.iterations, sent, received, tf13: /TF13/.test(evidence)});
    await s.press('#canvas [data-mp-node="results:heat"]'); await page.waitForFunction(() => document.querySelector('#mp-chain-canvas')?.dataset.field, null, {timeout: 15000});
    await page.evaluate(() => document.querySelector('[data-mp-chain-legend]')?.scrollIntoView({block: 'start'})); await page.waitForTimeout(300); await shot('4-heat'); await mark('heat');

    // a loop cut short, mended from the words
    await s.openFile(COARSE); await s.press('#tree [data-mp-node="loop:0"]'); const limit = '[data-mp-number*="max_iterations"], [id*="max_iterations"]'; await page.waitForSelector(limit); await s.set(limit, 3);
    await s.start().catch(() => {}); await s.ended(); await page.waitForSelector('#mp-messages .mp-message.error');
    const cut = await s.text('#mp-messages .mp-message.error'); await page.$eval('#mp-messages .mp-message.error', e => e.scrollIntoView({block: 'center'})); await shot('5-failed'); await mark('failed');
    await s.press('#mp-messages .mp-message.error [data-mp-show-node="loop:0"]'); await page.waitForSelector(limit); await s.set(limit, 60);
    let before = s.seen.replies.length; await s.ready(); await page.click('#run-multiphysics'); await page.waitForFunction(() => /Settled in/.test(document.querySelector('#sequence').textContent) && !document.querySelector('#mp-stop'), null, {timeout: 60000}); await page.waitForTimeout(300);
    check(`L5 ${label}: a loop cut short is mended from its words`, /did not converge in 3 iterations/.test(cut) && /raise max_iterations/.test(cut) && s.seen.replies.length === before + 1, {cut: cut.slice(0, 300)});

    const potential = '#mp-f-physics-dc-prescribed_electric_potential-left';
    await s.press('#tree [data-mp-node="physics:dc"]'); await page.waitForSelector(potential); await s.set(potential, 0.34);
    await s.ready(); await page.click('#run-multiphysics'); await page.waitForSelector('#mp-messages .mp-message.error', {timeout: 60000});
    const above = await s.text('#mp-messages .mp-message.error');
    await s.press('#mp-messages .mp-message.error [data-mp-show-node="physics:dc"]'); await page.waitForSelector(potential); await s.set(potential, 0.2);
    before = s.seen.replies.length; await s.ready(); await page.click('#run-multiphysics'); await page.waitForFunction(() => /Settled in/.test(document.querySelector('#sequence').textContent) && !document.querySelector('#mp-stop') && !document.querySelector('#mp-messages .mp-message.error'), null, {timeout: 60000}); await page.waitForTimeout(300);
    check(`L6 ${label}: a voltage above the end is mended from its words`, /lower the potentials/i.test(above) && /no steady state/.test(above) && s.seen.replies.length === before + 1, {above: above.slice(0, 200)}); await mark('mended');

    await s.press('#canvas [data-mp-node="results:check"]'); await page.waitForSelector('[data-mp-chain-loop]');
    const record = await s.text('[data-mp-chain-loop]'), couplings = await s.text('[data-mp-chain-couplings]');
    await page.evaluate(() => document.querySelector('#save-session').click()); const named = await page.waitForSelector('#save-name-dialog[open] input', {timeout: 5000}).catch(() => null);
    const [download] = await Promise.all([page.waitForEvent('download'), named ? page.press('#save-name-dialog input', 'Enter') : Promise.resolve()]);
    const saved = join(out, `${label}-saved.json`); await download.saveAs(saved);
    const again = await openPage(browser, viewport); await again.openFile(saved); await again.press('nav [data-page=Results]'); await again.page.waitForSelector('#canvas [data-mp-node="results:check"]'); await again.press('#canvas [data-mp-node="results:check"]'); await again.page.waitForSelector('[data-mp-chain-loop]');
    const same = (await again.text('[data-mp-chain-loop]')) === record && (await again.text('[data-mp-chain-couplings]')) === couplings; if (await again.wide()) scrolls.push('reopened');
    check(`L7 ${label}: the session gives the same page back`, same && again.seen.replies.length === 0, {record: record.slice(0, 120)});
    const csp = [...await page.evaluate(() => window.__csp), ...await again.page.evaluate(() => window.__csp)], errors = [...s.seen.errors, ...again.seen.errors];
    check(`L8 ${label}: no error and no horizontal scroll`, !csp.length && !errors.length && !scrolls.length, {csp, errors: errors.slice(0, 4), scrolls});
    report.timing[label] = {stop_answer_ms: asked.ms, stop_ms}; await again.context.close(); await s.context.close();
  }
} catch (e) { failed = true; console.log('FAIL walk', e.stack); report.error = String(e); }
finally { await browser.close(); await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2)); }
process.exit(failed ? 1 : 0);
