// Real-browser checks of text typed and not applied on Studio's 2D page, and of opening another model over an edited one.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_pending_browser.mjs http://127.0.0.1:8765 out-dir
// Checks (written after a review found the fault, before the fix; at 1440 × 900):
//  E1 applied   the flow past a post, the left boundary's velocity typed as 2 mm/s and Run pressed without Apply: the
//               run uses it (the left boundary's flow rate doubles) and the page says it applied it first. Before the
//               fix the run used 1 mm/s and the page said "Run 1 matches the model".
//  E2 refused   "abc mm/s" typed and Run pressed: nothing runs, the page says why, and the text stays in the field.
//  E3 kept      text typed while a run is going is still in its field when the run ends.
//  E4 replace   another example chosen over an edited model asks first: Cancel keeps the model and its runs, OK opens.
//  E5 frames    the 3D frames page, the portal frame run, the beam's height typed as 450 mm without Apply and Run: the
//               run uses it (the strain energy changes, the result is not out of date) and the page says so.
//  E6 cancel    Cancel pressed before the server has answered Run (its answer held 1.5 s): the run is cancelled and
//               keeps no record. Before the fix the press was dropped and the run completed.
//  E7 units     the Plates and shells page, an example opened and Run pressed with nothing typed: it runs, says nothing
//               was applied first and submits no form. Before the fix a units menu showing its first entry ("—") was
//               taken for text typed and not applied, and its form was sent as a page request.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-pending-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 400) => page.waitForTimeout(ms);
const LEFT = '[data-flow-boundary="left"]';

async function openPage(browser) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}});
  const seen = {console: [], pageErrors: [], dialogs: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e) + ' ' + String(e.stack ?? '').split('\n').slice(1, 4).join(' | ')));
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
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 120000});
  await settle(page, 500);
}
const leftRate = page => page.$eval('[data-p2d-row="left"] td', td => Number(td.textContent)).catch(() => null);
const status = page => page.evaluate(() => (document.querySelector('[data-p2d-status]')?.textContent ?? document.getElementById('file-status')?.textContent ?? '').trim());
const label = page => page.textContent('[data-p2d-stale]').catch(() => null);

const browser = await chromium.launch();
try {
  const {page, seen} = await openPage(browser);
  await page.selectOption('[data-p2d-example]', '0'); await settle(page, 800);
  await runAndWait(page);
  const before = await leftRate(page);
  // E1: typed, not applied, Run
  await page.click('[data-p2d-select="boundaries.left"]'); await page.waitForSelector(LEFT);
  await page.fill(`${LEFT} [name="c0"]`, '2 mm/s');
  await runAndWait(page);
  const after = await leftRate(page), e1 = {before, after, label: await label(page), message: await status(page),
    field: await page.inputValue(`${LEFT} [name="c0"]`)};
  record('E1 applied', before !== null && after !== null && Math.abs(after / before - 2) < 1e-6 && /^Run 2 /.test(e1.label ?? '') &&
    /Applied first: /.test(e1.message) && e1.field === '2 mm/s', e1);
  // E2: refused text
  await page.fill(`${LEFT} [name="c0"]`, 'abc mm/s');
  const runsBefore = await page.$$eval('[data-p2d-stale]', x => x.map(e => e.textContent));
  await page.click('[data-p2d-run]'); await settle(page, 800);
  const e2 = {message: await status(page), field: await page.inputValue(`${LEFT} [name="c0"]`).catch(() => null),
    label: await label(page), runsBefore};
  record('E2 refused', /^Not run: /.test(e2.message) && e2.field === 'abc mm/s' && e2.label === runsBefore[0], e2);
  await page.fill(`${LEFT} [name="c0"]`, '2 mm/s');
  // E3: typed while a run is going (a finer mesh, applied, makes the run last a few seconds)
  await page.click('[data-p2d-select="element_size"]'); await page.waitForSelector('[data-flow-size]');
  await page.fill('[data-flow-size] [name="element_size"]', '0.12 mm'); await page.click('[data-flow-size] button[type="submit"]'); await settle(page, 800);
  await page.click('[data-p2d-select="boundaries.left"]'); await page.waitForSelector(LEFT);
  await page.click('[data-p2d-run]'); await settle(page, 300);
  const during = !!(await page.$('[data-p2d-running]'));
  await page.fill(`${LEFT} [name="c0"]`, '3 mm/s');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 120000});
  await settle(page, 600);
  const e3 = {during, field: await page.inputValue(`${LEFT} [name="c0"]`)};
  record('E3 kept', e3.during && e3.field === '3 mm/s', e3);
  // E4: another example over the edited model and its runs
  const title = await page.textContent('#view-detail');
  page.once('dialog', d => { seen.dialogs.push(d.message()); d.dismiss(); });
  await page.selectOption('[data-p2d-example]', '2'); await settle(page, 800);
  const kept = {title: await page.textContent('#view-detail'), runs: await label(page)};
  page.once('dialog', d => { seen.dialogs.push(d.message()); d.accept(); });
  await page.selectOption('[data-p2d-example]', '2'); await settle(page, 800);
  const opened = await page.textContent('#view-detail');
  record('E4 replace', seen.dialogs.length === 2 && /^Opening another model replaces /.test(seen.dialogs[0]) && kept.title === title &&
    !!kept.runs && opened !== title, {dialogs: seen.dialogs, title, kept, opened});
  // E5: the frames page shares the fault and the fix
  {
    const fp = await browser.newPage({viewport: {width: 1440, height: 900}});
    const errs = [];fp.on('pageerror', e => errs.push(String(e)));
    await fp.goto(base + '/workspace'); await fp.waitForSelector('[data-template="frames"]'); await fp.click('[data-template="frames"]');
    await fp.waitForSelector('[data-frame-example] option[value="3"]', {state: 'attached', timeout: 30000});
    await fp.selectOption('[data-frame-example]', '0'); await fp.waitForSelector('[data-frame-canvas]'); await settle(fp, 800);
    const energy = () => fp.$$eval('[data-frame-values] tr', rs => rs[0]?.querySelector('td')?.textContent ?? null);
    await fp.click('[data-frame-run]'); await fp.waitForSelector('[data-frame-end-rows]', {timeout: 120000}); await settle(fp, 500);
    const first = await energy();
    await fp.click('[data-frame-select="sections"]'); await settle(fp);
    const form = '[data-frame-field="geometry.frame.sections.beam.height"]';
    await fp.fill(`${form} [name="value"]`, '450 mm');
    await fp.click('[data-frame-run]');
    await fp.waitForFunction(() => /Run 2 complete/.test(document.querySelector('[data-frame-status]')?.textContent ?? document.getElementById('file-status')?.textContent ?? ''), null, {timeout: 120000}).catch(() => {});
    await settle(fp, 600);
    const e5 = {first, second: await energy(), stale: !!(await fp.$('[data-frame-out-of-date]')), field: await fp.inputValue(`${form} [name="value"]`).catch(() => null),
      messages: await fp.evaluate(() => document.getElementById('file-status')?.textContent ?? ''), errs};
    record('E5 frames', e5.first !== null && e5.second !== null && e5.first !== e5.second && !e5.stale && e5.field === '450 mm' && !errs.length, e5);
    await fp.close();
  }
  // E6: Cancel pressed while the start of the run is still on its way
  {
    const {page: cp, seen: cs} = await openPage(browser);
    await cp.selectOption('[data-p2d-example]', '0'); await settle(cp, 800);
    await cp.route('**/api/physics2d/run', async r => { await new Promise(f => setTimeout(f, 1500)); await r.continue(); });
    await cp.click('[data-p2d-run]');
    await cp.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 10000});
    await cp.click('[data-p2d-cancel]');
    await cp.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 60000}); await settle(cp, 400);
    const e6 = {status: await status(cp), rows: !!(await cp.$('[data-p2d-row="left"]')), errors: cs.pageErrors};
    record('E6 cancel', /cancelled/i.test(e6.status) && !/complete/.test(e6.status) && !e6.rows && !cs.pageErrors.length, e6);
    await cp.close();
  }
  // E7: a menu that shows its first entry holds nothing typed
  {
    const sp = await browser.newPage({viewport: {width: 1440, height: 900}});
    await sp.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective)); });
    const errs = []; sp.on('pageerror', e => errs.push(String(e)));
    await sp.goto(base + '/workspace'); await sp.waitForSelector('[data-template="plates-shells"]'); await sp.click('[data-template="plates-shells"]');
    await sp.waitForSelector('[data-shell-example] option[value="1"]', {state: 'attached', timeout: 30000});
    await sp.selectOption('[data-shell-example]', '0'); await settle(sp, 800);
    const units = !!(await sp.$('form[data-shell-units]'));
    await sp.click('[data-shell-run]', {noWaitAfter: true, timeout: 10000}).catch(e => errs.push(String(e).slice(0, 120)));
    await sp.waitForSelector('[data-shell-canvas]', {timeout: 180000}).catch(() => {});
    await settle(sp, 600);
    const e7 = {units, canvas: !!(await sp.$('[data-shell-canvas]')), status: await sp.evaluate(() => document.querySelector('[data-shell-status]')?.textContent ?? ''),
      messages: await sp.evaluate(() => document.getElementById('file-status')?.textContent ?? ''), csp: await sp.evaluate(() => window.__csp), errs};
    record('E7 units', e7.units && e7.canvas && !/Applied first/.test(e7.status + e7.messages) && !e7.csp.length && !errs.length, e7);
    await sp.close();
  }
  record('no console errors', !seen.console.length && !seen.pageErrors.length, {console: seen.console, pageErrors: seen.pageErrors});
  await page.screenshot({path: join(out, 'pending-1440.png')});
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
