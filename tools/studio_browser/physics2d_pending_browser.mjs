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
// After a user's review (2026-12-25), the rule "what is shown is what is used" (written before the fix):
//  E8 row change  2D: the left velocity typed as 7 mm/s, another row of the tree chosen, Run: the run uses 7 mm/s (the
//                 left flow rate is 7 times the first run's), the row left is marked as typed and not applied.
//  E9 ply         Plates and shells, the angle-ply plate, Section: the first ply's rotation typed as 10 deg and Run: the
//                 run uses it and the field holds 10 deg; the final message keeps "Applied first".
//  E10 add form   Plates and shells: a filled "Add point force" form is not applied by Run (no force is added); a
//                 half-filled one does not stop Run.
//  E11 save       2D: a typed value and Save session: the file holds the typed value and says so; a refused one writes
//                 nothing and names the field.
//  E12 export     Plates and shells: a value typed on another row, then Save document (the export of the document): the
//                 file holds it.
//  E13 messages   Transient magnetics and 3D frames: a typed value and Run: the final message keeps "Applied first".
// After the recheck (2026-12-25), written before the fix:
//  E14 ply order  the angle-ply plate: the first ply's thickness typed as 60 mm, then its down arrow: the typed ply moves
//                 with its 60 mm (applied first), the other keeps its own thickness.
//  E15 unit       the clamped plate: its thickness typed as 25 mm, the kind row, the unit of thickness set to m, Run: the run
//                 uses 25 mm (0.025 m), and says it applied it.
//  E16 undo       3D frames: the beam's height typed as 450 mm, another row, Run (applied), Undo, Run: the second run is
//                 the first frame's again (450 mm is not applied twice), and no row is marked after a Run.
//  E17 units menu Plates and shells: a unit chosen is no typed text: Run says nothing about "Units" and sends no form.
//  E18 replace    2D: a value typed and not applied (no run, no edit applied), then another example: the page asks.
//  E19 one form   the angle-ply plate, whose ply forms show on the rows Section, Ply 1 and Ply 2 (written before the fix,
//                 after the second recheck): A 70 deg typed on Ply 1's first ply, row Ply 2 (the field shows 70 deg), the
//                 ply moved down, Run: 70 deg goes with that ply; B 60 mm on Ply 1, 80 mm on Ply 2 for the same ply, Run:
//                 80 mm (the newer text); C as B with Apply on 80 mm, Run: 80 mm (an applied value is not overwritten).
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
  const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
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
    record('E13 messages frames', /Run 2 complete/.test(e5.messages) && /Applied first/.test(e5.messages), {messages: e5.messages});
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
  // E8-E13: what is shown is what is used
  {
    const {page: p8, seen: s8} = await openPage(browser);
    await p8.selectOption('[data-p2d-example]', '0'); await settle(p8, 800);
    await runAndWait(p8);
    const r1 = await leftRate(p8);
    await p8.click('[data-p2d-select="boundaries.left"]'); await p8.waitForSelector(LEFT);
    await p8.fill(`${LEFT} [name="c0"]`, '7 mm/s');
    await p8.click('[data-p2d-select="boundaries.top"]'); await settle(p8, 600);
    const marked = await p8.$eval('[data-p2d-select="boundaries.left"]', el => el.hasAttribute('data-typed')).catch(() => false);
    await runAndWait(p8);
    const e8 = {r1, r2: await leftRate(p8), marked, message: await status(p8)};
    record('E8 row change', r1 && e8.r2 && Math.abs(e8.r2 / r1 - 7) < 1e-6 && marked && /Applied first/.test(e8.message), e8);
    // E11: Save session holds the typed value
    await p8.click('[data-p2d-select="boundaries.left"]'); await p8.waitForSelector(LEFT);
    await p8.fill(`${LEFT} [name="c0"]`, '3 mm/s');
    const [dl] = await Promise.all([p8.waitForEvent('download', {timeout: 10000}).catch(() => null), p8.click('[data-p2d-save]')]);
    const text = dl ? await (await dl.createReadStream()).toArray().then(b => Buffer.concat(b).toString('utf8')) : '';
    const saidSave = await status(p8);
    await p8.fill(`${LEFT} [name="c0"]`, 'abc mm/s');
    const [none] = await Promise.all([p8.waitForEvent('download', {timeout: 3000}).catch(() => null), p8.click('[data-p2d-save]')]);
    const e11 = {holds: text.includes('"3 mm/s"'), saidSave, refusedWrote: !!none, refusedSaid: await status(p8)};
    record('E11 save', e11.holds && /Applied first/.test(saidSave) && !e11.refusedWrote && /Not saved/.test(e11.refusedSaid), e11);
    record('E8-E11 no page error', !s8.pageErrors.length, {pageErrors: s8.pageErrors});
    await p8.close();
  }
  {
    const sp = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const errs = []; sp.on('pageerror', e => errs.push(String(e))); sp.on('dialog', d => d.accept());
    await sp.goto(base + '/workspace'); await sp.waitForSelector('[data-template="plates-shells"]'); await sp.click('[data-template="plates-shells"]');
    await sp.waitForSelector('[data-shell-example] option[value="1"]', {state: 'attached', timeout: 30000});
    await sp.selectOption('[data-shell-example]', '1'); await settle(sp, 800);
    await sp.click('[data-shell-select="section"]'); await sp.waitForSelector('[data-shell-ply="0"] [name="rotation"]');
    await sp.fill('[data-shell-ply="0"] [name="rotation"]', '10 deg');
    await sp.click('[data-shell-run]'); await sp.waitForSelector('[data-shell-canvas]', {timeout: 180000}).catch(() => {}); await settle(sp, 800);
    const shellSay = () => sp.evaluate(() => (document.querySelector('[data-shell-status]')?.textContent ?? '') + ' ' + (document.getElementById('file-status')?.textContent ?? ''));
    const e9 = {field: await sp.inputValue('[data-shell-ply="0"] [name="rotation"]').catch(() => null), tree: await sp.textContent('[data-shell-select="section"]').catch(() => null), message: await shellSay()};
    record('E9 ply', e9.field === '10 deg' && /Run 1 complete/.test(e9.message) && /Applied first/.test(e9.message), e9);
    // E10: an add form is no pending value
    await sp.click('[data-shell-select="loads"]'); await sp.waitForSelector('[data-shell-force]');
    const forces = () => sp.$$eval('[data-shell-force-remove]', x => x.length);
    const before = await forces();
    await sp.fill('[data-shell-force] [name="i"]', '1'); await sp.fill('[data-shell-force] [name="j"]', '1');
    if (await sp.$('[data-shell-force] [name="force"]')) await sp.fill('[data-shell-force] [name="force"]', '5 N');
    await sp.click('[data-shell-run]'); await settle(sp, 300);
    await sp.waitForFunction(() => /Run 2 complete/.test((document.querySelector('[data-shell-status]')?.textContent ?? '') + (document.getElementById('file-status')?.textContent ?? '')), null, {timeout: 120000}).catch(() => {});
    const full = {after: await forces(), message: await shellSay()};
    await sp.fill('[data-shell-force] [name="i"]', '2').catch(() => {});
    await sp.click('[data-shell-run]'); await settle(sp, 300);
    await sp.waitForFunction(() => /Run 3 complete/.test((document.querySelector('[data-shell-status]')?.textContent ?? '') + (document.getElementById('file-status')?.textContent ?? '')), null, {timeout: 120000}).catch(() => {});
    const e10 = {before, ...full, half: await shellSay()};
    record('E10 add form', e10.after === before && /Run 2 complete/.test(e10.message) && /Run 3 complete/.test(e10.half), e10);
    // E12: a value typed on Section, then Save document from the first row
    await sp.click('[data-shell-select="section"]'); await sp.waitForSelector('[data-shell-ply="0"] [name="rotation"]');
    await sp.fill('[data-shell-ply="0"] [name="rotation"]', '20 deg');
    await sp.click('[data-shell-select="kind"]'); await sp.waitForSelector('[data-shell-save-document]');
    const [dd] = await Promise.all([sp.waitForEvent('download', {timeout: 10000}).catch(() => null), sp.click('[data-shell-save-document]')]);
    const doc = dd ? await (await dd.createReadStream()).toArray().then(b => Buffer.concat(b).toString('utf8')) : '';
    const e12 = {holds: doc.includes('"20 deg"'), message: await shellSay(), errs};
    record('E12 export', e12.holds && !errs.length, e12);
    await sp.close();
  }
  {
    const mp = await browser.newPage({viewport: {width: 1440, height: 900}});
    const errs = []; mp.on('pageerror', e => errs.push(String(e))); mp.on('dialog', d => d.accept());
    await mp.goto(base + '/workspace'); await mp.waitForSelector('[data-template="transient-magnetics"]'); await mp.click('[data-template="transient-magnetics"]');
    await mp.waitForSelector('[data-mag-example] option[value="0"]', {state: 'attached', timeout: 30000});
    await mp.selectOption('[data-mag-example]', '0'); await settle(mp, 800);
    // the first value form of the inspector on some row: type its own value again plus nothing changed is no edit, so
    // type a changed number into the first text field that holds a quantity
    const rows = await mp.$$eval('[data-mag-select]', b => b.map(x => x.dataset.magSelect));
    let typed = null;
    for (const r of rows) {
      await mp.click(`[data-mag-select="${r}"]`); await settle(mp, 300);
      const field = await mp.$('#inspector form input[type="text"], #inspector form input:not([type])');
      if (!field) continue;
      const v = await field.inputValue(); const m = /^(-?[0-9.]+(?:e-?[0-9]+)?)(\s.*)?$/.exec(v.trim());
      if (!m || Number(m[1]) === 0) continue;
      await field.fill(`${Number(m[1]) * 1.1}${m[2] ?? ''}`); typed = r; break;
    }
    await mp.click('[data-mag-run]'); await settle(mp, 300);
    await mp.waitForFunction(() => /Run 1 complete/.test(document.getElementById('file-status')?.textContent ?? '') || /Run 1 complete/.test(document.querySelector('#inspector')?.textContent ?? ''), null, {timeout: 180000}).catch(() => {});
    const magSay = await mp.evaluate(() => (document.getElementById('file-status')?.textContent ?? '') + ' ' + (document.querySelector('#inspector [role="status"]')?.textContent ?? ''));
    await mp.close();
    record('E13 messages magnetics', !!typed && /Run 1 complete/.test(magSay) && /Applied first/.test(magSay) && !errs.length, {typed, magSay, errs});
  }
  // E14-E18: after the recheck
  {
    const sp = await browser.newPage({viewport: {width: 1440, height: 900}});
    await sp.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective)); });
    const errs = []; sp.on('pageerror', e => errs.push(String(e))); sp.on('dialog', d => d.accept());
    await sp.goto(base + '/workspace'); await sp.waitForSelector('[data-template="plates-shells"]'); await sp.click('[data-template="plates-shells"]');
    await sp.waitForSelector('[data-shell-example] option[value="1"]', {state: 'attached', timeout: 30000});
    await sp.selectOption('[data-shell-example]', '1'); await settle(sp, 800);
    await sp.click('[data-shell-select="section"]'); await sp.waitForSelector('[data-shell-ply="0"] [name="thickness"]');
    const ply = k => sp.evaluate(k => { const f = document.querySelector(`[data-shell-ply="${k}"]`); return f ? [f.querySelector('[name=rotation]').value, f.querySelector('[name=thickness]').value] : null; }, k);
    const before = [await ply(0), await ply(1)];
    await sp.fill('[data-shell-ply="0"] [name="thickness"]', '60 mm');
    await sp.click('[data-shell-ply-down="0"]'); await settle(sp, 800);
    const after = [await ply(0), await ply(1)];
    record('E14 ply order', before[0][0] === '45 deg' && after[1][0] === '45 deg' && after[1][1] === '60 mm' && after[0][0] === before[1][0] && after[0][1] === before[1][1], {before, after});
    // E15, E17: the clamped plate, a thickness typed, the unit changed on another row, Run
    await sp.selectOption('[data-shell-example]', '0'); await settle(sp, 1000);
    await sp.click('[data-shell-select="section"]'); await sp.waitForSelector('[data-shell-isotropic] [name="thickness"]');
    await sp.fill('[data-shell-isotropic] [name="thickness"]', '25 mm');
    await sp.click('[data-shell-select="kind"]'); await sp.waitForSelector('[data-shell-unit="length"]');
    await sp.selectOption('[data-shell-unit="length"]', 'm'); await settle(sp, 800);   // the unit of thickness and radius
    try {
      await sp.click('[data-shell-run]', {noWaitAfter: true, timeout: 10000}).catch(e => errs.push(String(e).slice(0, 120))); await settle(sp, 300);
      await sp.waitForFunction(() => /Run 1 complete/.test((document.querySelector('[data-shell-status]')?.textContent ?? '') + (document.getElementById('file-status')?.textContent ?? '')), null, {timeout: 120000}).catch(() => {});
      const msg = await sp.evaluate(() => (document.querySelector('[data-shell-status]')?.textContent ?? '') + ' ' + (document.getElementById('file-status')?.textContent ?? ''));
      await sp.click('[data-shell-select="section"]'); await sp.waitForSelector('[data-shell-isotropic] [name="thickness"]');
      const thick = await sp.inputValue('[data-shell-isotropic] [name="thickness"]');
      const csp = await sp.evaluate(() => window.__csp);
      record('E15 unit', /^(0\.025 m|25 mm)$/.test(thick) && /Run 1 complete/.test(msg) && /Applied first: /.test(msg), {thick, msg});
      record('E17 units menu', !/Units/.test(msg) && !csp.length && !errs.length, {msg, csp, errs});
    } catch (e) {
      record('E15 unit', false, {error: String(e).slice(0, 200)}); record('E17 units menu', false, {error: String(e).slice(0, 200), csp: await sp.evaluate(() => window.__csp).catch(() => null)});
    }
    await sp.close();
  }
  {
    const fp = await browser.newPage({viewport: {width: 1440, height: 900}});
    const errs = []; fp.on('pageerror', e => errs.push(String(e))); fp.on('dialog', d => d.accept());
    await fp.goto(base + '/workspace'); await fp.waitForSelector('[data-template="frames"]'); await fp.click('[data-template="frames"]');
    await fp.waitForSelector('[data-frame-example] option[value="3"]', {state: 'attached', timeout: 30000});
    await fp.selectOption('[data-frame-example]', '0'); await fp.waitForSelector('[data-frame-canvas]'); await settle(fp, 800);
    const energy = () => fp.$$eval('[data-frame-values] tr', rs => rs[0]?.querySelector('td')?.textContent ?? null);
    const runTo = async n => { await fp.click('[data-frame-run]'); await fp.waitForFunction(n => new RegExp(`Run ${n} complete`).test(document.querySelector('[data-frame-status]')?.textContent ?? document.getElementById('file-status')?.textContent ?? ''), n, {timeout: 120000}).catch(() => {}); await settle(fp, 600); };
    await runTo(1); const e1 = await energy();
    await fp.click('[data-frame-select="sections"]'); await settle(fp);
    await fp.fill('[data-frame-field="geometry.frame.sections.beam.height"] [name="value"]', '450 mm');
    await fp.click('[data-frame-select="document"]'); await settle(fp);
    await runTo(2); const e2 = await energy();
    const markedAfter = await fp.$$eval('[data-frame-select][data-typed]', x => x.length);
    await fp.click('#undo-edit'); await settle(fp, 600);
    await runTo(3); const e3 = await energy();
    record('E16 undo', e1 !== null && e2 !== e1 && e3 === e1 && markedAfter === 0 && !errs.length, {e1, e2, e3, markedAfter, errs});
    await fp.close();
  }
  {
    const {page: rp, seen: rs} = await openPage(browser);
    rp.on('dialog', d => { rs.dialogs.push(d.message()); d.accept(); });
    await rp.selectOption('[data-p2d-example]', '0'); await settle(rp, 800);
    await rp.click('[data-p2d-select="boundaries.left"]'); await rp.waitForSelector(LEFT);
    await rp.fill(`${LEFT} [name="c0"]`, '2 mm/s');
    const n = rs.dialogs.length;
    await rp.selectOption('[data-p2d-example]', '2'); await settle(rp, 800);
    record('E18 replace', rs.dialogs.length === n + 1, {dialogs: rs.dialogs.slice(n)});
    await rp.close();
  }
  // E19: one form shown on several rows keeps one text
  {
    const sp = await browser.newPage({viewport: {width: 1440, height: 900}});
    const errs = []; sp.on('pageerror', e => errs.push(String(e))); sp.on('dialog', d => d.accept());
    await sp.goto(base + '/workspace'); await sp.waitForSelector('[data-template="plates-shells"]'); await sp.click('[data-template="plates-shells"]');
    await sp.waitForSelector('[data-shell-example] option[value="1"]', {state: 'attached', timeout: 30000});
    const open1 = async () => { await sp.selectOption('[data-shell-example]', '1'); await settle(sp, 1000); };
    const row = async r => { await sp.click(`[data-shell-select="${r}"]`); await sp.waitForSelector('[data-shell-ply="0"] [name="thickness"]'); await settle(sp, 300); };
    const ply = k => sp.evaluate(k => { const f = document.querySelector(`[data-shell-ply="${k}"]`); return f ? [f.querySelector('[name=rotation]').value, f.querySelector('[name=thickness]').value] : null; }, k);
    const runOnce = async n => { await sp.click('[data-shell-run]'); await sp.waitForFunction(n => new RegExp(`Run ${n} complete`).test((document.querySelector('[data-shell-status]')?.textContent ?? '') + (document.getElementById('file-status')?.textContent ?? '')), n, {timeout: 120000}).catch(() => {}); await settle(sp, 600); };
    const tree = k => sp.textContent(`[data-shell-select="ply.${k}"]`).catch(() => null);
    // A
    await open1(); await row('ply.0');
    await sp.fill('[data-shell-ply="0"] [name="rotation"]', '70 deg');
    await row('ply.1'); const shown = await ply(0);
    await sp.click('[data-shell-ply-down="0"]'); await settle(sp, 800);
    await runOnce(1);
    const a = {shown, ply0: await tree(0), ply1: await tree(1)};
    // B
    await open1(); await row('ply.0');
    await sp.fill('[data-shell-ply="0"] [name="thickness"]', '60 mm');
    await row('ply.1'); await sp.fill('[data-shell-ply="0"] [name="thickness"]', '80 mm');
    await runOnce(1);
    const b = {ply0: await tree(0)};
    // C
    await open1(); await row('ply.0');
    await sp.fill('[data-shell-ply="0"] [name="thickness"]', '60 mm');
    await row('ply.1'); await sp.fill('[data-shell-ply="0"] [name="thickness"]', '80 mm');
    await sp.click('[data-shell-ply="0"] [data-shell-ply-apply]'); await settle(sp, 800);
    await runOnce(1);
    const c = {ply0: await tree(0)};
    record('E19 one form', shown?.[0] === '70 deg' && /-45 deg/.test(a.ply0 ?? '') && /70 deg/.test(a.ply1 ?? '') &&
      /80 mm/.test(b.ply0 ?? '') && /80 mm/.test(c.ply0 ?? '') && !errs.length, {a, b, c, errs});
    await sp.close();
  }
  record('no console errors', !seen.console.length && !seen.pageErrors.length, {console: seen.console, pageErrors: seen.pageErrors});
  await page.screenshot({path: join(out, 'pending-1440.png')});
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
