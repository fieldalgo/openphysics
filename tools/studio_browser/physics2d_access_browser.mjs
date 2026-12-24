// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page for keyboard and screen-reader readers, in Chromium against a running Studio:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_access_browser.mjs http://127.0.0.1:8765 out-dir
// The porous electrode stepped in time (electrochemistry), at 1440 and 390 pixels:
//  A1 a refused edit by the keyboard: the collector potential's Value typed as "abc" and applied with Enter. The field
//     keeps "abc", has aria-invalid="true" and aria-describedby naming the refusal, which is role=alert just after the
//     field; focus stays on the field. Then "-40 mV" with Enter: accepted, the field is valid and the refusal gone.
//  A2 the lists only choose: with the keyboard on Open example, ArrowDown steps to the porous electrode one option at a
//     time and opens nothing (the page heading's detail is unchanged, focus stays on the list); Tab reaches its Open
//     button, and Enter opens the example, keeps focus on Open and the list shows the open example. ArrowDown on
//     Problem types opens nothing either. After a run, ArrowDown on Colour by and on Colour range redraws the map and
//     keeps focus on the list.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
const require = createRequire(import.meta.url);
const {chromium} = require('playwright');

const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-access-browser';
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const EXAMPLE = /^Tertiary in time: a porous electrode/;
const report = {base, checks: []};
let failed = false;
const record = (name, ok, detail) => { report.checks.push({name, ok, ...detail}); if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);
const focusedName = page => page.evaluate(() => { const e = document.activeElement; return !e || e === document.body ? 'body' : (e.getAttribute('aria-label') || e.tagName); });

const detail = page => page.textContent('#view-detail');
const shown = (page, sel) => page.$eval(sel, s => s.options[s.selectedIndex]?.textContent ?? '');

async function openByKeys(page, pattern, v, seen) {
  const index = await page.waitForFunction(p => [...document.querySelectorAll('[data-p2d-example] option')]
    .findIndex(o => new RegExp(p).test(o.textContent)), pattern.source, {timeout: 30000}).then(h => h.jsonValue());
  const d = {start: await detail(page), steps: []};
  await page.focus('[data-p2d-example]');
  const from = await page.$eval('[data-p2d-example]', s => s.selectedIndex);
  for (let i = from; i < index; i++) {
    await page.keyboard.press('ArrowDown'); await settle(page, 60);
    if (i === from || i === index - 1) d.steps.push({detail: await detail(page), focus: await focusedName(page), choice: await shown(page, '[data-p2d-example]')});
  }
  await page.keyboard.press('Tab'); d.tabbed = await focusedName(page);
  await page.keyboard.press('Enter'); await settle(page, 1500);
  d.opened = {detail: await detail(page), focus: await focusedName(page), choice: await shown(page, '[data-p2d-example]')};
  await page.focus('[data-p2d-type]'); const type = await shown(page, '[data-p2d-type]');
  await page.keyboard.press('ArrowDown'); await settle(page, 400);
  d.typeStep = {detail: await detail(page), focus: await focusedName(page), from: type, choice: await shown(page, '[data-p2d-type]')};
  await page.keyboard.press('ArrowUp'); await settle(page, 200);   // back to the open type
  const ok = d.steps.length === 2 && d.steps.every(x => x.detail === d.start && x.focus === 'SELECT') && EXAMPLE.test(d.steps.at(-1).choice) &&
    d.tabbed === 'Open the chosen example' && /porous electrode/.test(d.opened.detail) && d.opened.focus === 'Open the chosen example' &&
    EXAMPLE.test(d.opened.choice) && d.typeStep.detail === d.opened.detail && d.typeStep.focus === 'SELECT' && d.typeStep.choice !== d.typeStep.from &&
    !seen.pageErrors.length;
  record(`A2 lists only choose ${v.name}`, ok, d);
}
async function viewLists(page, v, seen) {
  await page.focus('[data-p2d-run]'); await page.keyboard.press('Enter');
  await page.waitForSelector('[data-p2d-range]', {timeout: 120000}); await settle(page, 800);
  const d = {};
  for (const sel of ['[data-p2d-field]', '[data-p2d-range]']) {
    await page.focus(sel); const from = await shown(page, sel);
    await page.keyboard.press('ArrowDown'); await settle(page, 400);
    d[sel] = {from, to: await shown(page, sel), focus: await page.evaluate(s => document.activeElement?.matches(s) ?? false, sel)};
  }
  const ok = Object.values(d).every(x => x.focus && x.from !== x.to) && !seen.pageErrors.length;
  record(`A2 view lists keep focus ${v.name}`, ok, d);
}

async function refusedEdit(page, v, seen) {
  const field = '#inspector form [name="Value"]';
  await page.click('[data-p2d-select="collector.right"]'); await page.waitForSelector(field);
  await page.focus(field); await page.keyboard.press('Control+A'); await page.keyboard.type('abc'); await page.keyboard.press('Enter');
  await settle(page, 800);
  const state = () => page.evaluate(sel => {
    const i = document.querySelector(sel), by = i.getAttribute('aria-describedby') ?? '', words = by.split(/\s+/).map(id => document.getElementById(id)).filter(Boolean);
    const label = i.closest('label');
    return {value: i.value, invalid: i.getAttribute('aria-invalid'), describedby: by, words: words.map(w => ({text: w.textContent, role: w.getAttribute('role')})),
      nextToField: !!label && label.nextElementSibling?.id === 'p2d-edit-refusal', refusals: document.querySelectorAll('#inspector [data-p2d-edit-refused]').length,
      statusLines: [...document.querySelectorAll('#inspector p[role="status"][data-p2d-status]')].map(p => p.textContent)};
  }, field);
  const d = {refused: await state(), focusRefused: await focusedName(page)};
  await page.keyboard.press('Control+A'); await page.keyboard.type('-40 mV'); await page.keyboard.press('Enter'); await settle(page, 1200);
  d.accepted = await state(); d.focusAccepted = await focusedName(page);
  const r = d.refused, a = d.accepted;
  const ok = r.value === 'abc' && r.invalid === 'true' && /p2d-edit-refusal/.test(r.describedby) &&
    r.words.some(w => /number and a unit/.test(w.text) && w.role === 'alert') && r.nextToField && r.refusals === 1 && !r.statusLines.length &&
    /^Value/.test(d.focusRefused) && a.value === '-40 mV' && a.invalid === null && !/p2d-edit-refusal/.test(a.describedby) && a.refusals === 0 &&
    /^Value/.test(d.focusAccepted) && !seen.pageErrors.length;
  record(`A1 refused edit ${v.name}`, ok, d);
}

async function check(browser, v) {
  const page = await browser.newPage({viewport: v.viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
  await openByKeys(page, EXAMPLE, v, seen);
  await refusedEdit(page, v, seen);
  await viewLists(page, v, seen);
  await page.close();
}

await mkdir(out, {recursive: true});
const browser = await chromium.launch(process.getuid?.() === 0 ? {args: ['--no-sandbox']} : {});
try {
  for (const v of VIEWPORTS) await check(browser, v);
} catch (e) {
  failed = true; report.error = String(e?.stack ?? e); console.log('FAIL error', e);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
