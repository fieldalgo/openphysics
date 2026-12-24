// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page for keyboard and screen-reader readers, in Chromium against a running Studio:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_access_browser.mjs http://127.0.0.1:8765 out-dir
// The porous electrode stepped in time (electrochemistry), at 1440 and 390 pixels:
//  A1 a refused edit by the keyboard: the collector potential's Value typed as "abc" and applied with Enter. The field
//     keeps "abc", has aria-invalid="true" and aria-describedby naming the refusal, which is role=alert just after the
//     field; focus stays on the field. Then "-40 mV" with Enter: accepted, the field is valid and the refusal gone.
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

async function openExample(page, pattern) {
  const value = await page.waitForFunction(p => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => new RegExp(p).test(o.textContent))?.value, pattern.source, {timeout: 30000}).then(h => h.jsonValue());
  await page.selectOption('[data-p2d-example]', value); await settle(page, 1200);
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
  await openExample(page, EXAMPLE);
  await refusedEdit(page, v, seen);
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
