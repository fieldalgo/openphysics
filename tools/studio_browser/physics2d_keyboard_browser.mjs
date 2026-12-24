// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page with the keyboard only, in Chromium against a running Studio:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_keyboard_browser.mjs http://127.0.0.1:8765 out-dir
// The start-up of channel flow (in time, with velocity arrows) opened and run with Enter on Run, at 1440 and 390 pixels:
//  K1 focus stays on its control through every redraw: Run while the run starts (Cancel) and once it ends (Run), Colour
//     by, Colour range, History, Arrows (each changed by the keyboard), and Apply of a properties form.
//  K2 the map with the keyboard: focused, it draws a cross at its middle (gone on blur); Enter there reads a value with
//     "A click: reads a value" (the probe line names the shown field, no streamline is drawn), and places a streamline seed
//     with the seed choice.
//  K3 every plot has its values as a table: one closed "Table of the values" under each history, opened with Enter
//     on its summary, a header row and one row per instant.
//  K4 the page's notes (the probe line, the colour range note, the view help, the history titles) have a text contrast
//     of at least 4.5:1 against their background.
//  K5 the slider is announced once per step: its own aria-valuetext (the instant's words) changes with the arrow keys,
//     and the visible words beside it are not a second live region.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
const require = createRequire(import.meta.url);
const {chromium} = require('playwright');

const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-keyboard-browser';
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const report = {base, checks: []};
let failed = false;
const record = (name, ok, detail) => { report.checks.push({name, ok, ...detail}); if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);
// the focused control, named by its data-* attributes (and a form's submit button by its form)
const focused = page => page.evaluate(() => {
  const e = document.activeElement;
  if (!e || e === document.body) return 'body';
  const data = [...e.attributes].filter(a => a.name.startsWith('data-')).map(a => a.name).join(' ');
  if (data) return `${e.tagName.toLowerCase()} ${data}`;
  const form = e.closest('form');
  return `${e.tagName.toLowerCase()} in ${form ? [...form.attributes].map(a => a.name).filter(n => n.startsWith('data-')).join(' ') : 'no form'}`;
});

async function check(browser, v) {
  const page = await browser.newPage({viewport: v.viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
  const value = await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => /^Start-up of channel flow/.test(o.textContent))?.value, null, {timeout: 30000}).then(h => h.jsonValue());
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]'); await settle(page, 1200);
  const d = {};
  await page.focus('[data-p2d-run]'); await page.keyboard.press('Enter');
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])', {timeout: 30000});
  await settle(page, 200);
  d.whileRunning = await focused(page);
  await page.waitForFunction(() => /matches the model/.test(document.querySelector('[data-p2d-stale]')?.textContent || ''), null, {timeout: 300000});
  await settle(page, 500);
  d.afterRun = await focused(page);
  d.changes = {};
  for (const [sel, key] of [['[data-p2d-field]', 'ArrowDown'], ['[data-p2d-range]', 'ArrowDown'], ['[data-p2d-history-range]', 'ArrowDown'], ['[data-p2d-arrows]', 'Space']]) {
    await page.focus(sel); await page.keyboard.press(key); await settle(page);
    d.changes[sel] = await focused(page);
  }
  // a properties form: the tree's Element size row, Tab to its form, Apply with Enter
  await page.focus('[data-p2d-select][aria-selected="true"]'); await page.keyboard.press('End'); await page.keyboard.press('Enter'); await settle(page);
  const apply = await page.$('#inspector form button[type="submit"]');
  await apply.focus(); await page.keyboard.press('Enter'); await settle(page, 600);
  d.afterApply = await focused(page);
  const ok = d.whileRunning === 'button data-p2d-cancel' && d.afterRun === 'button data-p2d-run' &&
    d.changes['[data-p2d-field]'] === 'select data-p2d-field' && d.changes['[data-p2d-range]'] === 'select data-p2d-range' &&
    d.changes['[data-p2d-history-range]'] === 'select data-p2d-history-range' && d.changes['[data-p2d-arrows]'] === 'input data-p2d-arrows' &&
    /^button in data-/.test(d.afterApply) && !seen.pageErrors.length;
  record(`K1 focus kept ${v.name}`, ok, {...d, ...seen});
  // K2: probe mode is the default choice
  const k = {};
  await page.focus('[data-p2d-canvas]'); await settle(page);
  k.centre = await page.getAttribute('[data-p2d-canvas]', 'data-p2d-centre');
  await page.keyboard.press('Enter'); await settle(page, 500);
  k.probe = await page.textContent('[data-p2d-probe]');
  k.clearAfterProbe = await page.$eval('[data-p2d-clear]', b => b.disabled);
  await page.check('[data-p2d-click][value="seed"]'); await page.focus('[data-p2d-canvas]'); await page.keyboard.press('Enter'); await settle(page, 500);
  k.seeded = await page.textContent('[data-p2d-probe]');
  k.clearAfterSeed = await page.$eval('[data-p2d-clear]', b => b.disabled);
  await page.focus('[data-p2d-field]'); await settle(page);
  k.centreAfterBlur = await page.getAttribute('[data-p2d-canvas]', 'data-p2d-centre');
  const ok2 = k.centre === 'shown' && /^u_x = [-\d.e]+ m\/s; u = \(/.test(k.probe ?? '') && k.clearAfterProbe === true &&
    /streamline/i.test(k.seeded ?? '') && k.clearAfterSeed === false && k.centreAfterBlur === '' && !seen.pageErrors.length;
  record(`K2 map by keyboard ${v.name}`, ok2, k);
  const tb = {};
  await page.selectOption('[data-p2d-history-range]', 'all'); await settle(page);   // K1 left it from the shown instant
  tb.histories = await page.$$eval('svg.p2d-history', s => s.length);
  tb.tables = await page.$$eval('details[data-p2d-plot-table]', s => s.map(d => d.open));
  await page.focus('details[data-p2d-plot-table] summary'); await page.keyboard.press('Enter'); await settle(page);
  tb.opened = await page.$eval('details[data-p2d-plot-table]', d => ({open: d.open, rows: d.querySelectorAll('tbody tr').length,
    head: [...d.querySelectorAll('thead th')].map(th => th.textContent)}));
  tb.instants = await page.$eval('[data-p2d-time]', i => Number(i.max) + 1);
  const ok3 = tb.histories === 3 && tb.tables.length === 3 && tb.tables.every(o => !o) && tb.opened.open &&
    tb.opened.rows >= tb.instants && /^t \(s\)$/.test(tb.opened.head[0] ?? '') && !seen.pageErrors.length;
  record(`K3 plot tables ${v.name}`, ok3, tb);
  const ratios = await page.evaluate(() => {
    const lum = c => { const m = c.match(/[\d.]+/g).map(Number), f = x => { x /= 255; return x <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4; };
      return 0.2126 * f(m[0]) + 0.7152 * f(m[1]) + 0.0722 * f(m[2]); };
    const bg = e => { for (; e; e = e.parentElement) { const c = getComputedStyle(e).backgroundColor; if (!/rgba\(0, 0, 0, 0\)|transparent/.test(c)) return c; } return 'rgb(255, 255, 255)'; };
    return [...document.querySelectorAll('#canvas .note, #inspector .note')].filter(e => e.textContent.trim() && e.getClientRects().length)
      .map(e => { const a = lum(getComputedStyle(e).color), b = lum(bg(e)); return +((Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05)).toFixed(2); });
  });
  const sl = {};
  await page.focus('[data-p2d-time]'); await page.keyboard.press('ArrowLeft'); await settle(page, 400);
  sl.focused = await focused(page);
  sl.valuetext = await page.getAttribute('[data-p2d-time]', 'aria-valuetext');
  sl.label = await page.textContent('[data-p2d-time-label]');
  sl.live = await page.$$eval('[data-p2d-time-label]', s => s.map(x => x.getAttribute('aria-live')).filter(Boolean));
  record(`K5 slider once ${v.name}`, sl.focused === 'input data-p2d-time' && sl.valuetext === sl.label && /instant 99 of 100/.test(sl.valuetext ?? '') && !sl.live.length, sl);
  record(`K4 note contrast ${v.name}`, ratios.length > 3 && ratios.every(r => r >= 4.5), {lowest: Math.min(...ratios), notes: ratios.length});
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
