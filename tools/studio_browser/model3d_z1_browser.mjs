// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Z1 across two tabs, in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_z1_browser.mjs http://127.0.0.1:8765 out-dir
// The server keeps the newest 10 done runs (Z1); each tab keeps up to 10 run records. Two tabs of one
// server that run 6 times each make 12 runs, so the server no longer holds tab A's first two.
// Pre-registered checks (fixed before implementation, accepted by the coordinator):
//  Z1-tabs-a  tab A and tab B (card 2) run 6 times each, A first: after B's runs, A's Runs 1 and 2 are no
//             longer on the server. Every record of both tabs is shown in turn and every action it shows is
//             used (Probe, Section z = 0.5 and Apply, Surface (CSV), Cut (CSV)): no action request answers 404
//             (a record the server no longer holds offers Recompute instead of those actions), and A's Runs 1
//             and 2 offer Recompute with "Run N is no longer on the server (the server keeps the newest 10
//             runs); recompute it to cut, probe or export." in Messages and on the record: 1/1.
//  Z1-tabs-b  Recompute on A's Run 1 makes it live again: its actions answer 200 and Recompute is gone: 1/1.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-z1-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const GONE = n => `Run ${n} is no longer on the server (the server keeps the newest 10 runs); recompute it to cut, probe or export.`;

// every answer of a per-run route, in order: [tab, what, run id, status]
const answers = [];
const ACTION = /\/api\/model3d\/runs\/(h3d-[0-9a-f]+)\/(probe|cut|export\/surface\.csv|export\/cut\.csv)/;
async function open(ctx, tab) {
  const page = await ctx.newPage();
  const seen = {pageErrors: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', r => { const m = ACTION.exec(r.url()); if (m) answers.push([tab, m[2], m[1], r.status()]); });
  await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker; });
  await page.goto(base + '/workspace');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 60000});
async function setInput(page, selector, value) {
  await page.fill(selector, value); await page.press(selector, 'Enter');
  await page.waitForTimeout(150); await checked(page);
}
async function sixRuns(page, first) {
  await page.click('[data-model3d-card="via-slab-3d"]'); await checked(page);
  for (let n = 1; n <= 6; n++) {
    await page.click('#tree [data-m3-node="heat:fixed:z1"]');
    await setInput(page, '[data-m3-heat="fixed"][data-m3-key="z1"]', String(first + n));
    await page.click('#m3-run');
    try { await completed(page, n); }
    catch (e) { throw new Error(`Run ${n} did not complete: ${await page.evaluate(() => document.getElementById('mp-messages')?.textContent)}`); }
    await page.waitForTimeout(300);
  }
}
// show record n and use every action it shows; what the record and Messages said
async function useRecord(page, tab, n) {
  await page.click(`#tree [data-m3-node="run:${n}"]`); await page.waitForTimeout(400);
  const before = answers.length;
  const state = () => page.evaluate(n => ({
    recompute: !!document.querySelector('[data-m3-run-act="recompute"]'),
    probe: !document.querySelector('[data-m3-probe] fieldset')?.disabled,
    surfaceCsv: document.querySelector('.m3-exports a[href*="/export/surface.csv"]')?.getAttribute('href') ?? null,
    why: document.getElementById('m3-recompute-why')?.textContent ?? null,
    messages: document.getElementById('mp-messages')?.textContent ?? '',
    n}), n);
  const shown = await state();
  const used = [];
  if (shown.probe) {
    for (const [k, v] of [['x', '0.5'], ['y', '0.5'], ['z', '0.5']]) await page.fill(`[data-m3-probe] input[name="${k}"]`, v);
    await page.click('[data-m3-probe] button[type="submit"]'); await page.waitForTimeout(400); used.push('probe');
  }
  if (!(await state()).recompute) {
    await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '0.5'); await page.click('#m3-section-go');
    await page.waitForTimeout(600); used.push('cut');
  }
  for (const sel of ['.m3-exports a[href*="/export/surface.csv"]', '.m3-exports a[href*="/export/cut.csv"]', '#m3-section-csv']) {
    const href = await page.getAttribute(sel, 'href').catch(() => null);
    if (href) { await page.evaluate(h => fetch(h).then(r => r.status), href); used.push(sel.includes('surface') ? 'surface.csv' : 'cut.csv'); }
  }
  await page.waitForTimeout(200);
  const after = await state();
  return {tab, n, shown, after, used, answers: answers.slice(before)};
}

const browser = await chromium.launch();
try {
  const ctx = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const A = await open(ctx, 'A'), B = await open(ctx, 'B');
  await sixRuns(A.page, 320);
  await sixRuns(B.page, 330);
  await A.page.bringToFront();
  const rows = [];
  for (const [tab, page] of [['A', A.page], ['B', B.page]]) for (let n = 1; n <= 6; n++) rows.push(await useRecord(page, tab, n));
  for (const r of rows) console.log(`${r.tab} Run ${r.n}: recompute ${r.shown.recompute}→${r.after.recompute}, used [${r.used}], answers ${r.answers.map(a => `${a[1]} ${a[3]}`).join(', ') || 'none'}`);
  await A.page.screenshot({path: join(out, 'tab-a-run-1.png')});
  const four04 = answers.filter(a => a[3] === 404);
  const gone = rows.filter(r => r.tab === 'A' && r.n <= 2);
  const words = gone.every(r => r.after.recompute && r.after.why === GONE(r.n) && r.after.messages.includes(GONE(r.n)));
  record('Z1-tabs-a', four04.length === 0 && words && !A.seen.pageErrors.length && !B.seen.pageErrors.length,
    {actions404: four04, gone: gone.map(r => ({n: r.n, after: r.after})), rows: rows.map(r => ({tab: r.tab, n: r.n, used: r.used, answers: r.answers}))});
  // Z1-tabs-b: Recompute A's Run 1, then use its actions again
  await A.page.click('#tree [data-m3-node="run:1"]'); await A.page.waitForTimeout(300);
  const canRecompute = await A.page.$('[data-m3-run-act="recompute"]');
  let again = null;
  if (canRecompute) {
    await canRecompute.click(); await completed(A.page, 1).catch(() => {});
    await A.page.waitForFunction(() => !document.querySelector('[data-m3-run-act="recompute"]'), null, {timeout: 60000}).catch(() => {});
    again = await useRecord(A.page, 'A', 1);
  }
  record('Z1-tabs-b', !!again && !again.after.recompute && again.used.length >= 3 && again.answers.length > 0 && again.answers.every(a => a[3] === 200),
    {again});
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
  await browser.close();
}
process.exit(failed ? 1 : 0);
