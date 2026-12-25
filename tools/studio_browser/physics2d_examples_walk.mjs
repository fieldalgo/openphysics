// Every shipped example of Studio's 2D physics page, by hand, in one tab as a new user would: open it, Run (answering
// a cost question with Run), look at every field, move the slider when there is one, save the session and open it
// again. A table of what happened: the time of the run, the triangles, the status line, the fields drawn, the notes
// and warnings shown, and any console or page error.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository dependency).
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_examples_walk.mjs http://127.0.0.1:8765 out-dir [--only <part of a title>]
// It writes report.json, walk.md (the table) and one screenshot per example to out-dir, and exits non-zero when an
// example fails to run, a field draws nothing, the reopened session does not match, or the page logs an error.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-examples-walk';
const onlyAt = process.argv.indexOf('--only');
const only = onlyAt > 0 ? String(process.argv[onlyAt + 1] ?? '') : null;   // a part of the title, read as text (no pattern)
const RUN_TIMEOUT_MS = 15 * 60 * 1000;
await mkdir(out, {recursive: true});
const settle = (page, ms = 300) => page.waitForTimeout(ms);
const painted = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const text = (page, sel) => page.$eval(sel, e => e.textContent.trim()).catch(() => null);
const texts = (page, sel) => page.$$eval(sel, es => es.filter(e => !e.hidden).map(e => e.textContent.trim()).filter(Boolean));

const browser = await chromium.launch({args: ['--no-sandbox']});
const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
const seen = {console: [], pageErrors: []};
page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
page.on('pageerror', e => seen.pageErrors.push(String(e)));
// each example replaces the one before, which holds a run: the page asks first, and the walk opens it
seen.dialogs = 0; page.on('dialog', d => { seen.dialogs++; d.accept(); });
await page.goto(base + '/workspace');
await page.waitForSelector('[data-template="physics2d"]');
await page.click('[data-template="physics2d"]');
await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
const options = await page.waitForFunction(() => {
  const os = [...document.querySelectorAll('[data-p2d-example] option')].filter(o => o.value !== '');
  return os.length ? os.map(o => [o.value, o.textContent]) : null;
}, null, {timeout: 60000}).then(h => h.jsonValue());

const rows = [];
let failed = false;
for (const [value, title] of options) {
  if (only !== null && !title.includes(only)) continue;
  const errorsBefore = seen.console.length + seen.pageErrors.length;
  const row = {title, ok: true, problems: []};
  const problem = p => { row.problems.push(p); row.ok = false; };
  await page.selectOption('[data-p2d-example]', value);
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
  await settle(page, 800);
  // the page shows the example chosen (not the one before it, which a dismissed question would keep)
  const detail = await page.textContent('#view-detail').catch(() => '');
  if (!detail.includes(title)) problem(`the page shows "${detail}", not this example`);
  row.kind = await text(page, '#view-detail h2, #view-detail h3');
  row.check = await texts(page, '[data-p2d-estimate], [data-p2d-check] p, .p2d-check-lines p');
  row.refusalBefore = await text(page, '[data-p2d-refusal]');
  const start = Date.now();
  await page.click('[data-p2d-run]');
  await settle(page, 400);
  if (await page.$('[data-p2d-confirm]')) {
    row.asked = await text(page, '[data-p2d-confirm] p');
    await page.click('[data-p2d-confirm-run]');
  }
  const progressSeen = [];
  try {
    for (;;) {
      if (!(await page.$('[data-p2d-running]'))) break;
      const p = await text(page, '[data-p2d-progress]');
      if (p && progressSeen.at(-1) !== p) progressSeen.push(p);
      if (Date.now() - start > RUN_TIMEOUT_MS) { problem('the run did not finish in 15 minutes'); await page.click('[data-p2d-cancel]'); break; }
      await settle(page, 500);
    }
  } catch (e) { problem(`while running: ${e.message}`); }
  row.seconds = (Date.now() - start) / 1000;
  row.progress = progressSeen.length ? `${progressSeen.length} updates, last "${progressSeen.at(-1)}"` : '';
  row.status = await text(page, '[data-p2d-status]');
  row.refusal = await text(page, '[data-p2d-refusal]');
  const values = await page.$$eval('[data-p2d-values] tr', trs => trs.map(tr => [...tr.children].map(c => c.textContent.trim())));
  const meshRow = values.find(([k, v]) => /triangles/.test(v ?? '') || /triangles/i.test(k ?? ''));
  row.triangles = meshRow ? (meshRow[1].match(/([\d,]+) triangles/) ?? [, meshRow[1]])[1] : null;
  if (!(await page.$('[data-p2d-canvas]'))) { problem(`no result drawn (status: ${row.status ?? '—'}; refusal: ${row.refusal ?? '—'})`); }
  else {
    row.fields = [];
    const fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => [o.value, o.textContent]));
    for (const [name, label] of fields) {
      await page.selectOption('[data-p2d-field]', name); await settle(page, 300);
      const n = await painted(page);
      const notes = await texts(page, '[data-p2d-flat], [data-p2d-range-note], [data-p2d-log-note], [data-p2d-mask-note], [data-p2d-isoline], #view-detail .note:not(#p2d-view-help)');
      row.fields.push({name, label, painted: n, notes: [...new Set(notes)].slice(0, 6)});
      if (!n) problem(`field ${label} draws nothing`);
    }
    if (fields.length) await page.selectOption('[data-p2d-field]', fields[0][0]);
    const slider = await page.$('[data-p2d-time]');
    if (slider) {
      const [min, max] = await slider.evaluate(i => [i.min, i.max]);
      for (const v of [min, max]) { await slider.evaluate((i, x) => { i.value = x; i.dispatchEvent(new Event('input', {bubbles: true})); }, v); await settle(page, 300); }
      row.slider = `${Number(max) - Number(min) + 1} instants; at the last: ${await text(page, '[data-p2d-time-label]')}`;
    }
    row.warnings = await texts(page, '[data-p2d-warnings] li');
    row.balance = await text(page, '[data-p2d-balance]');
    row.histories = await texts(page, '[data-p2d-history-title]');
    await page.screenshot({path: join(out, `example-${value}.png`), fullPage: true});
    try {
      const [download] = await Promise.all([page.waitForEvent('download', {timeout: 20000}), page.click('[data-p2d-save]')]);
      const file = join(out, `session-${value}.json`);
      await download.saveAs(file);
      const saved = JSON.parse(await readFile(file, 'utf8'));
      row.sessionBytes = JSON.stringify(saved).length;
      await page.setInputFiles('[data-p2d-session]', file); await settle(page, 1000);
      row.reopened = await text(page, '[data-p2d-stale]');
      if (!/matches the model/.test(row.reopened ?? '')) problem(`the reopened session reads "${row.reopened}"`);
    } catch (e) { problem(`save and open: ${e.message}`); }
  }
  const newErrors = [...seen.console, ...seen.pageErrors].slice(errorsBefore);
  if (newErrors.length) problem(`console or page errors: ${newErrors.join(' | ').slice(0, 300)}`);
  row.horizontalScroll = !(await page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1));
  if (!row.ok) failed = true;
  rows.push(row);
  console.log(`${row.ok ? 'PASS' : 'FAIL'} ${title} (${row.seconds.toFixed(1)} s, ${row.triangles ?? '?'} triangles)${row.problems.length ? ': ' + row.problems.join('; ') : ''}`);
}
await browser.close();
const esc = s => String(s ?? '').replace(/\\/g, '\\\\').replace(/\|/g, '\\|').replace(/\n/g, ' ');   // a backslash first, then the cell's bar
const table = ['| Example | Run (s) | Triangles | Asked | Status | Fields drawn | Slider | Warnings | Problems |', '|---|---|---|---|---|---|---|---|---|',
  ...rows.map(r => `| ${esc(r.title)} | ${r.seconds.toFixed(1)} | ${esc(r.triangles)} | ${esc(r.asked ? 'yes' : '')} | ${esc(r.status)} | ` +
    `${(r.fields ?? []).filter(f => f.painted).length}/${(r.fields ?? []).length} | ${esc(r.slider)} | ${esc((r.warnings ?? []).join('; '))} | ${esc(r.problems.join('; '))} |`)].join('\n');
await writeFile(join(out, 'walk.md'), table + '\n');
await writeFile(join(out, 'report.json'), JSON.stringify({base, rows, console: seen.console, pageErrors: seen.pageErrors}, null, 1));
console.log(table);
process.exit(failed ? 1 : 0);
