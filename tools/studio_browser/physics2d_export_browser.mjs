// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page, the field export, in Chromium against a running Studio:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_export_browser.mjs http://127.0.0.1:8765 out-dir
// At 1440 and 390 pixels wide:
//  X1 a steady run (planar Couette flow): Export VTU saves a .vtu (a VTK UnstructuredGrid), Export CSV the nodes table
//     (its first header "node") and the triangles table;
//  X2 a run in time (the drained layer): this instant's VTU names its instant; all instants are one ZIP (a .pvd in
//     it); the values per instant are a CSV whose first header is the time;
//  X3 a bias sweep (the pn diode): the shown point's VTU and all points' ZIP;
//  X4 each graph's "CSV of this graph" saves its rows (headers "name [unit]");
//  X5 Save session, then Open session in a new tab: the export is disabled with the sentence that a session file holds
//     no arrays; Run again: the export is back and the status says the result is the same as the opened run's;
//  and no console error or CSP violation.
// It writes report.json and the saved files to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
const require = createRequire(import.meta.url);
const {chromium} = require('playwright');

const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-export-browser';
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const report = {base, checks: []};
let failed = false;
const record = (name, ok, detail) => { report.checks.push({name, ok, ...detail}); if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);

async function openExample(page, start) {
  const value = await page.waitForFunction(s => [...document.querySelectorAll('[data-p2d-example] option')]
    .find(o => o.textContent.startsWith(s))?.value, start, {timeout: 30000}).then(h => h.jsonValue());
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]'); await settle(page, 1000);
}
async function run(page) {
  await page.click('[data-p2d-run]');
  if (await page.waitForSelector('[data-p2d-confirm-run]', {timeout: 1500}).catch(() => null)) await page.click('[data-p2d-confirm-run]');
  await page.waitForFunction(() => /matches the model/.test(document.querySelector('[data-p2d-stale]')?.textContent || '') &&
    !document.querySelector('[data-p2d-running]'), null, {timeout: 300000});
  await settle(page, 400);
}
// click a control that saves a file: {name, bytes} of what was saved
async function saved(page, selector, folder) {
  const [download] = await Promise.all([page.waitForEvent('download', {timeout: 60000}), page.click(selector)]);
  const name = download.suggestedFilename(), file = join(folder, name);
  await download.saveAs(file);
  return {name, bytes: await readFile(file)};
}
const text = b => b.toString('utf8');
const isZip = b => b.length > 4 && b[0] === 0x50 && b[1] === 0x4b;

async function check(browser, v) {
  const folder = join(out, v.name); await mkdir(folder, {recursive: true});
  const ctx = await browser.newContext({viewport: v.viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective)); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});

  // X1 steady
  await openExample(page, 'Planar Couette'); await run(page);
  const x1 = {};
  x1.vtu = await saved(page, '[data-p2d-export-vtu]', folder);
  await page.selectOption('[data-p2d-export-table]', 'nodes');
  x1.nodes = await saved(page, '[data-p2d-export-csv]', folder);
  await page.selectOption('[data-p2d-export-table]', 'triangles');
  x1.triangles = await saved(page, '[data-p2d-export-csv]', folder);
  x1.note = await page.textContent('[data-p2d-export-note]');
  x1.scope = await page.$('[data-p2d-export-scope]').then(Boolean);
  record(`X1 steady export ${v.name}`, /\.vtu$/.test(x1.vtu.name) && /<VTKFile[^>]*UnstructuredGrid/.test(text(x1.vtu.bytes)) &&
    /^node,/.test(text(x1.nodes.bytes)) && /^triangle,/.test(text(x1.triangles.bytes)) && !x1.scope &&
    x1.note === `Saved ${x1.triangles.name}`, {vtu: x1.vtu.name, nodes: x1.nodes.name, triangles: x1.triangles.name, note: x1.note, scope: x1.scope});

  // X4 the graph's CSV (the Couette run has no history; the drained layer's below)
  // X2 in time
  await openExample(page, 'Drained layer'); await run(page);
  const x2 = {};
  await page.focus('[data-p2d-time]'); await page.keyboard.press('Home'); await settle(page);
  await page.selectOption('[data-p2d-export-scope]', 'instant');
  x2.one = await saved(page, '[data-p2d-export-vtu]', folder);
  await page.selectOption('[data-p2d-export-scope]', 'all');
  x2.all = await saved(page, '[data-p2d-export-vtu]', folder);
  await page.selectOption('[data-p2d-export-table]', 'domain');
  x2.domain = await saved(page, '[data-p2d-export-csv]', folder);
  const firstLine = text(x2.domain.bytes).split('\n')[0];
  x2.allIsZip = isZip(x2.all.bytes); x2.pvd = text(x2.all.bytes).includes('fields.pvd');
  record(`X2 run in time ${v.name}`, /\.vtu$/.test(x2.one.name) && x2.one.name !== x2.all.name && x2.allIsZip && x2.pvd &&
    /\.zip$/.test(x2.all.name) && /^time \[s\]/.test(firstLine), {one: x2.one.name, all: x2.all.name, domain: x2.domain.name, firstLine});
  const graph = await saved(page, '[data-p2d-graph-csv]', folder);
  const head = text(graph.bytes).split('\n')[0];
  record(`X4 graph CSV ${v.name}`, /\.csv$/.test(graph.name) && /^t \[s\],/.test(head) && text(graph.bytes).split('\n').length > 50,
    {name: graph.name, head});

  // X5 a session saved, then opened in a new tab (a page that ran nothing): no export until Run; Run says it is the
  // same result. (Reopened in the tab that ran it, the run's arrays are still the server's: it exports.)
  const session = await saved(page, '[data-p2d-save]', folder);
  const fresh = await ctx.newPage();
  fresh.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  fresh.on('pageerror', e => seen.pageErrors.push(String(e)));
  await fresh.goto(base + '/workspace'); await fresh.waitForSelector('[data-template="physics2d"]');
  await fresh.click('[data-template="physics2d"]'); await fresh.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
  await fresh.setInputFiles('[data-p2d-session]', join(folder, session.name)); await settle(fresh, 800);
  const x5 = {};
  x5.disabled = await fresh.$eval('[data-p2d-export-vtu]', b => b.disabled);
  x5.note = await fresh.textContent('[data-p2d-export-note]');
  await run(fresh);
  x5.after = await fresh.$eval('[data-p2d-export-vtu]', b => b.disabled);
  x5.status = await fresh.textContent('[data-p2d-status]').catch(() => null);
  record(`X5 reopened session ${v.name}`, x5.disabled === true && /a session file does not hold/.test(x5.note ?? '') && x5.after === false &&
    /Same result as the opened run/.test(x5.status ?? ''), x5);
  await fresh.close();

  // X3 a sweep
  await openExample(page, 'Abrupt silicon pn diode'); await run(page);
  const x3 = {};
  await page.selectOption('[data-p2d-export-scope]', 'instant');
  x3.one = await saved(page, '[data-p2d-export-vtu]', folder);
  await page.selectOption('[data-p2d-export-scope]', 'all');
  x3.all = await saved(page, '[data-p2d-export-vtu]', folder);
  record(`X3 bias sweep ${v.name}`, /\.vtu$/.test(x3.one.name) && isZip(x3.all.bytes) && /\.zip$/.test(x3.all.name),
    {one: x3.one.name, all: x3.all.name});

  const csp = await page.evaluate(() => window.__csp);
  record(`X0 no errors ${v.name}`, !seen.console.length && !seen.pageErrors.length && !csp.length, {...seen, csp});
  await ctx.close();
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
