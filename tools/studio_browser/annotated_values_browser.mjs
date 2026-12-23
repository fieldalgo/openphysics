// Real-browser check of the reader's other notations on every page that opens a document.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and a Python with simcase.
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   PYTHON=python node tools/studio_browser/annotated_values_browser.mjs http://127.0.0.1:8769 out-dir [name ...]
// tests/_support/annotated_values.py writes each example with its quantities as {"value", "accept"} and with its vectors as
// {"unit", "values"}. For each:
//  shown  the tree, every settings panel and every input read as for the example as shipped, and the page throws nothing new;
//  kept   after every form was applied unchanged, the document the page sends is still the one opened.
// For one document of 2D physics, 2D magnetics, plates and shells and the multiphysics view:
//  run    the annotated document runs, the page knows the run as the one of these inputs, and the saved session holds the
//         document as opened (2D pages); an edited value loses its reason and Undo brings it back (multiphysics view).
// It writes report.json to out-dir and exits non-zero if a check fails. All examples take about 15 minutes; names after
// out-dir choose some.
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {mkdir, readFile, readdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const [,, base, out, ...only] = process.argv;
if (!base || !out) { console.error('usage: annotated_values_browser.mjs URL OUT-DIR [name ...]'); process.exit(2); }
await mkdir(out, {recursive: true});
execFileSync(process.env.PYTHON || 'python', ['tests/_support/annotated_values.py', join(out, 'documents')], {stdio: 'inherit'});

const sorted = v => Array.isArray(v) ? v.map(sorted) : v && typeof v === 'object' ? Object.fromEntries(Object.keys(v).sort().map(k => [k, sorted(v[k])])) : v;
const same = (a, b) => JSON.stringify(sorted(a)) === JSON.stringify(sorted(b));
const report = {}; let failed = 0;
const record = (name, ok, detail) => { report[name] = {ok, ...detail}; if (!ok) { failed++; console.log(`FAIL ${name} ${JSON.stringify(detail).slice(0, 600)}`); } };
const browser = await chromium.launch();
const ITEMS = '#tree button, #tree [role="treeitem"], #tree li[tabindex]';

async function open(name, doc) {
  const page = await browser.newPage({viewport: {width: 1440, height: 1000}}), state = {page, errors: [], sent: null};
  page.on('pageerror', e => state.errors.push(String(e)));
  page.on('request', r => { if (r.method() === 'POST' && /\/(check|validate)$/.test(r.url())) { try { const body = r.postDataJSON(); state.sent = body.doc ?? body; } catch { /* not JSON */ } } });
  await page.goto(`${base}/workspace?lang=en`); await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
  await page.waitForFunction(() => /Session open failed|Opened /.test(document.body.innerText), null, {timeout: 30000});
  await page.waitForTimeout(1200);
  return state;
}
const choose = (page, k) => page.evaluate(([s, k]) => document.querySelectorAll(s)[k]?.click(), [ITEMS, k]);
const settings = page => page.evaluate(() => { const i = document.querySelector('#inspector');
  return i ? [i.innerText, ...[...i.querySelectorAll('input, select, textarea')].map(x => `${x.id || x.name}=${x.value}`)].join('\n') : ''; });
async function look(name, doc) {
  const {page, errors, ...rest} = await open(name, doc), state = {page, errors, ...rest};
  page.on('request', r => { if (r.method() === 'POST' && /\/(check|validate)$/.test(r.url())) { try { const body = r.postDataJSON(); state.sent = body.doc ?? body; } catch { /* not JSON */ } } });
  const seen = {tree: await page.innerText('#tree').catch(() => ''), place: await page.innerText('#breadcrumb').catch(() => '')}, count = Math.min(await page.locator(ITEMS).count(), 40);
  for (let k = 0; k < count; k++) { await choose(page, k); await page.waitForTimeout(50); seen[`item ${k}`] = await settings(page); }
  let forms = 0;
  for (let k = 0; k < count; k++) {
    await choose(page, k); await page.waitForTimeout(40);
    for (let f = 0, n = await page.locator('#inspector form').count(); f < n; f++) {
      const applied = await page.evaluate(f => { const b = document.querySelectorAll('#inspector form')[f]?.querySelector('button[type=submit], button:not([type])');
        if (!b || /add|new/i.test(b.innerText)) return false; b.click(); return true; }, f);
      if (applied) { forms++; await page.waitForTimeout(60); }
    }
  }
  await page.waitForTimeout(500); await page.close();
  return {seen, errors, sent: state.sent, forms};
}

for (const kind of ['accepted', 'tagged']) {
  const folder = join(out, 'documents', kind), names = (await readdir(folder)).filter(n => !n.startsWith('plain-') && (!only.length || only.some(o => n.includes(o))));
  let opened = 0, applied = 0;
  await Promise.all([0, 1, 2].map(async () => { while (names.length) {
    const name = names.shift(), doc = JSON.parse(await readFile(join(folder, name), 'utf8')), plain = JSON.parse(await readFile(join(folder, `plain-${name}`), 'utf8'));
    try {
      const want = await look(name, plain), got = await look(name, doc), changed = Object.keys({...want.seen, ...got.seen}).filter(k => want.seen[k] !== got.seen[k]);
      opened++; applied += got.forms;
      record(`${kind} ${name} shown`, !changed.length && got.errors.every(e => want.errors.includes(e)), {changed: changed.map(k => [k, want.seen[k], got.seen[k]]).slice(0, 2), errors: got.errors});
      record(`${kind} ${name} kept`, !got.forms || same(got.sent, doc), {forms: got.forms});
    } catch (e) { record(`${kind} ${name}`, false, {error: String(e).slice(0, 200)}); }
  } }));
  console.log(`${kind}: ${opened} documents, ${applied} forms applied unchanged`);
}

const RUNS = [['flow_lid_cavity', 'p2d'], ['eddy_current_busbar_pair', 'mag'], ['plate_mindlin_square', 'shell']];
for (const [name, key] of RUNS) if (!only.length || only.some(o => name.includes(o))) {
  const doc = JSON.parse(await readFile(join(out, 'documents', 'accepted', `${name}.json`), 'utf8')), {page, errors} = await open(`${name}.json`, doc);
  await page.waitForSelector(`[data-${key}-run]:not([disabled])`); await page.click(`[data-${key}-run]`);
  await page.waitForSelector(`[data-${key}-run]:not([disabled])`, {timeout: 120000}); await page.waitForTimeout(800);
  const stale = await page.locator(`[data-${key}-stale]:not([data-${key}-stale="false"])`).count(), waiting = page.waitForEvent('download');
  await page.click(`[data-${key}-save]`);
  const saved = JSON.parse(await readFile(await (await waiting).path(), 'utf8'));
  record(`run ${name}`, stale === 0 && saved.runs?.length === 1 && same(saved.document, doc) && same(saved.runs[0].document, doc) && !errors.length, {stale, runs: saved.runs?.length, errors});
  await page.close();
}
if (!only.length || only.includes('thermal_slab')) {
  const doc = JSON.parse(await readFile(join(out, 'documents', 'accepted', 'layered_wall.json'), 'utf8')), state = await open('layered_wall.json', doc), {page} = state;
  await page.evaluate(() => [...document.querySelectorAll('#tree [data-mp-node]')].find(b => b.dataset.mpNode.startsWith('material:')).click());
  const field = page.locator('#inspector [data-mp-quantity*="thermal_conductivity"]').first();
  const path = JSON.parse(await field.getAttribute('data-mp-quantity')), at = d => path.reduce((o, k) => o[k], d);
  await field.fill('7'); await field.press('Tab'); await page.waitForTimeout(1200); const edited = at(state.sent);
  await page.click('#undo-edit'); await page.waitForTimeout(1200);
  record('edit layered_wall', edited === '7 W/(m K)' && same(state.sent, doc) && !state.errors.length, {edited, errors: state.errors});
  await page.close();
}
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
console.log(`${Object.keys(report).length} checks, ${failed} failed`);
process.exit(failed ? 1 : 0);
