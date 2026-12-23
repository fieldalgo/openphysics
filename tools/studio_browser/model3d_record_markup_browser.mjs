// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// No field of a 3D run record opened from a file becomes markup in the page.
//   node tools/studio_browser/model3d_record_markup_browser.mjs http://127.0.0.1:8765 out-dir
// The reader refuses a run record whose mesh counts are not finite non-negative integers
// (tests/simcase/studio_model3d_record_counts.cjs). These checks bypass the reader, so they test
// the view's own escaping: the page's workspace-model3d-session.mjs is served with isRecord answering
// true, and the session is written as the page writes it (writeModel3dSession on the
// model3d-run-record.json fixture) and then edited.
//  S3b three strings of markup (an <img> to /api/quantities, a <style>, a <meta> refresh), each in
//      mesh.nodes and then in mesh.tetrahedra: with Run 1 shown, no such element exists, the page has not
//      navigated, and the run page's Mesh line reads the count as a number ("NaN nodes" / "NaN tetrahedra": Number of
//      the string, escaped): 6/6.
//  S3c every leaf field of the record (arrays of more than 8 items and their parents' long strings as one
//      field each) set to a marked string <i data-injected="PATH"></i>, ten runs per session: with each run
//      shown, and Compare of each run against the next, 0 elements [data-injected] are created.
//  S3d the run record of every other kind in studio_session_fixtures, with a marked string for its two mesh counts: with the
//      run shown, 0 elements [data-injected], and the Mesh line reads NaN.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-record-markup-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const STATIC = join(ROOT, 'packages/simcase/src/simcase/studio/static');
await mkdir(out, {recursive: true});
const CARD = JSON.parse(await readFile(join(STATIC, 'model3d-layer-stack-3d.json'), 'utf8'));
const RECORD = JSON.parse(await readFile(join(ROOT, 'tests/simcase/studio_session_fixtures/model3d-run-record.json'), 'utf8'));
const {writeModel3dSession} = await import(pathToFileURL(join(STATIC, 'workspace-model3d-session.mjs')).href);
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

// a session as the page writes it, with its runs then edited as a hand-made file would be
const sessionOf = runs => { const doc = JSON.parse(writeModel3dSession(CARD, null, runs.map(() => structuredClone(RECORD))));
  doc.runs = runs; return JSON.stringify(doc); };
const setPath = (obj, path, value) => { const parts = path.match(/[^.[\]]+/g); let o = obj;
  for (const p of parts.slice(0, -1)) o = o[p]; o[parts.at(-1)] = value; };
function leaves(v, p, outList) {
  if (Array.isArray(v)) { if (v.length > 8) outList.push(p); else v.forEach((x, i) => leaves(x, `${p}[${i}]`, outList)); }
  else if (v && typeof v === 'object') for (const [k, x] of Object.entries(v)) leaves(x, p ? `${p}.${k}` : k, outList);
  else outList.push(p);
  return outList;
}

async function open(browser) {
  const ctx = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  // the reader bypassed: the view's escaping is what is checked here
  await ctx.route('**/workspace-model3d-session.mjs', async route => {
    const res = await route.fetch(); const text = await res.text();
    const reader = /function isRecord\([^)]*\)\{/;
    if (!reader.test(text)) throw new Error('isRecord not found in workspace-model3d-session.mjs');
    await route.fulfill({response: res, body: text.replace(reader, found => found + 'return true;')});
  });
  const page = await ctx.newPage();
  const seen = {pageErrors: [], requests: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e).slice(0, 200)));
  page.on('request', r => seen.requests.push(r.url()));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
  await page.click('[data-model3d-card="layer-stack-3d"]');
  await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000});
  return {page, seen, ctx};
}
const openSession = async (page, text) => {
  await page.setInputFiles('#session-file', {name: 'injected.json', mimeType: 'application/json', buffer: Buffer.from(text)});
  await page.waitForSelector('#tree [data-m3-node="run:1"]', {timeout: 30000});
  await page.waitForTimeout(300);
};
const showRun = async (page, k) => { await page.click(`#tree [data-m3-node="run:${k}"]`); await page.waitForTimeout(250); };

const browser = await chromium.launch();
try {
  {
    const STRINGS = {img: '<img src="/api/quantities?from-injected-markup=1">', style: '<style>#tree{outline:7px solid rgb(1,2,3)}</style>',
      meta: '<meta http-equiv="refresh" content="0;url=/geometry-lab">'};
    const rows = [];
    for (const field of ['nodes', 'tetrahedra']) for (const [kind, value] of Object.entries(STRINGS)) {
      const {page, seen, ctx} = await open(browser);
      const run = structuredClone(RECORD); run.mesh[field] = value;
      await openSession(page, sessionOf([run])); await showRun(page, 1); await page.waitForTimeout(1200);
      const state = await page.evaluate(() => ({img: document.querySelectorAll('img[src*="from-injected-markup"]').length,
        style: [...document.querySelectorAll('style')].filter(s => s.textContent.includes('rgb(1,2,3)')).length,
        meta: document.querySelectorAll('meta[http-equiv="refresh"]').length, url: location.pathname,
        text: document.getElementById('inspector')?.textContent ?? ''}));
      const requested = seen.requests.some(u => u.includes('from-injected-markup'));
      const line = (/Mesh: [^.]*\(/.exec(state.text) || [''])[0], number = line.includes(`NaN ${field}`);
      rows.push({field, kind, ...state, text: undefined, line, requested,
        ok: state.img === 0 && state.style === 0 && state.meta === 0 && state.url === '/workspace' && !requested && number});
      await ctx.close();
    }
    record('S3b', rows.every(r => r.ok), {passed: rows.filter(r => r.ok).length, of: rows.length, rows});
  }
  {
    const paths = leaves(RECORD, '', []);
    const made = [], errors = {};
    for (let i = 0; i < paths.length; i += 10) {
      const batch = paths.slice(i, i + 10);
      const runs = batch.map(p => { const r = structuredClone(RECORD); setPath(r, p, `<i data-injected="${p}"></i>`); return r; });
      const {page, seen, ctx} = await open(browser);
      await openSession(page, sessionOf(runs));
      const count = () => page.evaluate(() => [...document.querySelectorAll('[data-injected]')].map(e => e.dataset.injected));
      for (let k = 1; k <= batch.length; k++) { await showRun(page, k); made.push(...await count()); }
      if (batch.length > 1 && await page.$('#page-tab-Compare')) {
        await page.click('#page-tab-Compare'); await page.waitForSelector('#m3-compare-values', {timeout: 10000}).catch(() => {});
        for (let k = 0; k + 1 < batch.length; k++) {
          await page.selectOption('#m3-compare-a', String(k)).catch(() => {}); await page.selectOption('#m3-compare-b', String(k + 1)).catch(() => {});
          await page.waitForTimeout(200); made.push(...await count());
        }
      }
      if (seen.pageErrors.length) errors[`${batch[0]} … ${batch.at(-1)}`] = seen.pageErrors.slice(0, 3);
      await ctx.close();
    }
    const elements = [...new Set(made)];
    record('S3c', elements.length === 0, {fields: paths.length, elements, pageErrors: errors});
  }
  {
    const folder = join(ROOT, 'tests/simcase/studio_session_fixtures'), rows = [];
    for (const file of (await readdir(folder)).filter(f => /^model3d-.+-run-record\.json$/.test(f)).sort()) {
      const run = JSON.parse(await readFile(join(folder, file), 'utf8')), doc = JSON.parse(writeModel3dSession(run.document, null, [run]));
      for (const field of ['nodes', 'tetrahedra']) doc.runs[0].mesh[field] = `<i data-injected="${field}"></i>`;
      const {page, ctx} = await open(browser);
      await openSession(page, JSON.stringify(doc)); await showRun(page, 1);
      const made = await page.$$eval('[data-injected]', x => x.length), text = await page.textContent('#inspector');
      rows.push({file, made, ok: made === 0 && /Mesh: NaN nodes, NaN tetrahedra/.test(text)});
      await ctx.close();
    }
    record('S3d', rows.length > 0 && rows.every(r => r.ok), {of: rows.length, failed: rows.filter(r => !r.ok)});
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
