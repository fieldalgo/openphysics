// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Q1–Q12 (agent round 3D-5) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_q_browser.mjs http://127.0.0.1:8765 out-dir [Q1,Q2,...]
// Pre-registered checks (accepted by the coordinator before implementation); each check's own comment
// below states what it requires. It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-q-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const STATIC = join(ROOT, 'packages/simcase/src/simcase/studio/static');
await mkdir(out, {recursive: true});
const M = await import(pathToFileURL(join(STATIC, 'workspace-model3d.mjs')).href);
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}) {
  const ctx = await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {pageErrors: [], foreign: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.goto(base + '/workspace');
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const settled = page => page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000})
  .then(() => page.waitForTimeout(200));
async function card(page, id) {
  await page.waitForSelector(`[data-model3d-card="${id}"]`);
  await page.click(`[data-model3d-card="${id}"]`); await checked(page);
}
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await settled(page);
}
async function setParam(page, name, value) {
  await page.click('#tree [data-m3-node="parameters"]');
  await page.fill(`[data-m3-param="${name}"]`, value); await page.press(`[data-m3-param="${name}"]`, 'Enter');
  await page.waitForTimeout(200); await checked(page);
}
// Run, and wait for "Run n complete" in Messages and the result view; the run's id from /api/model3d/run
async function run(page, n) {
  const id = page.waitForResponse(r => r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST').then(r => r.json()).then(j => j.run);
  await page.click('#m3-run');
  await page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
    && document.getElementById('m3-result-canvas'), n, {timeout: 240000});
  return id;
}
const heading = page => page.$eval('.dock-title>span', e => e.textContent);
const get = (page, url) => page.evaluate(async u => (await fetch(u)).json(), url);

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  // Q1: card 1's dock heading before Run is "Nothing is computed until you press Run", after Run 1
  // "Run 1 · solved from the current model", after t_ox 5 µm "Run 1 · the model changed since; press Run
  // to update": 3/3.
  if (want('Q1')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d');
    const before = await heading(page);
    await run(page, 1);
    const after = await heading(page);
    await setParam(page, 't_ox', '5 um');
    const changed = await heading(page);
    const rows = [before === 'Nothing is computed until you press Run', after === 'Run 1 · solved from the current model',
      changed === 'Run 1 · the model changed since; press Run to update'];
    record('Q1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, before, after, changed, errors: seen.pageErrors});
    await ctx.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2));
}
process.exit(failed ? 1 : 0);
