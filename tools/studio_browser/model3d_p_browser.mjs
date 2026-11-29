// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D view backlog P1–P3 (agent round 3D-5) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_p_browser.mjs http://127.0.0.1:8765 out-dir [P1,P2,P3]
// Pre-registered checks (accepted by the coordinator before implementation); each check's own comment
// below states what it requires. It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-p-browser';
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
  // P1: card 1 at t_ox 5 µm: choosing "oxide (stack) · 500–505 µm" in #m3-section-layer sets #m3-section-axis to z
  // and #m3-section-at to 502.5 and applies the section (its /api/model3d/section request has axis z, at 502.5);
  // the choice is view state: Undo then takes back t_ox (no Undo step of its own): 3/3.
  if (want('P1')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); await setParam(page, 't_ox', '5 um');
    const sent = page.waitForRequest(r => r.url().endsWith('/api/model3d/section') && r.method() === 'POST', {timeout: 30000}).then(r => r.postDataJSON()).catch(() => null);
    const options = await page.evaluate(() => [...document.querySelectorAll('#m3-section-layer option')].map(o => [o.textContent, o.value]));
    const chosen = options.find(o => o[0] === 'oxide (stack) · 500–505 µm');
    if (chosen) await page.selectOption('#m3-section-layer', chosen[1]);
    const body = chosen ? await sent : null; await page.waitForTimeout(300);
    const shown = await page.evaluate(() => ({axis: document.getElementById('m3-section-axis')?.value ?? null, at: document.getElementById('m3-section-at')?.value ?? null}));
    await page.click('#undo-edit'); await page.waitForTimeout(300); await settled(page);
    await page.click('#tree [data-m3-node="parameters"]'); await page.waitForTimeout(200);
    const tox = await page.evaluate(() => document.querySelector('[data-m3-param="t_ox"]')?.value ?? null);
    const rows = [!!chosen && chosen[1] === '502.5', shown.axis === 'z' && shown.at === '502.5' && body?.axis === 'z' && body?.at === 502.5, tox === '10 um'];
    record('P1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, options, shown, body: body && {axis: body.axis, at: body.at}, tox});
    await ctx.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2));
}
process.exit(failed ? 1 : 0);
