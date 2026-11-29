// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Y6b in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_y6b_browser.mjs http://127.0.0.1:8765 out-dir [Y6b2,...]
// Pre-registered checks (thresholds fixed before measuring, accepted by the coordinator):
//  Y6b2 card 1 (z0 held): face 5 → Use for → Fixed temperature fills "z1"; 330 + Apply reads "Fixed
//       temperature 330 K on z1."; after Run the table has "Heat rate through z0" and "… z1" and no row naming
//       stack.top.top; Heat transfer → Use picked face fills "z1" with "Filled from the picked face 5: z1.": 2/2.
//  Y6b1 card 1: (1) pick face 5, then open Fixed temperature 1 (z0): the geometry canvas's lit faces are "0"
//       (z0's) and no face is picked; (2) meshed, pick face 5, open z0, Mesh view at Iso: no pixel in the pick
//       colour #d1242f (within 12/255); (3) face 5 → Use for → New selection "top", then open its tree node
//       selection:lid: the lit faces are "5": 3/3.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-y6b-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const CARD = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-layer-stack-3d.json'), 'utf8'));
const CARD2 = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}, url = '/workspace', context = null) {
  const ctx = context || await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {console: [], pageErrors: [], foreign: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + url);
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const serverCheck = (page, doc) => page.evaluate(async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'},
  body: JSON.stringify({doc: d})})).json(), doc);
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter');
  await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000});
  await page.waitForTimeout(200);
}
// occurrences of a text in the page's rendered text (Details closed or open both count once)
const occurrences = (page, text) => page.evaluate(t => document.body.innerText.split(t).length - 1 + [...document.querySelectorAll('details:not([open])')]
  .reduce((n, d) => n + ([...d.childNodes].filter(c => c.nodeName !== 'SUMMARY').map(c => c.textContent).join('').split(t).length - 1), 0), text);

async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  const asked = await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false);
  if (asked) await page.click('#save-name-download');
  return readFile(await (await done).path(), 'utf8');
}
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc});
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const CARD2X = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const browser = await chromium.launch();
try {
  if (want('Y6b2')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed');
    const filled = await page.evaluate(() => document.getElementById('m3-use-name')?.value ?? null);
    await page.fill('#m3-use-temp', '330'); await page.click('#m3-use-go');
    await page.waitForFunction(() => /Fixed temperature 330 K on /.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}); await checked(page);
    const notice = await page.evaluate(() => (document.getElementById('mp-messages')?.textContent || '').match(/Fixed temperature 330 K on [^.]+\./)?.[0] || '');
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(400);
    const labels = await page.evaluate(() => [...document.querySelectorAll('#m3-values tr th')].map(t => t.textContent));
    // Heat transfer's Use picked face, with face 5 still picked
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    await page.click('#m3-fixed-from-face');
    const fromFace = await page.evaluate(() => ({name: document.querySelector('[data-m3-add-fixed] input[name=name]')?.value ?? null, line: document.getElementById('m3-fixed-from-face-why')?.textContent ?? null}));
    const rows = [
      filled === 'z1' && notice === 'Fixed temperature 330 K on z1.' && labels.includes('Heat rate through z0') && labels.includes('Heat rate through z1') && !labels.some(l => l.includes('stack.top.top')),
      fromFace.name === 'z1' && fromFace.line === 'Filled from the picked face 5: z1.',
    ];
    record('Y6b2', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, filled, notice, labels, fromFace});
    await ctx.close();
  }
  if (want('Y6b1')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const lit = id => page.evaluate(i => document.getElementById(i)?.dataset.highlight ?? null, id);
    // (1) pick face 5, then open Fixed temperature 1 (z0): z0's faces are lit, face 5 is not picked
    await page.click('#m3-faces li[data-face="5"]'); await page.waitForTimeout(200);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForTimeout(300);
    const one = {lit: await lit('m3-canvas'), picked: await page.evaluate(() => document.querySelector('#m3-faces li.active')?.dataset.face ?? null)};
    // (2) Mesh view after a node change: the earlier pick is not drawn in the pick colour
    await page.click('#m3-mesh'); await page.waitForFunction(() => /^Ready/.test(document.getElementById('m3-mesh-progress')?.textContent || ''), null, {timeout: 180000});
    await page.click('#m3-faces li[data-face="5"]'); await page.waitForTimeout(200);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForTimeout(200);
    await page.click('[data-m3-pane="mesh"]'); await page.click('[data-m3-view="iso"]'); await page.waitForTimeout(500);
    const red = await page.evaluate(async () => { await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
      const c = document.getElementById('m3-mesh-canvas'), t = document.createElement('canvas'); t.width = c.width; t.height = c.height;
      const g = t.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, t.width, t.height).data; let n = 0;
      for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 209) <= 12 && Math.abs(d[i + 1] - 36) <= 12 && Math.abs(d[i + 2] - 47) <= 12) n++;
      return n; });
    // (3) a selection made by Use for → New selection, opened: its face is lit
    await page.click('[data-m3-pane="geometry"]');
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'lid'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:lid"]', {timeout: 30000}); await checked(page);
    await page.click('#tree [data-m3-node="selection:lid"]'); await page.waitForTimeout(300);
    const three = await lit('m3-canvas');
    const rows = [one.lit === '0' && one.picked === null, red === 0, three === '5'];
    record('Y6b1', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, one, red, three});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
