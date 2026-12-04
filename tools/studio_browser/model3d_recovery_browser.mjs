// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D browser recovery (R2) in a real browser, against a local Studio; run in CI by the validate.yml job
// studio-3d-faces-browser (since 2026-12-04) with the Playwright pinned in tools/studio_browser/package-lock.json:
//   node tools/studio_browser/model3d_recovery_browser.mjs http://127.0.0.1:8765 out-dir [RC6,...]
// Pre-registered checks (thresholds fixed before measuring):
//  RC6  card 1: two committed edits, Run twice, the footer reads "kept for recovery in this browser"; reload;
//       restore (R2a: Workspace tools › Restore 3D model from this browser): the document digest, 2 runs, each
//       run's canonicalDigest(values) and each map's SHA-256 equal the stored record's, read back from the
//       tab's project file; 0 mesh or run requests from the reload to the end of the restore.
//  RC7  card 2: two edits, no runs: the offer says "no runs"; the digest after restore equals the stored one.
//  RC10 a fresh tab (extends U6): tab A holds an optical and a 3D record; card 2's Open in a new tab; edit, Run,
//       wait 3 s: the four keys (latest, earlier, model3d, model3d-earlier) with their revisions identical;
//       the fresh tab offers nothing (no #resume-newest, #resume-other or #resume-model3d); its 3D recovery detail is FRESH_RECOVERY.
//  RC9  two tabs (4.4), pages A and B of one browser: A writes, then B's first write, then A's: model3d is B's and
//       model3d-earlier[0] is A's last session byte for byte; A's write is refused and its footer reads "browser
//       recovery changed in another tab" with the record unchanged; after A's review (Use this tab's 3D model for
//       recovery, Replace browser recovery; the review's title and rows) model3d is A's and the button is disabled again;
//       the 2D keys stay as they were throughout.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-recovery-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const FRESH_RECOVERY = 'This tab was opened for one 3D model: it offers no browser recovery and keeps none. Use File › Save for a file you can keep.';
const KEPT = 'kept for recovery in this browser';

async function open(browser, context = null) {
  const ctx = context || await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {console: [], pageErrors: [], requests: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (r.method() === 'POST' && /\/api\/model3d\/(mesh|run)$/.test(new URL(r.url()).pathname)) seen.requests.push(new URL(r.url()).pathname); });
  await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker; });
  await page.goto(base + '/workspace');
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});
const footer = page => page.evaluate(() => document.getElementById('autosave-status')?.textContent || '');
const waitKept = page => page.waitForFunction(k => (document.getElementById('autosave-status')?.textContent || '').endsWith(k), KEPT, {timeout: 30000});
// the notebook recovery database's records under the given keys, as stored
const stored = (page, keys) => page.evaluate(keys => new Promise((resolve, reject) => {
  const o = indexedDB.open('openphysics-studio-notebook', 1);
  o.onupgradeneeded = () => o.result.createObjectStore('snapshots');
  o.onsuccess = () => { const db = o.result, tx = db.transaction('snapshots', 'readonly'), st = tx.objectStore('snapshots'), got = {};
    keys.forEach(k => { const q = st.get(k); q.onsuccess = () => { got[k] = q.result ?? null; }; });
    tx.oncomplete = () => { db.close(); resolve(got); }; tx.onerror = () => reject(tx.error); };
  o.onerror = () => reject(o.error); }), keys);
// a 3D session's digests, computed in the page by Studio's own functions
const digests = (page, sessionText) => page.evaluate(async text => {
  const S = await import('/workspace-assets/workspace-model3d-session.mjs');
  const sha = async s => [...new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(s)))].map(b => b.toString(16).padStart(2, '0')).join('');
  const s = typeof text === 'string' ? JSON.parse(text) : text, runs = s.runs || [];
  return {document: S.documentDigest(s.document), runs: runs.length, values: runs.map(r => S.canonicalDigest(r.values)),
    maps: await Promise.all(runs.map(async r => r.surface ? [await sha(r.surface.temperature), await sha(r.surface.indices)] : null))};
}, sessionText);
async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  const asked = await Promise.race([page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => 'name'),
    page.waitForSelector('#download-again[open]', {timeout: 3000}).then(() => 'again')]).catch(() => null);
  if (asked === 'name') await page.click('#save-name-download');
  if (asked === 'again') await page.getByRole('button', {name: 'Download again', exact: true}).click();
  return readFile(await (await done).path(), 'utf8');
}
const tabSession = async page => JSON.parse(await download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); }))
  .models.find(m => m.kind === 'model3d').session;
async function fixedTo(page, value) {
  await page.click('#tree [data-m3-node="heat:fixed:z0"]');
  const sel = '[data-m3-heat="fixed"][data-m3-key="z0"]';
  await page.fill(sel, value); await page.press(sel, 'Enter');
  await page.waitForFunction(v => (document.getElementById('mp-messages')?.textContent || '').includes(`Fixed temperature ${v} K on z0.`), value, {timeout: 30000});
  await checked(page);
}
async function restore3d(page) {
  await page.evaluate(() => { document.getElementById('workspace-tools').open = true; });
  await page.waitForFunction(() => document.getElementById('recover-model3d') && !document.getElementById('recover-model3d').disabled, null, {timeout: 30000});
  await page.click('#recover-model3d');
}
const restoredText = (title, runs) => `Restored ${title} (${runs ? `${runs} ${runs === 1 ? 'run' : 'runs'}` : 'no runs'}) from this browser, not recomputed.`;
const said = (page, text) => page.waitForFunction(t => document.body.innerText.includes(t), text, {timeout: 30000}).then(() => true, () => false);

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  if (want('RC6')) {
    let {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await fixedTo(page, '301'); await page.click('#m3-run'); await completed(page, 1);
    await fixedTo(page, '302'); await page.click('#m3-run'); await completed(page, 2);
    await waitKept(page).catch(() => {});
    const kept = await footer(page);
    const rec = (await stored(page, ['model3d'])).model3d, before = rec ? await digests(page, rec.session) : null;
    await page.close();
    ({page, seen} = await open(browser, ctx));
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await restore3d(page);
    const notice = await said(page, restoredText('Via in a layer stack (3D heat)', 2)); await checked(page);
    const requests = [...seen.requests];
    const after = await digests(page, await tabSession(page));
    const rows = [before && JSON.stringify(after) === JSON.stringify(before) && before.runs === 2 && before.maps.every(Boolean), requests.length === 0,
      kept.endsWith(KEPT), notice];
    record('RC6', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, kept, before, after, requests, notice, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('RC7')) {
    let {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await page.click('[data-model3d-card="via-slab-3d"]'); await checked(page);
    await fixedTo(page, '299'); await fixedTo(page, '298');
    await waitKept(page).catch(() => {});
    const rec = (await stored(page, ['model3d'])).model3d, before = rec ? await digests(page, rec.session) : null;
    await page.close();
    ({page, seen} = await open(browser, ctx));
    await page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await page.evaluate(() => { document.getElementById('workspace-tools').open = true; });
    await page.waitForFunction(() => !document.getElementById('recover-model3d')?.disabled, null, {timeout: 30000}).catch(() => {});
    const offer = await page.evaluate(() => document.getElementById('model3d-recovery-detail')?.textContent || '');
    await restore3d(page);
    const notice = await said(page, restoredText('Copper via through a slab (3D heat)', 0)); await checked(page);
    const after = await digests(page, await tabSession(page));
    const rows = [/· no runs\.$/.test(offer), before && before.runs === 0 && after.document === before.document, notice];
    record('RC7', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, offer, before, after, notice, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('RC9')) {
    const {page: a, seen: sa, ctx} = await open(browser);
    await a.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await a.click('[data-model3d-card="layer-stack-3d"]'); await checked(a);
    await fixedTo(a, '301'); await waitKept(a);
    const KEYS = ['model3d', 'model3d-earlier', 'latest', 'earlier'];
    const afterA = await stored(a, KEYS);
    const {page: b, seen: sb} = await open(browser, ctx);
    await b.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await b.click('[data-model3d-card="layer-stack-3d"]'); await checked(b);
    await fixedTo(b, '305'); await waitKept(b);
    const afterB = await stored(b, KEYS);
    await a.bringToFront(); await fixedTo(a, '302');
    const changed = 'browser recovery changed in another tab';
    const conflict = await a.waitForFunction(k => (document.getElementById('autosave-status')?.textContent || '').endsWith(k), changed, {timeout: 30000}).then(() => true, () => false);
    const refused = await stored(a, KEYS);
    await a.evaluate(() => { document.getElementById('workspace-tools').open = true; });
    await a.click('#replace-model3d'); await a.waitForSelector('#model3d-replace-confirm[open]');
    const review = await a.evaluate(() => ({title: document.getElementById('model3d-replace-title')?.textContent, rows: [...document.querySelectorAll('#model3d-replace-summary dd')].map(d => d.textContent)}));
    await a.click('#confirm-model3d-replace'); await waitKept(a);
    const replaceAfter = await a.evaluate(() => document.getElementById('replace-model3d').disabled);
    const reviewed = await stored(a, KEYS);
    const fixedOf = rec => rec ? JSON.parse(rec.session).document.physics.heat.prescribed_temperature.z0 : null;
    const rows = [
      fixedOf(afterB.model3d) === '305 K' && afterB['model3d-earlier']?.[0]?.session === afterA.model3d.session,
      conflict && JSON.stringify(refused.model3d) === JSON.stringify(afterB.model3d),
      review.title === 'Replace browser recovery?' && review.rows.length === 4 && review.rows[2] === 'Kept',
      fixedOf(reviewed.model3d) === '302 K' && replaceAfter,
      [afterA, afterB, refused, reviewed].every(s => s.latest === null && s.earlier === null),
    ];
    record('RC9', rows.every(Boolean) && !sa.pageErrors.length && !sb.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length,
      b: fixedOf(afterB.model3d), earlierIsA: afterB['model3d-earlier']?.[0]?.session === afterA.model3d.session, conflict, review, reviewed: fixedOf(reviewed.model3d), replaceAfter,
      pageErrors: [...sa.pageErrors, ...sb.pageErrors]});
    await ctx.close();
  }
  if (want('RC10')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForFunction(() => /^Connected/.test(document.getElementById('connection-status').textContent) && !!document.querySelector('[data-template=optical]'));
    await page.click('[data-template=optical]'); await page.waitForFunction(() => !document.getElementById('run-optical').disabled, null, {timeout: 30000});
    await page.click('#run-optical');
    await page.waitForFunction(() => /complete/i.test(document.getElementById('job-message').textContent), null, {timeout: 180000});
    await page.waitForFunction(() => /^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent), null, {timeout: 20000});
    await page.click('[data-page="Applications"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-run'); await completed(page, 1); await waitKept(page).catch(() => {});
    const KEYS = ['latest', 'earlier', 'model3d', 'model3d-earlier'];
    const before = await stored(page, KEYS);
    await page.click('[data-page="Applications"]');
    const popup = ctx.waitForEvent('page', {timeout: 30000});
    await page.click('[data-model3d-card="via-slab-3d"]'); await page.waitForSelector('#m3-replace-dialog[open]');
    await page.click('#m3-replace-dialog [data-act="tab"]');
    const tab = await popup; await tab.waitForLoadState(); await checked(tab);
    const tabErrors = []; tab.on('pageerror', e => tabErrors.push(String(e)));
    await fixedTo(tab, '299'); await tab.click('#m3-run'); await completed(tab, 1); await tab.waitForTimeout(3000);
    const after = await stored(tab, KEYS);
    const detail = await tab.evaluate(() => document.getElementById('model3d-recovery-detail')?.textContent || '');
    await tab.click('[data-page="Applications"]'); await tab.waitForTimeout(500);
    // the recovery offers: the Library's restore buttons (not Not now, nor the header's #resume-job)
    const offerIds = await tab.evaluate(() => [...document.querySelectorAll('#resume-newest, #resume-other, #resume-model3d, [id^="resume-earlier"]')].map(b => b.id)), offers = offerIds.length;
    const same = KEYS.map(k => JSON.stringify(before[k]) === JSON.stringify(after[k]));
    const rows = [same.every(Boolean) && !!before.latest && !!before.model3d, offers === 0, detail === FRESH_RECOVERY];
    record('RC10', rows.every(Boolean) && !seen.pageErrors.length && !tabErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, same,
      revisions: KEYS.map(k => [before[k]?.revision ?? null, after[k]?.revision ?? null]), held: KEYS.map(k => !!before[k]), offers, offerIds, detail, pageErrors: [...seen.pageErrors, ...tabErrors]});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
