// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Save of a 3D model over 16 MiB and Replace's Save and replace (S16) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_overflow_browser.mjs http://127.0.0.1:8765 out-dir [B1a,B1b,...]
// Setup of every row (a fresh tab each): card 1 at 40 µm opened from a session file with nine runs,
// each a copy of the committed 40 µm record (tests/simcase/studio_session_fixtures/
// model3d-run-record.json) with its surface padded by an extra key to about 1.86 MB, the session
// about 16.7 MB (under 16 MiB); then Run, so Run 10 (a real run, shown) brings it over 16 MiB, and browser
// recovery's note on the maps it left out ("Browser recovery keeps Run 1's values, …") has been shown.
// Pre-registered checks (fixed before the fix):
//  B1a File › Save: the 16 MiB question reads "<model>: Session is <n> MB; the limit is 16 MiB. Keep the
//      maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat rates and
//      mesh counts; Recompute brings a map back."; Cancel: "Project not saved: nothing was written.": 2/2.
//  B1b File › Save, Keep: the file is written; the runs the question named, the runs the saved notice
//      names ("… keeps values only for Run 1, without maps.") and the runs the written file holds
//      values-only are the same list, [1]: 2/2.
//  B1c card 2's Save and replace: while the 16 MiB question is open, Messages has no "Not replaced";
//      Cancel: "Not replaced: the project file was not saved.", card 1 still held: 2/2.
//  B1d card 2's Save and replace, Keep: the file is written and card 2 replaces card 1; the same
//      three lists as B1b are equal: 2/2.
//  B1e File › Save, Keep, then card 2's question: its line reads "It is saved in <file> without the
//      surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values
//      only, and Recompute brings its map back." and equals openOtherQuestion's 'mapless' line: 1/1.
//  B1f a save picker whose write fails: card 2's Save and replace, Keep: nothing is replaced and the
//      messages say the file could not be written, the last one "Not replaced: the project file was
//      not saved.": 1/1.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-overflow-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const CARD = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-layer-stack-3d.json'), 'utf8'));
const RECORD = JSON.parse(await readFile(join(ROOT, 'tests/simcase/studio_session_fixtures/model3d-run-record.json'), 'utf8'));
const TITLE1 = 'Via in a layer stack (3D heat)', TITLE2 = 'Copper via through a slab (3D heat)';
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

// nine copies of the 40 µm record, each padded to about 1.86 MB, under their own run ids
const PADDED_BYTES = 1860000;
function bigSession() {
  const runs = Array.from({length: 9}, (_, i) => {
    const c = structuredClone(RECORD), id = 'h3d-' + (0xb00000000000 + i).toString(16);
    c.run = id; c.values.run = id; c.surface.run = id;
    c.surface.padding = 'A'.repeat(PADDED_BYTES - JSON.stringify(c).length - 13);
    return c;
  });
  return JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: CARD, runs});
}
const BIG = bigSession();

async function open(browser, {picker = null} = {}) {
  const ctx = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {pageErrors: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(failing => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    // a picker whose write fails (B1f): the file is chosen, writing it throws (Studio uses the picker
    // only when navigator.webdriver is false, as in studio_project_browser.mjs)
    if (failing) {
      Object.defineProperty(navigator, 'webdriver', {get: () => false, configurable: true});
      window.showSaveFilePicker = async () => ({name: 'untitled-project.json', kind: 'file',
        createWritable: async () => { throw new DOMException('The disk is full.', 'QuotaExceededError'); }});
    }
    // every message Messages shows, in order
    window.__notices = [];
    addEventListener('DOMContentLoaded', () => { const host = document.getElementById('file-status');
      if (host) new MutationObserver(() => { const t = host.textContent; if (t && window.__notices.at(-1) !== t) window.__notices.push(t); })
        .observe(host, {childList: true, characterData: true, subtree: true}); });
  }, picker === 'failing');
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  await page.setInputFiles('#session-file', {name: 'nine-runs.json', mimeType: 'application/json', buffer: Buffer.from(BIG)});
  await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'), null, {timeout: 60000});
  await page.click('#m3-run');
  await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Run 10 complete') && document.getElementById('m3-result-canvas'), null, {timeout: 180000});
  // browser recovery writes the session 0.7 s after Run 10 and, over 16 MiB, says once which maps it left out;
  // a check starts after that, so the note cannot land on the message the check reads
  await page.waitForFunction(() => window.__notices.some(t => t.startsWith('Browser recovery keeps ')), null, {timeout: 60000});
  await page.waitForTimeout(300);
  return {page, seen, ctx};
}
const notices = page => page.evaluate(() => window.__notices.slice());
const lastNotice = page => page.evaluate(() => document.getElementById('file-status')?.textContent || '');
const question = page => page.evaluate(() => document.getElementById('session-overflow-description')?.textContent || '');
const overflowOpen = page => page.waitForSelector('#session-overflow[open]', {timeout: 10000});
const startSave = async page => { await page.click('#file-menu-button'); await page.click('#menu-save'); await overflowOpen(page); };
// Keep, then the download name dialog: the written file's text
async function keepAndDownload(page) {
  const done = page.waitForEvent('download', {timeout: 60000});
  await page.click('#overflow-keep');
  await page.waitForSelector('#save-name-dialog[open]', {timeout: 10000});
  await page.click('#save-name-download');
  return readFile(await (await done).path(), 'utf8');
}
const askReplace = async page => { await page.click('[data-page="Applications"]').catch(() => {}); await page.click('[data-model3d-card="via-slab-3d"]'); await page.waitForSelector('#m3-replace-dialog[open]'); };
// the 3D model the project holds: the 3D page's heading, or on the Library the card that reads
// "Return to the 3D model"
const heldTitle = page => page.evaluate(([t1, t2]) => document.querySelector('.m3-head h2')?.textContent
  || {'layer-stack-3d': t1, 'via-slab-3d': t2}[[...document.querySelectorAll('[data-model3d-card]')]
    .find(b => b.querySelector('.card-action')?.textContent === 'Return to the 3D model')?.dataset.model3dCard] || '', [TITLE1, TITLE2]);
// the run numbers of "Run 1", "Runs 1 and 2", "Runs 1, 2 and 3"
const numbers = words => words == null ? null : [...words.matchAll(/\d+/g)].map(m => Number(m[0]));
const questionRuns = q => numbers(/save (Runs? [\d, and]+) without/.exec(q)?.[1]);
const noticeRuns = n => numbers(/keeps values only for (Runs? [\d, and]+), without maps\./.exec(n)?.[1]);
// the runs (1-based) the written project file holds values-only for the 3D model
function fileRuns(text) {
  const p = JSON.parse(text), m = p.models.find(e => e.kind === 'model3d');
  const s = m.session;
  return s.runs.map((r, i) => r.maps === 'not kept' ? i + 1 : null).filter(Boolean);
}
// the model's title is compared as plain text (a prefix), and only the rest of the question by pattern
const QUESTION_REST = /^Session is \d+ MB; the limit is 16 MiB\. Keep the maps that fit and save Run 1 without its surface map\? It keeps its temperatures, heat rates and mesh counts; Recompute brings a map back\.$/;
const isQuestion = q => q.startsWith(`${TITLE1}: `) && QUESTION_REST.test(q.slice(TITLE1.length + 2));

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  if (want('B1a')) {
    const {page, seen, ctx} = await open(browser);
    await startSave(page);
    const q = await question(page);
    await page.click('#overflow-cancel'); await page.waitForTimeout(300);
    const after = await lastNotice(page);
    const rows = [isQuestion(q), after === 'Project not saved: nothing was written.'];
    record('B1a', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, question: q, after, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('B1b')) {
    const {page, seen, ctx} = await open(browser);
    await startSave(page);
    const q = await question(page), text = await keepAndDownload(page);
    await page.waitForTimeout(300);
    const saved = await lastNotice(page), lists = {question: questionRuns(q), notice: noticeRuns(saved), file: fileRuns(text)};
    const rows = [/^Project file \S+ sent to your browser's Downloads: /.test(saved),
      JSON.stringify(lists.question) === '[1]' && JSON.stringify(lists.notice) === '[1]' && JSON.stringify(lists.file) === '[1]'];
    record('B1b', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, question: q, saved, lists, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('B1c')) {
    const {page, seen, ctx} = await open(browser);
    await askReplace(page);
    const before = (await notices(page)).length;
    await page.click('#m3-replace-dialog [data-act="save"]');
    await overflowOpen(page); await page.waitForTimeout(500);
    const whileOpen = (await notices(page)).slice(before);
    await page.click('#overflow-cancel'); await page.waitForTimeout(500);
    const after = await lastNotice(page), held = await heldTitle(page);
    const rows = [!whileOpen.some(t => t.includes('Not replaced')),
      after === 'Not replaced: the project file was not saved.' && held === TITLE1];
    record('B1c', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, whileOpen, after, held, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('B1d')) {
    const {page, seen, ctx} = await open(browser);
    await askReplace(page);
    const before = (await notices(page)).length;
    await page.click('#m3-replace-dialog [data-act="save"]');
    await overflowOpen(page);
    const q = await question(page), text = await keepAndDownload(page);
    const replaced = await page.waitForFunction(t => document.querySelector('.m3-head h2')?.textContent === t, TITLE2, {timeout: 30000}).then(() => true, () => false);
    const said = (await notices(page)).slice(before), saved = said.find(t => t.includes('keeps values only')) || '';
    const lists = {question: questionRuns(q), notice: noticeRuns(saved), file: fileRuns(text)};
    const rows = [replaced && !said.some(t => t.includes('Not replaced')),
      JSON.stringify(lists.question) === '[1]' && JSON.stringify(lists.notice) === '[1]' && JSON.stringify(lists.file) === '[1]'];
    record('B1d', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, question: q, said, lists, held: await heldTitle(page), pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('B1e')) {
    const {page, seen, ctx} = await open(browser);
    await startSave(page); await keepAndDownload(page); await page.waitForTimeout(300);
    await askReplace(page);
    const lines = await page.evaluate(() => [...document.querySelectorAll('#m3-replace-dialog p')].map(p => p.textContent));
    const file = /saved in (\S+) without the surface maps/.exec(lines.join('\n'))?.[1] || '';
    const expected = 'It is saved in ' + (file || '?') + ' without the surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values only, and Recompute brings its map back.';
    const helper = await page.evaluate(async f => (await import('/workspace-assets/workspace-model3d.mjs'))
      .openOtherQuestion({from: 'Via in a layer stack (3D heat)', to: 'Copper via through a slab (3D heat)', runs: 10, saved: 'mapless', file: f, mapless: [1]}).lines, file).catch(e => [String(e)]);
    const rows = [lines.includes(expected) && JSON.stringify(lines) === JSON.stringify(helper)];
    record('B1e', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 1, lines, helper, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('B1f')) {
    const {page, seen, ctx} = await open(browser, {picker: 'failing'});
    await askReplace(page);
    const before = (await notices(page)).length;
    await page.click('#m3-replace-dialog [data-act="save"]');
    await overflowOpen(page);
    await page.click('#overflow-keep'); await page.waitForTimeout(1500);
    const said = (await notices(page)).slice(before), held = await heldTitle(page), last = await lastNotice(page);
    const rows = [held === TITLE1 && last === 'Not replaced: the project file was not saved.' && said.some(t => t.includes('could not be written'))];
    record('B1f', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 1, said, held, last, pageErrors: seen.pageErrors});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
