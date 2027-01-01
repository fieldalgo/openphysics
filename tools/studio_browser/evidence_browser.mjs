// Real-browser check of the fold "How far can I trust this answer?" on the pages that show a 3D result.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository
// root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   node tools/studio_browser/evidence_browser.mjs http://127.0.0.1:8769 out-dir
// Checks, for each type the pages run, the 3D chain and a type without data:
//  S1  one fold on the result, closed, under the run's warnings; a type without data says so.
//  S2  its counts are the server's answer.
//  S3  nothing is asked while it is closed, and once however often it is opened; when the server fails, the fold says so in
//      one line and the result stays; opened again, it asks again.
//  S4  the file that Save writes is the same bytes before and after the fold was opened, but for the time of saving.
//  S5  Enter on its title opens and closes it, and at 400 px nothing on the page is wider than the page because of it.
//  L   in Korean (?lang=ko) the fold is in Korean.
// It writes report.json and pictures to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8769', out = process.argv[3] || 'evidence-browser';
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const browser = await chromium.launch();
// a page that does not answer in 15 s has failed
const QUICK = 15000;
const FOLD = '[data-run-evidence]', TITLE = FOLD + ' > summary';
const CASES = [['thermal_chip_stack3d', true], ['joule_strip3d', true], ['thermoelastic_bimetal3d', true], ['elastic_arm3d', true],
  ['multiphysics_joule_thermoelastic_bar3d', true], ['modes_arm3d', false]];

async function saved(page) {
  const download = page.waitForEvent('download');
  await page.evaluate(() => document.getElementById('save-session').click());
  // the first time it asks for a name; a file saved already is offered once more
  const asked = await page.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 1500}).catch(() => null);
  if (asked) await (await asked.evaluate(d => d.id) === 'save-name-dialog' ? page.press('#save-name-dialog input', 'Enter')
    : page.click('#download-again-confirm'));
  const file = await download;
  return (await readFile(await file.path(), 'utf8')).replace(/"(saved_?at|savedAt|exportedAt)":\s*"[^"]*"/g, '"$1":""');
}
async function walk([name, known], lang) {
  const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true}), page = await context.newPage();
  page.setDefaultTimeout(QUICK);
  const d = {errors: [], asked: 0};
  page.on('pageerror', e => d.errors.push(String(e)));
  let fail = false;
  await page.route(/\/api\/evidence\?/, r => { d.asked++; return fail ? r.fulfill({status: 500, body: 'no'}) : r.continue(); });
  try {
    await page.goto(`${base}/workspace${lang === 'ko' ? '?lang=ko' : ''}`); await page.waitForSelector('[data-template="physics2d"]');
    const doc = await readFile(join(root, 'examples', 'simcase', name + '.json'));
    await page.setInputFiles('#session-file', {name: 'model.json', mimeType: 'application/json', buffer: doc});
    await page.waitForFunction(() => document.querySelector('#file-status').textContent.includes('model.json'), null, {timeout: 20000});
    await page.click(name.startsWith('multiphysics') ? '#run-multiphysics:not([disabled])' : '#m3-run:not([disabled])', {timeout: 20000});
    await page.waitForSelector(FOLD, {state: 'attached', timeout: 90000});
    await page.waitForTimeout(500);
    d.folds = await page.locator(FOLD).count(); d.closed = !(await page.locator(FOLD).evaluate(f => f.open)); d.askedClosed = d.asked;
    const before = await saved(page);
    const reply = page.waitForResponse(/\/api\/evidence\?/);
    await page.focus(TITLE); await page.keyboard.press('Enter');
    const answer = await (await reply).json();
    await page.waitForSelector(FOLD + ' [data-evidence-summary]');
    d.text = (await page.textContent(FOLD)).slice(0, 160);
    d.rows = await page.locator(FOLD + ' [data-evidence-check]').count(); d.count = answer.groups.reduce((n, g) => n + g.count, 0);
    d.known = answer.groups.every(g => g.has_evidence);
    await page.screenshot({path: join(out, `${name}-${lang}.png`)});
    for (let i = 0; i < 2; i++) { await page.focus(TITLE); await page.keyboard.press('Enter'); await page.waitForTimeout(100); }
    d.askedOpened = d.asked; d.openAfterTwo = await page.locator(FOLD).evaluate(f => f.open);
    d.sameFile = before === await saved(page); d.bytes = before.length;
    const wide = () => page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    await page.setViewportSize({width: 400, height: 844}); await page.waitForTimeout(300);
    d.narrowOpen = await wide(); d.foldWide = await page.locator(FOLD).evaluate(f => f.scrollWidth - f.clientWidth);
    await page.locator(FOLD).evaluate(f => { f.open = false; }); await page.waitForTimeout(100); d.narrowClosed = await wide();
    d.ok = d.folds === 1 && d.closed && d.askedClosed === 0 && d.askedOpened === 1 && d.openAfterTwo && d.sameFile && d.rows === d.count
      && d.known === known && (d.count > 0) === known && d.narrowOpen <= Math.max(0, d.narrowClosed) && d.foldWide <= 0 && !d.errors.length
      && d.text.includes(lang === 'ko' ? '이 답을 어디까지 믿어도 되나?' : 'How far can I trust this answer?');
    if (name === 'joule_strip3d' && lang === 'en') {                                  // another page of the browser: nothing kept
      const other = await context.newPage(); let down = true, n = 0;
      await other.route(/\/api\/evidence\?/, r => { n++; return down ? r.fulfill({status: 500, body: 'no'}) : r.continue(); });
      await other.goto(base + '/workspace'); await other.waitForSelector('[data-template="physics2d"]');
      await other.setInputFiles('#session-file', {name: 'model.json', mimeType: 'application/json', buffer: doc});
      await other.waitForFunction(() => document.querySelector('#file-status').textContent.includes('model.json'));
      await other.click('#m3-run:not([disabled])'); await other.waitForSelector(FOLD); await other.waitForTimeout(300);
      const values = await other.textContent('#m3-values'); await other.click(TITLE);
      await other.waitForFunction(s => /could not be loaded: HTTP 500/.test(document.querySelector(s).textContent), FOLD);
      const lines = await other.locator(FOLD + ' > div > *').count(), same = values === await other.textContent('#m3-values');
      down = false; await other.click(TITLE); await other.click(TITLE); await other.waitForSelector(FOLD + ' [data-evidence-summary]');
      d.failure = {lines, same, asked: n}; d.ok &&= lines === 1 && same && n === 2;
    }
  } catch (e) { d.ok = false; d.error = String(e).slice(0, 400); d.said = await page.textContent('#file-status').catch(() => ''); await page.screenshot({path: join(out, `${name}-${lang}-failed.png`)}); }
  await context.close();
  report.checks[`${name} ${lang}`] = d; if (!d.ok) failed = true;
  console.log(`${d.ok ? 'PASS' : 'FAIL'} ${name} ${lang} ${JSON.stringify(d)}`);
}
const only = process.argv[4], lang = process.argv[5] || 'en';   // one example of CASES alone, and its language
for (const one of CASES) if (!only || one[0] === only) await walk(one, only ? lang : 'en');
if (!only) await walk(CASES[1], 'ko'); if (!only) await walk(CASES[4], 'ko');
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
await browser.close();
process.exit(failed ? 1 : 0);
