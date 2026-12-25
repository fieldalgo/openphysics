// Real-browser checks of bringing back a model another one replaced, on Studio's 2D physics and 3D frames pages.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/replace_undo_browser.mjs http://127.0.0.1:8765 out-dir
// Checks (U1-U3, registered before the code; at 1440 × 900):
//  U1 2D back     the flow past a post, its inlet edited to 2 mm/s and run twice, replaced by another example (the
//                 question answered OK): "Bring back" restores its title, its document (the inlet at 2 mm/s, still
//                 counted as edited: replacing it asks again) and its two runs with their numbers.
//  U2 one only    a second replace keeps only the model it replaced: "Bring back" then restores that one, and the
//                 button is gone after it.
//  U3 frames      the 3D frames page: the portal frame run, replaced by another example: "Bring back" restores its
//                 title and its run.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'replace-undo-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 400) => page.waitForTimeout(ms);
const LEFT = '[data-flow-boundary="left"]';

async function openPage(browser, template, ready) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}});
  const seen = {pageErrors: [], dialogs: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('dialog', d => { seen.dialogs.push(d.message()); d.accept(); });
  await page.goto(base + '/workspace');
  await page.waitForSelector(`[data-template="${template}"]`);
  await page.click(`[data-template="${template}"]`);
  await page.waitForSelector(ready, {state: 'attached', timeout: 30000});
  return {page, seen};
}
async function run2d(page) {
  await page.click('[data-p2d-run]'); await settle(page, 300);
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 120000});
  await settle(page, 500);
}
const detail = page => page.textContent('#view-detail').catch(() => '');
const back = page => page.$('[data-replace-back]');
const runLabel = page => page.textContent('[data-p2d-stale]').catch(() => null);

const browser = await chromium.launch();
try {
  // U1, U2: the 2D page
  {
    const {page, seen} = await openPage(browser, 'physics2d', '[data-p2d-example] option[value="2"]');
    await page.selectOption('[data-p2d-example]', '0'); await settle(page, 800);
    const title = await detail(page);
    await run2d(page);
    await page.click('[data-p2d-select="boundaries.left"]'); await page.waitForSelector(LEFT);
    await page.fill(`${LEFT} [name="c0"]`, '2 mm/s'); await page.press(`${LEFT} [name="c0"]`, 'Enter'); await settle(page, 800);
    await run2d(page);
    await page.selectOption('[data-p2d-example]', '2'); await settle(page, 1000);
    const other = await detail(page), button = !!(await back(page));
    if (button) { await page.click('[data-replace-back]'); await settle(page, 1000); }
    const u1 = {title, other, button, after: await detail(page), label: await runLabel(page),
      tree: await page.textContent('[data-p2d-select="boundaries.left"]').catch(() => null), dialogs: seen.dialogs.length};
    // still counted as edited: replacing it again asks
    await page.selectOption('[data-p2d-example]', '1'); await settle(page, 1000);
    u1.askedAgain = seen.dialogs.length === u1.dialogs + 1;
    record('U1 2D back', button && u1.other !== title && u1.after === title && /^Run 2 /.test(u1.label ?? '') && /2 mm\/s/.test(u1.tree ?? '') && u1.askedAgain, u1);
    // U2: now example 1 is shown (example 0 is kept to bring back); run it, then replace it with example 3
    const second = await detail(page);
    await run2d(page);
    await page.selectOption('[data-p2d-example]', '3'); await settle(page, 1000);
    const third = await detail(page);
    if (await back(page)) { await page.click('[data-replace-back]'); await settle(page, 1000); }
    const u2 = {second, third, after: await detail(page), label: await runLabel(page), buttonAfter: !!(await back(page))};
    record('U2 one only', u2.third !== second && u2.after === second && /^Run 1 /.test(u2.label ?? '') && !u2.buttonAfter, u2);
    record('U1-U2 no page error', !seen.pageErrors.length, {pageErrors: seen.pageErrors});
    await page.close();
  }
  // U3: the frames page
  {
    const {page, seen} = await openPage(browser, 'frames', '[data-frame-example] option[value="3"]');
    await page.selectOption('[data-frame-example]', '0'); await page.waitForSelector('[data-frame-canvas]'); await settle(page, 800);
    const title = await detail(page);
    await page.click('[data-frame-run]'); await page.waitForSelector('[data-frame-end-rows]', {timeout: 120000}); await settle(page, 500);
    await page.selectOption('[data-frame-example]', '1'); await settle(page, 1200);
    const other = await detail(page), button = !!(await back(page));
    if (button) { await page.click('[data-replace-back]'); await settle(page, 1200); }
    const u3 = {title, other, button, after: await detail(page), rows: !!(await page.$('[data-frame-end-rows]')), dialogs: seen.dialogs, pageErrors: seen.pageErrors};
    record('U3 frames', button && other !== title && u3.after === title && u3.rows && !seen.pageErrors.length, u3);
    await page.close();
  }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
