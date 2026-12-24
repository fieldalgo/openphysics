// Real-browser checks of the cut line on Studio's 2D pages (workspace-physics2d-cutline.mjs).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_cutline_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (C6, before the page was built), at 1440 × 900 and 390 × 844:
//  L1 every adapter  the first shipped example of each 2D adapter opened and run; a cut line typed with the keyboard
//                    alone (Tab and type into the four end-point fields, Enter): the summary, the chart and the order
//                    line shown, the CSV downloaded with its header; no console error or CSP violation; at 390 × 844
//                    no horizontal scroll.
//  L2 gap            the flow past a post, a line through the post: one stretch outside the body, the chart in two
//                    pieces.
//  L3 interface      the chip in its channel, a line across the chip's top: one region crossing, "chip | background".
//  L4 two clicks     "cut line (two clicks)" and two clicks on the map draw a line (1440 only).
// It writes report.json, the CSVs and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-cutline-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const STATIC = 'packages/simcase/src/simcase/studio/static/';
const CASES = [
  {file: 'physics2d-examples.json', name: 'flow_channel_post', line: [0, 0.002, 0.02, 0.002], gaps: 1},
  {file: 'physics2d-conjugate-examples.json', name: 'conjugate_chip_channel', line: [0.00751, 0, 0.00751, 0.003], crossing: 'chip | background'},
  // across each mesh's box, from 30 % to 70 % of its height (the boxes of the solved examples)
  {file: 'physics2d-porous-examples.json', name: 'porous_sheet_pile_seepage', line: [-30, 3, 30, 7]},
  {file: 'physics2d-semiconductor-examples.json', name: 'semiconductor_pn_diode', line: [0, 3e-8, 2e-6, 7e-8]},
  {file: 'physics2d-electrochem-examples.json', name: 'electrochemistry_secondary_cell', line: [0, 0.0003, 0.002, 0.0007]},
  {file: 'physics2d-contact-examples.json', name: 'contact_cylinder_on_block', line: [-0.008, -0.0028, 0.008, -0.0012]},
  {file: 'physics2d-acoustics-examples.json', name: 'porous_lined_duct', line: [0, 0.0135, 0.32, 0.0315]},
];
const settle = (page, ms = 300) => page.waitForTimeout(ms);

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  return {page, seen};
}
async function openAndRun(page, c) {
  const doc = JSON.parse(await readFile(STATIC + c.file, 'utf8')).find(x => x.name === c.name).document;
  await page.setInputFiles('[data-p2d-file]', {name: `${c.name}.json`, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc, null, 2) + '\n')});
  await page.waitForFunction(() => !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 30000}); await settle(page, 800);
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-canvas]', {timeout: 180000});
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 180000});
  await settle(page, 500);
}
async function typeLine(page, [x0, y0, x1, y1]) {
  await page.focus('[data-p2d-cut] [name="x0"]');
  for (const [k, v] of [['x0', x0], ['y0', y0], ['x1', x1], ['y1', y1]]) {
    if (k !== 'x0') await page.keyboard.press('Tab');
    await page.keyboard.press('Control+A'); await page.keyboard.type(String(v));
  }
  await page.keyboard.press('Enter'); await settle(page, 600);
}
async function csvOf(page, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-cut-csv]')]);
  const file = join(out, name); await download.saveAs(file); return readFile(file, 'utf8');
}

async function oneCase(browser, viewport, c) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport, name: c.name};
  await openAndRun(page, c);
  detail.line = c.line;
  await typeLine(page, c.line);
  detail.summary = await page.textContent('[data-p2d-cut-summary]').catch(() => null);
  detail.none = await page.textContent('[data-p2d-cut-none]').catch(() => null);
  detail.order = await page.textContent('[data-p2d-cut-order]').catch(() => null);
  detail.pieces = await page.$eval('[data-p2d-cut-chart]', s => Number(s.dataset.p2dCutPieces)).catch(() => null);
  detail.crossings = await page.$$eval('[data-p2d-cut-crossings] li', l => l.map(e => e.textContent)).catch(() => []);
  const csv = detail.summary ? await csvOf(page, `${c.name}-${viewport.width}.csv`) : '';
  detail.csvHead = csv.split('\n').slice(0, 2);
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  detail.csp = await page.evaluate(() => window.__csp); detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  await page.screenshot({path: join(out, `${c.name}-${viewport.width}.png`), fullPage: false});
  const clean = !detail.console.length && !detail.pageErrors.length && !detail.csp.length && (viewport.width > 400 || !detail.hscroll);
  const shown = /^\d+ samples along /.test(detail.summary ?? '') && /: P[012]: /.test(detail.order ?? '') && detail.pieces >= 1 &&
    /^# cut line from \(/.test(detail.csvHead[0] ?? '') && /^s \(m\),/.test(detail.csvHead[1] ?? '');
  record(`L1 ${c.name}-${viewport.width}`, clean && shown, detail);
  if (c.gaps) record(`L2 gap ${viewport.width}`, / 1 stretch\(es\) outside the body/.test(detail.summary) && detail.pieces === 2, {summary: detail.summary, pieces: detail.pieces});
  if (c.crossing) record(`L3 interface ${viewport.width}`, detail.crossings.length === 1 && detail.crossings[0].startsWith(c.crossing), {crossings: detail.crossings});
  if (c.gaps && viewport.width > 400) {          // L4: two clicks on the map
    await page.click('[data-p2d-cut-clear]'); await settle(page);
    await page.check('[data-p2d-click][value="cut"]');
    await page.$eval('[data-p2d-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
    const box = await page.$eval('[data-p2d-canvas]', cv => { const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
    await page.mouse.click(box.x + box.w * 0.25, box.y + box.h * 0.5); await settle(page);
    const first = await page.textContent('[data-p2d-probe]');
    await page.mouse.click(box.x + box.w * 0.75, box.y + box.h * 0.5); await settle(page, 600);
    const summary = await page.textContent('[data-p2d-cut-summary]').catch(() => null);
    record('L4 two clicks', /^Cut line from \(/.test(first) && /^\d+ samples along /.test(summary ?? ''), {first, summary});
  }
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}])
    for (const c of CASES) await oneCase(browser, viewport, c);
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
