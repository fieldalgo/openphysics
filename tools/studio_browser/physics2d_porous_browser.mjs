// Real-browser checks of Studio's 2D physics page with the porous-media adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_porous_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-22), each at 1440 × 900 and 390 × 844:
//  B4  the sheet-pile seepage opened from the Problem types menu, the upstream pressure edited through its row, run:
//      the run labelled current; the pore pressure the default field and every field painted with its colour bar;
//      the per-triangle arrows on and off; the probe reads p in Pa and q; a streamline from a seed in the ground;
//      the boundary table (upstream, downstream) in m²/s; the flow balance line; Save and Open give a version 1
//      session holding the run; no horizontal scroll; no console error or CSP violation.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-porous-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];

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
  await page.waitForSelector('[data-p2d-example] option[value="5"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
async function openType(page, type, words) {
  await page.selectOption('[data-p2d-type]', type);
  await page.waitForFunction(w => document.getElementById('view-detail')?.textContent.includes(w), words, {timeout: 10000});
  await settle(page, 600);
}
const painted = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
async function runAndWait(page, timeout = 180000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
}
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);
const canvasBox = page => page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });

async function b4(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'flow.darcy2d', 'Darcy flow (steady)');
  await page.click('[data-p2d-select="boundaries.upstream"]');
  await page.waitForSelector('[data-pm-boundary]');
  await page.fill('[data-pm-boundary] [name="value"]', '30 kPa');
  await page.click('[data-pm-boundary] button[type="submit"]'); await settle(page, 800);
  const edited = await page.textContent('[data-p2d-select="boundaries.upstream"]');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  const d = {edited, label: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value), fields: {}};
  for (const f of await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value))) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    d.fields[f] = {painted: await painted(page), bar: [await page.textContent('[data-p2d-bar-min]'), await page.textContent('[data-p2d-bar-max]')]};
  }
  await page.selectOption('[data-p2d-field]', 'pore_pressure'); await settle(page);
  const withArrows = await pixels(page);
  await page.uncheck('[data-p2d-arrows]'); await settle(page);
  const without = await pixels(page);
  await page.check('[data-p2d-arrows]'); await settle(page);
  let box = await canvasBox(page);
  await page.mouse.click(box.x + box.w * 0.3, box.y + box.h * 0.5); await settle(page);
  d.probe = await page.textContent('[data-p2d-probe]');
  await page.check('[data-p2d-click][value="seed"]');
  box = await canvasBox(page);
  await page.mouse.click(box.x + box.w * 0.3, box.y + box.h * 0.5); await settle(page, 400);
  d.streamline = await page.textContent('[data-p2d-probe]');
  d.boundaries = await page.$$eval('[data-p2d-boundaries] tbody tr th', rs => rs.map(r => r.textContent));
  d.head = await page.$$eval('[data-p2d-boundaries] thead th', rs => rs.map(r => r.textContent));
  d.balance = await page.textContent('[data-p2d-balance]').catch(() => null);
  d.values = await page.$$eval('[data-p2d-values] th', rs => rs.map(r => r.textContent));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b4-${v.name}.png`), fullPage: true});
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-b4-${v.name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  d.reopened = await page.textContent('[data-p2d-stale]');
  const csp = await page.evaluate(() => window.__csp);
  const ok = /Pore pressure 30 kPa/.test(d.edited) && d.label === 'Run 1 matches the model' && d.field === 'pore_pressure' &&
    Object.keys(d.fields).length === 4 && Object.values(d.fields).every(f => f.painted > 1000 && f.bar.every(Boolean)) &&
    withArrows !== without && /^p = [-\d.e+]+ Pa; q = \(/.test(d.probe) && /Streamline from .*: [1-9]\d* steps/.test(d.streamline) &&
    d.boundaries.join() === 'upstream,downstream' && d.head.some(h => /m²\/s/.test(h)) &&
    /^Balance: sum of the outward flow rates .* m²\/s; .* of the largest inflow/.test(d.balance ?? '') &&
    d.values.includes('Balance residual (engine)') && d.noScroll &&
    saved.version === 1 && saved.runs.length === 1 && saved.runs[0].adapter === 'porous2d' && d.reopened === 'Run 1 matches the model' &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B4 sheet pile ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) await b4(browser, v);
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
