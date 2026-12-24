// Real-browser checks of the large-displacement path on Studio's 3D frames page (mechanics.frame_large_displacement3d).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/frame_path_browser.mjs http://127.0.0.1:8765 out-dir
// Registered checks (before the page was built), at 1440 × 900 and 390 × 844:
//  P1 run       Lee's frame (the shipped example) opened and run: progress shown while it runs (a state and its λ), then
//               the path complete, the state slider over every state with each state's own number, the curve drawn with
//               its unstable stretch and two critical points, the deformed state drawn (a drawn canvas) with "parts drawn
//               straight", the part end rows in their own axes, the probe at a drawn node reading its displacement at
//               the state shown; no console error or CSP violation; at 390 × 844 no
//               horizontal scroll and the view inside it.
//  P2 stability the slider at states 31, 32, 77 and 78: stable, unstable, unstable, stable; the end state stable.
//  P3 stopped   Lee by 0.5, 1, 1.5, 1.8, 2 opened from a file and run: "stopped at λ = 1.800 (state 4)", never complete,
//               five states on the slider; the message reads "Run 1 stopped", never "complete".
//  P4 keyboard  the slider moved with the arrow keys alone: the state line follows and is announced (aria-live).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'frame-path-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const LEE = 'frame_lee_large_displacement';

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="frames"]');
  await page.click('[data-template="frames"]');
  await page.waitForSelector('[data-frame-run]', {timeout: 120000});
  await page.waitForSelector('[data-frame-example] option[value="4"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
const drawnPixels = page => page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const settle = page => page.waitForTimeout(300);
const stateText = page => page.textContent('[data-frame-state-line]');
async function setState(page, k) {
  await page.$eval('[data-frame-state]', (el, v) => { el.value = String(v); el.dispatchEvent(new Event('input', {bubbles: true})); }, k);
  await settle(page);
}
/** progress lines seen while the run runs */
async function runWatching(page, doneSelector) {
  const seen = new Set();
  await page.click('[data-frame-run]');
  const end = Date.now() + 180000;
  while (Date.now() < end) {
    const p = await page.$('[data-frame-progress]');
    if (p) seen.add(await p.textContent());
    if (await page.$(doneSelector)) break;
    await page.waitForTimeout(100);
  }
  await page.waitForSelector(doneSelector, {timeout: 5000});
  return [...seen];
}

async function lee(browser, viewport) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport};
  await page.selectOption('[data-frame-example]', '4');
  await page.waitForSelector('[data-frame-canvas]', {timeout: 120000}); await page.waitForTimeout(800);
  detail.estimate = await page.textContent('[data-frame-estimate]').catch(() => null);
  detail.progress = await runWatching(page, '[data-frame-path-status]');
  await page.waitForTimeout(500);
  detail.status = await page.textContent('[data-frame-path-status]');
  detail.slider = await page.$eval('[data-frame-state]', el => ({min: el.min, max: el.max, value: el.value}));
  detail.drawn = await drawnPixels(page);
  await page.$eval('[data-frame-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
  const spot = await page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
    const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data, r = cv.getBoundingClientRect();
    let best = null; for (let y = 0; y < c.height; y += 2) for (let x = 0; x < c.width; x += 2) { const i = 4 * (y * c.width + x);
      if (d[i + 2] > d[i] + 80 && d[i + 2] > d[i + 1] + 30) { const q = (x - c.width / 2) ** 2 + (y - c.height / 2) ** 2;     // a blue node pixel
        if (!best || q < best.q) best = {q, x: r.left + x * r.width / c.width, y: r.top + y * r.height / c.height}; } }
    return best; });
  if (spot) { await page.mouse.move(spot.x, spot.y); await settle(page); }
  detail.probe = await page.textContent('[data-frame-probe]');
  detail.scaleLabel = await page.textContent('[data-frame-scale-label]');
  detail.unstableSegments = await page.$$eval('[data-frame-curve] [data-unstable]', x => x.length);
  detail.critical = await page.$$eval('[data-frame-critical-row]', x => x.map(e => e.textContent));
  detail.partRows = await page.$$eval('[data-frame-part-rows] tr', rs => rs.length - 1);
  detail.partAxes = await page.$eval('[data-frame-part-rows] tr:nth-child(2) td:last-child', td => td.textContent);
  detail.stability = {};
  for (const k of [31, 32, 77, 78]) { await setState(page, k); detail.stability[k] = await stateText(page); }
  detail.end = await page.textContent('[data-frame-end-state]');
  detail.canvasInside = await page.$eval('[data-frame-canvas]', cv => { const r = cv.getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth + 0.5; });
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  await page.screenshot({path: join(out, `lee-${viewport.width}.png`), fullPage: false});
  // P4: the keyboard alone
  await setState(page, 10);
  await page.focus('[data-frame-state]');
  await page.keyboard.press('ArrowRight'); await settle(page);
  await page.keyboard.press('ArrowRight'); await settle(page);
  detail.keyboard = {line: await stateText(page), live: await page.$eval('[data-frame-state-line]', el => el.getAttribute('aria-live')),
    focused: await page.evaluate(() => document.activeElement?.hasAttribute('data-frame-state'))};
  detail.csp = await page.evaluate(() => window.__csp);
  detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  const clean = !detail.console.length && !detail.pageErrors.length && !detail.csp.length;
  const ok = clean && /^The path is complete: 105 states/.test(detail.status) && detail.slider.min === '0' && detail.slider.max === '104' &&
    detail.slider.value === '104' && detail.drawn > 500 && /parts drawn straight/i.test(detail.scaleLabel) && detail.unstableSegments === 45 &&
    detail.critical.length === 2 && /between states 31 and 32/.test(detail.critical[0]) && /between states 77 and 78/.test(detail.critical[1]) &&
    detail.partRows >= 2 && /^axes x̂ \[/.test(detail.partAxes) && /, state 104: u = \[.*\] m$/.test(detail.probe) && detail.progress.some(t => /^Solving: state \d+, λ = /.test(t)) &&
    (viewport.width > 400 || (!detail.hscroll && detail.canvasInside));
  record(`P1 run lee-${viewport.width}`, ok, detail);
  const st = detail.stability;
  record(`P2 stability lee-${viewport.width}`, / · stable$/.test(st[31]) && / · unstable \(1 /.test(st[32]) && / · unstable \(1 /.test(st[77]) &&
    / · stable$/.test(st[78]) && /^State 31 of 104 · λ = /.test(st[31]) && /End state: stable/.test(detail.end), {stability: st, end: detail.end});
  record(`P4 keyboard lee-${viewport.width}`, /^State 12 of 104 · /.test(detail.keyboard.line) && detail.keyboard.live === 'polite' && detail.keyboard.focused,
    detail.keyboard);
  await page.close();
}

async function stopped(browser, viewport) {
  const {page, seen} = await openPage(browser, viewport);
  const doc = JSON.parse(await readFile(`examples/simcase/${LEE}.json`, 'utf8'));
  doc.physics.frame.path = {control: 'load', load_factors: [0.5, 1, 1.5, 1.8, 2]};
  await page.setInputFiles('[data-frame-file]', {name: 'lee-past-limit.json', mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc, null, 2) + '\n')});
  await page.waitForSelector('[data-frame-canvas]', {timeout: 120000}); await page.waitForTimeout(800);
  await runWatching(page, '[data-frame-path-status]');
  await page.waitForTimeout(300);
  const detail = {viewport, status: await page.textContent('[data-frame-path-status]'),
    red: await page.$eval('[data-frame-path-status]', el => el.classList.contains('m3-refused')),
    slider: await page.$eval('[data-frame-state]', el => ({min: el.min, max: el.max})), console: seen.console, pageErrors: seen.pageErrors,
    message: await page.evaluate(() => document.querySelector('[data-frame-status]')?.textContent ?? document.getElementById('file-status')?.textContent ?? '')};
  await page.screenshot({path: join(out, `stopped-${viewport.width}.png`), fullPage: false});
  record(`P3 stopped-${viewport.width}`, /^The path stopped at λ = 1\.800 \(state 4\) on its way to λ = 2\.000: /.test(detail.status) &&
    / it is not complete\.$/.test(detail.status) && !/path is complete/.test(detail.status) && detail.red && detail.slider.max === '4' &&
    /^Run 1 stopped: /.test(detail.message) && !/complete:/.test(detail.message) && !detail.console.length && !detail.pageErrors.length, detail);
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    await lee(browser, viewport);
    await stopped(browser, viewport);
  }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
