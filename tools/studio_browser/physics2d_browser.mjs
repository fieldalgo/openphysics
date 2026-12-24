// Real-browser checks of Studio's 2D physics page (the flow adapter) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (thresholds fixed before measuring):
//  B   at 1440 × 900: each of the four examples opened, a value edited, run; every field shown and painted; arrows
//      on and off; a streamline placed by pointer and one by keyboard (Enter); zoom in and out; the probe; the
//      boundary table and balance; the convergence history (Navier–Stokes); Save and Open give version 1 and equal
//      digests; no console error or CSP violation.
//  F5  a refusal shown at the row its path names (a viscosity of 0 Pa s).
//  F6  a Navier–Stokes run that does not converge: the engine's words, no new run, the previous run labelled.
//  F7  after an edit every result is labelled out of date; a run of the edited document labels it current.
//  F8  Cancel during a run: "cancelled" within 2 s, no new run, Run available again.
//  K2  the model tree and the view with the keyboard alone (arrows, Home/End, Enter; +/−, arrows, Enter).
//  K3  at 1280 × 800, 1440 × 900 and 390 × 844: no horizontal scroll; the view inside the viewport.
//  C7  the chooser at 1280 × 800 and 1440 × 900 (English and Korean): eight cards (with 3D frames), every icon and
//      title above the viewport's bottom, no horizontal overflow, cards at least 200 px wide, keyboard order = reading order, no
//      description cut or overflowing; each card's icon its own (X12).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. P2D_ONLY=C7 or B runs that
// part alone.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const CASES = [
  {index: 0, name: 'channel-post', select: 'element_size', form: '[data-flow-size]', fill: {element_size: '0.6 mm'}},
  {index: 1, name: 'pipe', select: 'materials.oil', form: '[data-flow-material]', fill: {dynamic_viscosity: '0.2 Pa s'}},
  {index: 2, name: 'cavity', select: 'element_size', form: '[data-flow-size]', fill: {element_size: '0.0625 mm'}},
  {index: 3, name: 'couette', select: 'boundaries.top', form: '[data-flow-boundary]', fill: {c0: '2 mm/s'}},
];

async function openPage(browser, viewport, lang = null) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  // another example over an edited model asks first (physics2d_pending_browser.mjs checks the question): these checks
  // open the next example, so they answer OK
  seen.dialogs = []; page.on('dialog', d => { seen.dialogs.push(d.message()); d.accept(); });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace' + (lang ? `?lang=${lang}` : ''));
  await page.waitForSelector('[data-template="physics2d"]');
  return {page, seen};
}
async function openCard(page) {
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForSelector('[data-p2d-example] option[value="3"]', {state: 'attached', timeout: 30000});
}
/** painted pixels of the view (not the background) */
const painted = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
async function runAndWait(page, timeout = 120000) {
  const before = await page.$$eval('[data-p2d-stale]', e => e.length);
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 500);
  return before;
}
async function edit(page, c) {
  await page.click(`[data-p2d-select="${c.select}"]`);
  await page.waitForSelector(c.form);
  for (const [name, value] of Object.entries(c.fill)) await page.fill(`${c.form} [name="${name}"]`, value);
  await page.click(`${c.form} button[type="submit"]`);
  await settle(page, 800);
}

async function runCase(browser, c) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await openCard(page);
  const detail = {};
  await page.selectOption('[data-p2d-example]', String(c.index));
  await settle(page, 600);
  await edit(page, c);
  detail.estimate = await page.textContent('[data-p2d-estimate]').catch(() => null);
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-canvas]');
  detail.label = await page.textContent('[data-p2d-stale]');
  const fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  detail.fields = {};
  for (const f of fields) {
    await page.selectOption('[data-p2d-field]', f); await settle(page);
    detail.fields[f] = {painted: await painted(page), bar: [await page.textContent('[data-p2d-bar-min]'), await page.textContent('[data-p2d-bar-max]')]};
  }
  const withArrows = await pixels(page);
  await page.uncheck('[data-p2d-arrows]'); await settle(page);
  const without = await pixels(page);
  await page.check('[data-p2d-arrows]'); await settle(page);
  // a probe by pointer at the view's centre (the view scrolled into sight first: the bottom panel covers the pane's foot)
  const box = await page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
  await page.mouse.click(box.x + box.w / 2, box.y + box.h / 2); await settle(page);
  detail.probe = await page.textContent('[data-p2d-probe]');
  // a streamline by pointer, one by keyboard
  await page.check('[data-p2d-click][value="seed"]');
  const box2 = await page.$eval('[data-p2d-canvas]', cv => { cv.scrollIntoView({block: 'center'}); const r = cv.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
  await page.mouse.click(box2.x + box2.w / 2, box2.y + box2.h * 0.42); await settle(page, 400);
  const byPointer = await page.textContent('[data-p2d-probe]');
  await page.focus('[data-p2d-canvas]'); await page.keyboard.press('Enter'); await settle(page, 400);
  const byKey = await page.textContent('[data-p2d-probe]');
  detail.streamlines = {byPointer, byKey, clear: await page.$eval('[data-p2d-clear]', b => !b.disabled)};
  // zoom and pan with the keyboard
  const z0 = await pixels(page);
  await page.focus('[data-p2d-canvas]'); await page.keyboard.press('+'); await settle(page); const z1 = await pixels(page);
  await page.keyboard.press('ArrowLeft'); await settle(page); const z2 = await pixels(page);
  await page.keyboard.press('-'); await page.keyboard.press('0'); await settle(page);
  detail.zoom = {in: z1 !== z0, pan: z2 !== z1};
  detail.boundaries = await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.length);
  detail.balance = await page.textContent('[data-p2d-balance]').catch(() => null);
  detail.history = await page.$('svg.p2d-history') !== null;
  await page.screenshot({path: join(out, `b-${c.name}.png`)});
  // F7: an edit labels the run out of date
  await edit(page, {select: 'element_size', form: '[data-flow-size]', fill: {element_size: c.index === 2 ? '0.05 mm' : '0.7 mm'}});
  const stale = await page.getAttribute('[data-p2d-stale]', 'data-p2d-stale');
  // Save and Open
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-${c.name}.json`);
  await download.saveAs(file);
  const text = await readFile(file, 'utf8');
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 800);
  const [download2] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file2 = join(out, `session-${c.name}-again.json`);
  await download2.saveAs(file2);
  const text2 = await readFile(file2, 'utf8');
  const saved = JSON.parse(text);
  const csp = await page.evaluate(() => window.__csp);
  const ok = Object.values(detail.fields).every(f => f.painted > 1000 && f.bar.every(Boolean)) && withArrows !== without &&
    /=/.test(detail.probe) && /Streamline from .*: [1-9]\d* steps/.test(byPointer) && /Streamline from .*: [1-9]\d* steps/.test(byKey) && byPointer !== byKey && detail.zoom.in &&
    detail.boundaries >= 3 && (c.index === 2 ? detail.history && /no inflow|sum/.test(detail.balance ?? '') : /largest inflow/.test(detail.balance ?? '')) &&
    detail.label === 'Run 1 matches the model' && stale === 'true' &&
    saved.version === 1 && saved.application === 'physics2d' && sha(text) === sha(text2) && saved.runs.length === 1 &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B ${c.name}`, ok, {...detail, stale, digest: sha(text), console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function stateChecks(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await openCard(page);
  // F5: the reader's refusal at the row its path names (the channel as Navier–Stokes: glycerol gives no mass_density)
  await page.selectOption('[data-p2d-example]', '0'); await settle(page, 600);
  await page.selectOption('[data-p2d-type]', 'flow.navier_stokes2d'); await settle(page, 800);
  await page.click('[data-p2d-select="materials.glycerol"]'); await settle(page);
  const refusedAt = await page.$eval('[data-p2d-refused]', e => [e.dataset.p2dRefused, e.textContent]).catch(() => null);
  const setter = await (async () => { await page.click('[data-p2d-select="materials.glycerol"]'); await page.fill('[data-flow-material] [name="dynamic_viscosity"]', '0 Pa s');
    await page.click('[data-flow-material] button[type="submit"]'); await settle(page); return page.textContent('[data-p2d-status]'); })();
  record('F5 refusal at its row', !!refusedAt && refusedAt[0] === 'materials.glycerol' && /mass_density/.test(refusedAt[1]) &&
    /must be above 0/.test(setter ?? ''), {refusedAt, setter});
  await page.selectOption('[data-p2d-example]', '2'); await settle(page, 600);
  // F8: Cancel during a run
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-cancel]:not([hidden])');
  await settle(page, 1500);
  const t0 = Date.now();
  await page.click('[data-p2d-cancel]');
  await page.waitForFunction(() => /cancelled/.test(document.querySelector('[data-p2d-status]')?.textContent ?? '') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout: 10000});
  const took = (Date.now() - t0) / 1000;
  const noRun = await page.$('[data-p2d-stale]') === null;
  record('F8 Cancel', took <= 2 && noRun, {seconds: took, noRun});
  // F7: a run, an edit, the label; a run of the edited document labels it current
  await runAndWait(page, 120000);
  const first = await page.textContent('[data-p2d-stale]');
  await edit(page, {select: 'boundaries.top', form: '[data-flow-boundary]', fill: {c0: '0.12 m/s'}});
  const after = await page.textContent('[data-p2d-stale]');
  await runAndWait(page, 120000);
  const again = await page.textContent('[data-p2d-stale]');
  record('F7 stale label', first === 'Run 1 matches the model' && after === 'Run 1 does not match the model' && again === 'Run 2 matches the model', {first, after, again});
  // F6: not converged (lid 5 m/s): the engine's words at the Type row, no new run, the last run labelled
  await edit(page, {select: 'boundaries.top', form: '[data-flow-boundary]', fill: {c0: '5 m/s'}});
  await runAndWait(page, 180000);
  const words = await page.$eval('[data-p2d-refused]', e => [e.dataset.p2dRefused, e.textContent]).catch(() => null);
  const label = await page.textContent('[data-p2d-stale]');
  record('F6 not converged', !!words && words[0] === 'type' && /does not converge/.test(words[1]) && label === 'Run 2 does not match the model', {words, label});
  // K2: the tree with the keyboard alone
  await page.focus('[data-p2d-select][tabindex="0"]');
  const startRow = await page.evaluate(() => document.activeElement.dataset.p2dSelect);
  await page.keyboard.press('End'); await page.keyboard.press('Enter'); await settle(page);
  const chosen = await page.$eval('[data-p2d-select][aria-selected="true"]', e => e.dataset.p2dSelect);
  await page.keyboard.press('Home'); await page.keyboard.press('ArrowDown'); await page.keyboard.press('Enter'); await settle(page);
  const second = await page.$eval('[data-p2d-select][aria-selected="true"]', e => e.dataset.p2dSelect);
  record('K2 tree keyboard', chosen === 'element_size' && second === 'materials.water', {startRow, chosen, second});
  record('B console (state checks)', !seen.console.length && !seen.pageErrors.length, {console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}

async function widths(browser) {
  for (const [w, h] of [[1280, 800], [1440, 900], [390, 844]]) {
    const {page} = await openPage(browser, {width: w, height: h});
    await openCard(page);
    await page.selectOption('[data-p2d-example]', '0'); await settle(page, 600);
    await runAndWait(page);
    await page.waitForSelector('[data-p2d-canvas]');
    const m = await page.evaluate(() => { const c = document.querySelector('[data-p2d-canvas]').getBoundingClientRect();
      return {scroll: document.documentElement.scrollWidth - document.documentElement.clientWidth, left: c.left, right: c.right, inner: innerWidth}; });
    record(`K3 ${w}x${h}`, m.scroll <= 0 && m.left >= 0 && m.right <= m.inner + 0.5, m);
    await page.screenshot({path: join(out, `k3-${w}.png`)});
    await page.close();
  }
}

async function chooser(browser) {
  for (const lang of ['en', 'ko']) for (const [w, h] of [[1280, 800], [1440, 900]]) {
    const {page} = await openPage(browser, {width: w, height: h}, lang);
    await settle(page, 400);
    const m = await page.evaluate(() => {
      const cards = [...document.querySelectorAll('.cards [data-template]')].map(b => { const r = b.getBoundingClientRect(), t = b.querySelector('strong').getBoundingClientRect(),
        p = b.querySelector('p'), icon = getComputedStyle(b, '::before');
        return {id: b.dataset.template, left: Math.round(r.left), top: Math.round(r.top), width: Math.round(r.width), iconBottom: Math.round(r.top + parseFloat(icon.height)),
          titleBottom: Math.round(t.bottom), description: p.scrollHeight <= p.clientHeight + 1 && p.scrollWidth <= p.clientWidth + 1 && getComputedStyle(p).textOverflow !== 'ellipsis' && getComputedStyle(p).webkitLineClamp === 'none',
          icon: icon.content + '|' + icon.backgroundColor + '|' + icon.color, title: b.querySelector('strong').textContent}; });
      return {cards, scroll: document.documentElement.scrollWidth - document.documentElement.clientWidth, height: innerHeight};
    });
    const reading = [...m.cards].sort((a, b) => a.top - b.top || a.left - b.left).map(c => c.id);
    // Post hoc: a card that takes the keyboard focus is scrolled so that its icon and title lie inside the
    // visible pane (the scrolling element, the bottom panel excluded)
    const tabbed = [], reached = [];
    await page.focus('.cards [data-template]');
    for (let i = 0; i < m.cards.length; i++) {
      await settle(page, 120);
      reached.push(await page.evaluate(() => { const b = document.activeElement, pane = document.querySelector('main').getBoundingClientRect(), r = b.getBoundingClientRect(),
        t = b.querySelector('strong').getBoundingClientRect(); return [b.dataset.template, Math.round(r.top), Math.round(t.bottom), Math.round(pane.top), Math.round(pane.bottom),
        r.top >= pane.top - 0.5 && t.bottom <= pane.bottom + 0.5]; }));
      tabbed.push(reached.at(-1)[0]); await page.keyboard.press('Tab');
    }
    const icons = new Set(m.cards.map(c => c.icon)).size;
    const ok = m.cards.length === 9 && m.cards.every(c => c.iconBottom < m.height && c.titleBottom < m.height && c.width >= 200 && c.description) &&
      m.scroll <= 0 && JSON.stringify(tabbed) === JSON.stringify(reading) && icons === 9;
    record(`C7 ${lang} ${w}x${h}`, ok, {cards: m.cards.map(c => [c.id, c.width, c.iconBottom, c.titleBottom, c.description]), scroll: m.scroll, tabbed, reading, icons,
      korean: lang === 'ko' ? m.cards.map(c => c.title) : undefined});
    record(`C7 ${lang} ${w}x${h} every title reachable in the visible pane`, reached.every(x => x[5]), {reached});
    await page.screenshot({path: join(out, `c7-${lang}-${w}.png`)});
    await page.close();
  }
}

const browser = await chromium.launch();
try {
  // P2D_ONLY=C7 or P2D_ONLY=B runs that part alone (an injection's check)
  const only = process.env.P2D_ONLY;
  if (!only || only === 'C7') await chooser(browser);
  if (!only || only === 'B') for (const c of CASES) await runCase(browser, c);
  if (!only) { await stateChecks(browser); await widths(browser); }
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
