// Real-browser checks of the 3D model's time-dependent study (T1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running, and for
// PX4's second half a Studio from before T1 (for example main 2b101aa in a worktree) on another port:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_transient_browser.mjs http://127.0.0.1:8765 out-dir [http://127.0.0.1:8766]
// Pre-registered checks (Studio 3D physics draft §5; thresholds fixed before measuring):
//  TH9  the time slider of Run 1 (card 1, Time dependent, times 0, 0.1, 0.2, 0.5, 1 ms, the source on
//       0.1–0.5 ms) in 6 states: first, last, middle, after Save and Open of the project, after Recompute,
//       after an edit: the values table's rows equal /api/model3d/runs/{id}/values at that index (the
//       record's values for a run opened from a file), greyed when stale (inputs changed, or a frame
//       the record does not keep): 6 / 6;
//  PX4  (browser half) Save and Open of the project with the run: the session digest, the run's values
//       and its kept frames equal; the Studio before T1 refuses the version 2 session in its own words
//       and the tab is unchanged;
//  PX5  card 1 at 40 µm with 200 times through the page: run time, server RSS and record size
//       recorded; the tab's JS heap after the result and 20 slider moves <= 300 MB (W14's gate);
//  PX6  W12 (1440 × 900 and 390 × 844) for the new nodes and views: the Study page, the Heat capacity
//       page, the run page with the slider and the result: no console error, no CSP violation, the
//       result canvas visible and not empty, no horizontal scroll at 390; screenshots kept. W13
//       keyboard only: Time dependent, the times, the slider moved by keys, with no pointer event.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {createHash} from 'node:crypto';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-transient-browser';
const before = process.argv[4] || null;
await mkdir(out, {recursive: true});
const report = {base, before, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
const CAPACITY = {Si: '1.66e6', 'Si (top)': '1.66e6', SiO2: '1.75e6', Cu: '3.45e6'};

async function open(browser, viewport, url = base) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], runs: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => { if (r.request().method() === 'POST' && new URL(r.url()).pathname === '/api/model3d/run') { const id = (await r.json().catch(() => ({}))).run; if (id) seen.runs.push(id); } });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
    window.__pointer = 0;
    for (const type of ['pointerdown', 'pointerup', 'mousedown', 'mouseup', 'click', 'wheel', 'touchstart'])
      document.addEventListener(type, e => { if (e.isTrusted && (type !== 'click' || e.detail > 0)) window.__pointer++; }, true);
  });
  await page.goto(url + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 60000});
const completed = (page, n, timeout = 300000) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout});
const csp = page => page.evaluate(() => window.__csp);
async function canvasState(page, selector) {
  return page.evaluate(sel => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none', drawn, pixels: d.length / 4,
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth};
  }, selector);
}
async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  const asked = await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false);
  if (asked) await page.click('#save-name-download');
  return readFile(await (await done).path(), 'utf8');
}
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const entry = text => JSON.parse(text).models.find(m => m.kind === 'model3d');
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);

/** Card 1 as a time-dependent model: heat capacities, the times and the source window. */
async function transientCard(page, {times = '0, 0.1 ms, 0.2 ms, 0.5 ms, 1 ms', window = ['0.1 ms', '0.5 ms'], range = null} = {}) {
  await page.click('[data-model3d-card]'); await checked(page);
  await node(page, 'study'); await page.click('[data-m3-study="transient"]'); await checked(page);
  for (const [m, c] of Object.entries(CAPACITY)) {
    await node(page, 'heat:c');
    const field = `[data-m3-heat="c"][data-m3-key="${m}"]`;
    await page.fill(field, c); await page.press(field, 'Enter'); await checked(page);
  }
  await node(page, 'study');
  if (range) { await page.fill('[data-m3-times] [name=start]', range[0]); await page.fill('[data-m3-times] [name=stop]', range[1]); await page.fill('[data-m3-times] [name=steps]', range[2]); }
  else await page.fill('[data-m3-times] [name=list]', times);
  await page.click('[data-m3-times] button[type=submit]'); await checked(page);
  if (window) {
    await node(page, 'heat:source:Si (top)');
    await page.check('[data-m3-window] [value=window]');
    await page.fill('[data-m3-window] [name=on]', window[0]); await page.fill('[data-m3-window] [name=off]', window[1]);
    await page.click('[data-m3-window] button[type=submit]'); await checked(page);
  }
}
// the run page's values rows, and the rows /values (or the record) gives at the slider's index
async function rowsState(page, liveId) {
  return page.evaluate(async id => {
    const slider = document.getElementById('m3-time-slider'), i = +slider.value;
    const shown = [...document.querySelectorAll('#m3-values tr')].map(r => [r.querySelector('th').textContent, r.querySelector('td').textContent]);
    const TM = await import('/workspace-assets/workspace-model3d-time.mjs');
    const values = id ? await (await fetch(`/api/model3d/runs/${id}/values`)).json() : null;
    return {index: i, shown, values, stale: !!document.querySelector('#m3-time.stale'), frameWhy: document.getElementById('m3-frame-why')?.textContent || '',
      why: document.getElementById('m3-time-why')?.textContent || '', expected: values ? TM.valuesRowsAt(values, i, 'um', 1e-6) : null,
      tmax: values ? values.maximum_temperature.values[i] : null};
  }, liveId);
}
async function slide(page, key, times = 1) {
  await page.focus('#m3-time-slider');
  for (let k = 0; k < times; k++) await page.keyboard.press(key);
  await page.waitForTimeout(300);
}

const browser = await chromium.launch();
try {
  // ---- TH9 and PX4 --------------------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await transientCard(page);
    await page.click('#m3-run'); await completed(page, 1);
    const id = seen.runs.at(-1), states = {};
    const same = s => JSON.stringify(s.shown) === JSON.stringify(s.expected) && s.shown[1][1].startsWith(`${Number(s.tmax.toPrecision(6))} K`);
    await slide(page, 'Home'); states.first = await rowsState(page, id);
    await slide(page, 'End'); states.last = await rowsState(page, id);
    await slide(page, 'Home'); await slide(page, 'ArrowRight', 2); states.middle = await rowsState(page, id);
    // Save and Open: the run is the file's (no server run); a frame the record does not keep is greyed
    const first = await save(page);
    await openFile(page, 'project.json', first); await checked(page);
    await node(page, 'run:1');
    await slide(page, 'Home'); await slide(page, 'ArrowRight', 1);
    const opened = await rowsState(page, null);
    const rec = entry(first).session.runs[0];
    opened.expected = await page.evaluate(async ({values, i}) => (await import('/workspace-assets/workspace-model3d-time.mjs')).valuesRowsAt(values, i, 'um', 1e-6), {values: rec.values, i: opened.index});
    opened.tmax = rec.values.maximum_temperature.values[opened.index];
    states.afterOpen = opened;
    // Recompute: the server holds the run again, so every time shows; the inputs are the run's (not stale)
    await page.click('[data-m3-run-act="recompute"]'); await completed(page, 1);
    await node(page, 'run:1'); await slide(page, 'Home'); await slide(page, 'ArrowRight', 1);
    states.afterRecompute = await rowsState(page, seen.runs.at(-1));
    // an edit: Cu's heat capacity; the run page is greyed (stale) and keeps the run's values
    await node(page, 'heat:c');
    await page.fill('[data-m3-heat="c"][data-m3-key="Cu"]', '3.4e6'); await page.press('[data-m3-heat="c"][data-m3-key="Cu"]', 'Enter'); await checked(page);
    await node(page, 'run:1'); await slide(page, 'Home'); await slide(page, 'ArrowRight', 2);
    states.afterEdit = await rowsState(page, seen.runs.at(-1));
    // greyed: stale (the model's inputs differ from the run's) or, for a run from a file, a frame it does not keep
    const expected = {first: [0, false], last: [4, false], middle: [2, false], afterOpen: [1, true], afterRecompute: [1, false], afterEdit: [2, true]};
    const results = Object.fromEntries(Object.entries(states).map(([k, s]) => {
      const greyed = k === 'afterOpen' ? s.frameWhy === 'Recompute this run to show t = 0.1 ms.' : s.stale;
      return [k, {index: s.index, rowsEqual: same(s), greyed, ok: same(s) && s.index === expected[k][0] && greyed === expected[k][1]}];
    }));
    const matched = Object.values(results).filter(r => r.ok).length;
    record('TH9', matched === 6 && !seen.pageErrors.length, {matched, of: 6, results, pageErrors: seen.pageErrors});

    // PX4: Save and Open give the same session; the run's values and kept frames are kept
    const second = await save(page);
    const a = entry(first), s = a.session;
    const runOf = r => ({values: sha(canonical(r.values)), frames: r.frames, map: sha(r.surface?.temperature || '')});
    await openFile(page, 'project.json', first); await checked(page);
    const third = await save(page);
    const c = entry(third);
    const px4 = {version: s.version, result: s.runs[0].result, frames: s.runs[0].frames,
      digestEqual: a.digest === c.digest, runEqual: JSON.stringify(runOf(s.runs[0])) === JSON.stringify(runOf(c.session.runs[0])),
      documentEqual: sha(canonical(s.document)) === sha(canonical(c.session.document)), recomputedSaved: entry(second).session.runs.length};
    let older = null;
    if (before) {
      const {page: old, seen: oldSeen} = await open(browser, {width: 1440, height: 900}, before);
      const tab = () => old.evaluate(() => ({title: document.title, main: document.querySelector('main')?.innerHTML.length ?? null,
        status: document.getElementById('file-status')?.textContent || ''}));
      const was = await tab();
      await openFile(old, 'project.json', first);
      await old.waitForFunction(() => /newer than this Studio reads/.test(document.body.textContent), null, {timeout: 30000}).catch(() => {});
      const words = await old.evaluate(() => [...document.querySelectorAll('#file-status, #mp-messages, [role=alert], .notice')].map(e => e.textContent).join(' | '));
      const now = await tab();
      older = {words, tabUnchanged: was.title === now.title && was.main === now.main, pageErrors: oldSeen.pageErrors};
      await old.close();
    }
    const px4ok = px4.version === 2 && px4.digestEqual && px4.runEqual && px4.documentEqual && px4.result === 'thermal-transient3d-run-v1'
      && (!older || (/This model3d session is version 2, newer than this Studio reads \(version 1\)\. Open it in a newer Studio\./.test(older.words) && older.tabUnchanged));
    record('PX4 browser', px4ok, {...px4, older});
    await page.close();
  }

  // ---- PX6: W12 at both sizes, W13 keyboard only -------------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `${viewport.width}x${viewport.height}`;
    const {page, seen} = await open(browser, viewport);
    await transientCard(page);
    await node(page, 'study'); await page.screenshot({path: join(out, `px6-study-${tag}.png`), fullPage: true});
    await node(page, 'heat:c'); await page.screenshot({path: join(out, `px6-capacity-${tag}.png`), fullPage: true});
    await page.click('#m3-run'); await completed(page, 1);
    await page.waitForTimeout(300);
    const state = await canvasState(page, '#m3-result-canvas');
    await page.screenshot({path: join(out, `px6-run-${tag}.png`), fullPage: true});
    const c = await csp(page);
    const ok = !seen.console.length && !seen.pageErrors.length && !c.length && state.visible && state.drawn > 0.02 * state.pixels
      && !!(await page.$('#m3-time-slider')) && !!(await page.$('#m3-graph-tmax svg')) && (viewport.width !== 390 || state.scrollWidth <= state.innerWidth);
    record(`PX6 W12 ${tag}`, ok, {canvas: state, console: seen.console, pageErrors: seen.pageErrors, csp: c});
    await page.close();
  }
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await page.focus('[data-model3d-card]'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('[data-m3-node="study"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-study="transient"]'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('[data-m3-times] [name=list]'); await page.keyboard.type('0, 1 s, 2 s'); await page.keyboard.press('Enter'); await checked(page);
    for (const [m, cap] of Object.entries(CAPACITY)) {
      await page.focus('[data-m3-node="heat:c"]'); await page.keyboard.press('Enter');
      await page.focus(`[data-m3-heat="c"][data-m3-key="${m}"]`); await page.keyboard.press('Control+A'); await page.keyboard.type(cap); await page.keyboard.press('Enter'); await checked(page);
    }
    await page.focus('#m3-run'); await page.keyboard.press('Enter'); await completed(page, 1);
    await slide(page, 'Home'); const at = await page.evaluate(() => document.getElementById('m3-time-label')?.textContent);
    const pointer = await page.evaluate(() => window.__pointer);
    record('PX6 W13', pointer === 0 && at === 't = 0 s (1 of 3)' && !seen.pageErrors.length, {pointer, label: at, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX5: card 1 at 40 µm with 200 times --------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await transientCard(page, {window: null, range: ['0', '10 s', '199']});
    const t0 = Date.now();
    await page.click('#m3-run'); await completed(page, 1, 900000);
    const runMs = Date.now() - t0;
    for (let k = 0; k < 20; k++) await slide(page, k % 2 ? 'ArrowRight' : 'PageDown');
    const cdp = await page.context().newCDPSession(page);
    await cdp.send('HeapProfiler.collectGarbage');
    const {usedSize} = await cdp.send('Runtime.getHeapUsage');
    const id = seen.runs.at(-1);
    const sizes = await page.evaluate(async id => ({record: (await (await fetch(`/api/model3d/runs/${id}/record?maps=kept`)).text()).length,
      values: (await (await fetch(`/api/model3d/runs/${id}/values`)).text()).length}), id);
    const heapMb = usedSize / 2 ** 20;
    record('PX5', heapMb <= 300 && !seen.pageErrors.length, {runToResultMs: runMs, heapMb: Number(heapMb.toFixed(1)), recordBytes: sizes.record,
      valuesBytes: sizes.values, renderer: 'SwiftShader (headless Chromium)', note: 'server RSS is recorded by the caller (ps)'});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
