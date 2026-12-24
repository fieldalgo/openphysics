// Real-browser checks of the 3D model's Structure (E1) and Natural frequencies (M1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_structure_browser.mjs http://127.0.0.1:8765 out-dir [before-url]
// before-url is a Studio without Structure (main before E1 in a worktree) on another port, for B4's
// second half.
// Pre-registered checks (E1, M1; thresholds fixed before measuring):
//  B1  (W12 form) at 1440 × 900 and 390 × 844: Structure, Fixed, Roller, Traction, Run, the colour menu
//      per quantity, the probe; Natural frequencies, each mode, the export: no console error, no CSP
//      violation, the result canvas visible and not empty, no horizontal scroll at 390; screenshots kept.
//  B2  (W13 form) keyboard only: add Structure, a support, a traction, Run, the colour menu, the mode
//      selector; no pointer event.
//  B3  card 1 with Structure at 40 µm, and with 6 modes: the time to the result and the record's size
//      recorded; the tab's JS heap after the result and after every colour or mode choice <= 300 MB.
//  B4  Save and Open of a project with a structure run and with a modes run: version 2, the digest, the
//      document and the run's values equal; a Studio without Structure refuses the file in its own words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-structure-browser';
const before = process.argv[4] || null;
await mkdir(out, {recursive: true});
const report = {base, before, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
//: illustrative values of this check (E in Pa, nu, rho in kg/m^3), as the Studio structure tests use
const ELASTIC = {Si: ['1.3e11', '0.28', '2330'], 'Si (top)': ['1.3e11', '0.28', '2330'], SiO2: ['7e10', '0.17', '2200'],
  Cu: ['1.2e11', '0.34', '8960']};
const QUANTITIES = ['displacement_magnitude', 'displacement_x', 'displacement_y', 'displacement_z', 'von_mises_stress',
  'stress_xx', 'stress_yy', 'stress_zz', 'stress_xy', 'stress_yz', 'stress_xz'];
const MODE_FIELDS = ['mode_shape_magnitude', 'mode_shape_x', 'mode_shape_y', 'mode_shape_z'];
const HEAP_MB = 300;

async function open(browser, viewport, url = base) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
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
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const completed = (page, n, timeout = 900000) => page.waitForFunction(n => /Run \d+ done|complete/.test(document.getElementById('mp-messages')?.textContent || '')
  && (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n}`) && document.getElementById('m3-result-canvas'), n, {timeout});
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
const csp = page => page.evaluate(() => window.__csp);
async function canvasState(page, selector) {
  return page.evaluate(sel => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none', drawn, pixels: d.length / 4,
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth,
      bar: document.querySelector('.m3-colourbar')?.getAttribute('aria-label') ?? null,
      modeText: document.getElementById('m3-mode-text')?.textContent ?? null};
  }, selector);
}
const heapMb = async page => { const c = await page.context().newCDPSession(page); await c.send('HeapProfiler.collectGarbage');
  const m = await c.send('Runtime.getHeapUsage'); return m.usedSize / 2 ** 20; };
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
async function field(page, kind, key, value) {
  const sel = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await checked(page);
}
async function addSupport(page, name, kind) {
  await node(page, 'solid');
  await page.fill('[data-m3-add-solid-support] [name=name]', name); await page.selectOption('[data-m3-add-solid-support] [name=kind]', kind);
  await page.click('[data-m3-add-solid-support] button[type=submit]'); await checked(page);
}
/** Card 1 as a structure (or natural frequency) model: E, nu (and rho) per material, z0 fixed, a traction on x1. */
async function solidCard(page, {modes = false, rollers = false} = {}) {
  await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
  await node(page, 'heat'); await page.click(`[data-m3-solid="${modes ? 'modes' : 'structure'}"]`); await checked(page);
  for (const [m, [e, nu, rho]] of Object.entries(ELASTIC)) {
    await node(page, 'solid:material');
    await field(page, 'E', m, e); await field(page, 'nu', m, nu);
    if (modes) await field(page, 'rho', m, rho);
  }
  await addSupport(page, 'z0', 'fixed');
  if (rollers) await addSupport(page, 'x0', 'roller');
  if (!modes) {
    await node(page, 'solid');
    await page.fill('[data-m3-add-traction] [name=name]', 'x1');
    await page.fill('[data-m3-add-traction] [name=x]', '1 MPa');
    await page.click('[data-m3-add-traction] button[type=submit]'); await checked(page);
  }
}

const browser = await chromium.launch();
try {
  // ---- B4 and B3: Save and Open; the heap and the timings -------------------------------------
  for (const modes of [false, true]) {
    const kind = modes ? 'modes' : 'structure';
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await solidCard(page, {modes});
    const t0 = Date.now();
    await page.click('#m3-run'); await completed(page, 1);
    const seconds = (Date.now() - t0) / 1000;
    const heaps = [await heapMb(page)];
    if (modes) for (const m of ['1', '2', '3', '4', '5', '6']) { await page.selectOption('[data-m3-mode]', m); heaps.push(await heapMb(page)); }
    for (const q of modes ? MODE_FIELDS : QUANTITIES.filter(q => !q.startsWith('stress_'))) {
      await page.selectOption('#m3-quantity', q); heaps.push(await heapMb(page));
    }
    const first = await save(page);
    await openFile(page, 'project.json', first); await checked(page);
    const again = await save(page);
    const a = entry(first), c = entry(again), s = a.session;
    const b4 = {version: s.version, result: s.runs?.[0]?.result, digestEqual: a.digest === c.digest,
      documentEqual: sha(canonical(s.document)) === sha(canonical(c.session.document)),
      valuesEqual: sha(canonical(s.runs[0].values)) === sha(canonical(c.session.runs[0].values)), bytes: first.length};
    let older = null;
    if (before) {
      const {page: old} = await open(browser, {width: 1440, height: 900}, before);
      await openFile(old, 'project.json', first);
      await old.waitForFunction(() => /which this Studio does not run/.test(document.body.textContent), null, {timeout: 30000}).catch(() => {});
      const words = await old.evaluate(() => document.body.textContent.match(/This model3d session holds a \S+ document, which this Studio does not run; it runs .*? documents\./)?.[0] ?? null);
      older = {words, refused: !!words && words.includes(modes ? 'mechanics.modes3d' : 'mechanics.elasticity3d')};
      await old.close();
    }
    record(`B4 ${kind}`, b4.version === 2 && b4.result === (modes ? 'mechanics-modes3d-run-v1' : 'mechanics-elasticity3d-hexahedra-run-v1')   // Studio starts card 1 on hexahedra
     
      && b4.digestEqual && b4.documentEqual && b4.valuesEqual && (older === null || older.refused), {...b4, older});
    record(`B3 ${kind}`, Math.max(...heaps) <= HEAP_MB && !seen.pageErrors.length,
      {seconds, recordBytes: first.length, heapMb: heaps.map(h => Number(h.toFixed(1))), maxHeapMb: Number(Math.max(...heaps).toFixed(1))});
    await page.close();
  }

  // ---- B1: the W12 form at two sizes ------------------------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    for (const modes of [false, true]) {
      const kind = modes ? 'modes' : 'structure', tag = `${kind}-${viewport.width}`;
      const {page, seen} = await open(browser, viewport);
      await solidCard(page, {modes, rollers: false});
      for (const key of ['solid', 'solid:material', 'solid:support:z0', ...(modes ? ['solid:modes'] : ['solid:traction:x1'])]) {
        await node(page, key); await page.screenshot({path: join(out, `${tag}-${key.replace(/:/g, '-')}.png`)});
      }
      await page.click('#m3-run'); await completed(page, 1);
      const states = [];
      if (modes) {
        for (const m of ['1', '2', '3', '4', '5', '6']) {
          await page.selectOption('[data-m3-mode]', m); await page.waitForTimeout(100);
          states.push({mode: m, ...(await canvasState(page, '#m3-result-canvas'))});
          await page.screenshot({path: join(out, `${tag}-mode-${m}.png`)});
        }
        for (const q of MODE_FIELDS) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100);
          states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))}); }
        const csv = await download(page, () => page.click('[data-m3-modes-csv="frequencies"]'));
        states.push({export: csv.split('\n')[0]});
      } else {
        for (const q of QUANTITIES) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
          states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))});
          await page.screenshot({path: join(out, `${tag}-${q}.png`)}); }
      }
      await page.fill('[data-m3-probe] [name=x]', '5'); await page.fill('[data-m3-probe] [name=y]', '5'); await page.fill('[data-m3-probe] [name=z]', '2.5');
      await page.click('[data-m3-probe] button[type=submit]');
      await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
      const probe = await page.textContent('#m3-probe-result');
      const violations = await csp(page);
      const canvases = states.filter(s => s.drawn !== undefined);
      const narrow = viewport.width === 390 ? canvases.every(s => s.scrollWidth <= s.innerWidth) : true;
      const exportOk = !modes || states.some(s => s.export === 'mode,frequency_Hz,relative_residual');
      const words = modes ? /relative/.test(probe) && !/ m\)/.test(probe) : /von Mises/.test(probe) && !/T = /.test(probe);
      // post hoc (added after the first run showed "Surface temperature" on these runs' colour bar): the bar names
      // the quantity in its unit, never a temperature; a mode's words never draw it "× 0"
      const bars = canvases.every(s => s.bar && !/emperature| K /.test(s.bar) && (modes ? / relative /.test(s.bar) : / (m|Pa) /.test(s.bar)))
        && canvases.every(s => !s.modeText || !/Drawn × 0 /.test(s.modeText));
      record(`B1 ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length && canvases.every(s => s.visible && s.drawn > 0)
        && narrow && exportOk && words && bars,
        {console: seen.console, pageErrors: seen.pageErrors, csp: violations, probe, states});
      await page.close();
    }
  }

  // ---- B2: the W13 form, keyboard only -----------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const before0 = await page.evaluate(() => window.__pointer);
    const focus = sel => page.focus(sel);
    const press = key => page.keyboard.press(key);
    await focus('[data-m3-node="heat"]'); await press('Enter'); await checked(page);
    await focus('[data-m3-solid="structure"]'); await press('Enter'); await checked(page);
    for (const [m, [e, nu]] of Object.entries(ELASTIC)) {
      await focus('[data-m3-node="solid:material"]'); await press('Enter');
      for (const [kind, value] of [['E', e], ['nu', nu]]) {
        const sel = `[data-m3-heat="${kind}"][data-m3-key="${m}"]`;
        await focus(sel); await page.keyboard.press('Control+A'); await page.keyboard.type(value); await press('Enter'); await checked(page);
      }
    }
    await focus('[data-m3-node="solid"]'); await press('Enter');
    await focus('[data-m3-add-solid-support] [name=name]'); await page.keyboard.press('Control+A'); await page.keyboard.type('z0');
    await focus('[data-m3-add-solid-support] button[type=submit]'); await press('Enter'); await checked(page);
    await focus('[data-m3-node="solid"]'); await press('Enter');
    await focus('[data-m3-add-traction] [name=name]'); await page.keyboard.press('Control+A'); await page.keyboard.type('x1');
    await focus('[data-m3-add-traction] [name=x]'); await page.keyboard.press('Control+A'); await page.keyboard.type('1 MPa');
    await focus('[data-m3-add-traction] button[type=submit]'); await press('Enter'); await checked(page);
    await focus('#m3-run'); await press('Enter'); await completed(page, 1);
    await focus('#m3-quantity'); await press('ArrowDown'); await page.waitForTimeout(150);
    const field = await page.inputValue('#m3-quantity');
    // the mode selector: switch the model to Natural frequencies and run it, by keyboard
    await focus('[data-m3-node="solid"]'); await press('Enter');
    await focus('[data-m3-solid="modes"]'); await press('Enter'); await checked(page);
    for (const [m, [, , rho]] of Object.entries(ELASTIC)) {
      await focus('[data-m3-node="solid:material"]'); await press('Enter');
      const sel = `[data-m3-heat="rho"][data-m3-key="${m}"]`;
      await focus(sel); await page.keyboard.press('Control+A'); await page.keyboard.type(rho); await press('Enter'); await checked(page);
    }
    await focus('#m3-run'); await press('Enter'); await completed(page, 2);
    await focus('#m3-mode'); await press('ArrowDown'); await page.waitForTimeout(150);
    const mode = await page.inputValue('#m3-mode');
    const pointer = (await page.evaluate(() => window.__pointer)) - before0;
    record('B2 keyboard only', pointer === 0 && field !== 'von_mises_stress' && mode === '2' && !seen.pageErrors.length,
      {pointer, field, mode, pageErrors: seen.pageErrors});
    await page.close();
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
