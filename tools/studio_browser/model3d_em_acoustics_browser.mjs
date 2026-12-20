// Real-browser checks of the 3D model's electromagnetic and acoustic kinds (W1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_em_acoustics_browser.mjs http://127.0.0.1:8765 out-dir [before-url]
// before-url is a Studio of the previous release (without these kinds) on another port, for B4's second half.
// Pre-registered checks (W1; thresholds fixed before measuring):
//  B1  at 1440 × 900 and 390 × 844, for the four documents of the route tests (a driven slab guide, induction
//      heating, an acoustic duct at three frequencies, acoustic box modes): open the start document, set one key per
//      kind on screen, Run, every colour quantity and every menu entry, the probe. Pass: no console error, no CSP
//      violation, a drawn canvas, no horizontal scroll at 390, the colour bar's unit (V/m, degrees, T, W/m³, K,
//      Pa, dB); and the saved document is the route tests' document.
//  B2  Im εr < 0 and a coil whose inner radius is not below its outer radius are refused on screen in the setter's
//      words; a coil through the conductor is refused in the engine's words.
//  B3  the tab's JS heap after each result and every choice <= 300 MB.
//  B4  Save and Open: version 2, equal digests; a Studio without these kinds refuses each file in its own words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-em-acoustics-browser';
const before = process.argv[4] || null;
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const EXAMPLES = join(ROOT, 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, before, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
const HEAP_MB = 300;
const DOCUMENTS = JSON.parse(await readFile(join(ROOT, 'tests', 'simcase', 'studio_session_fixtures', 'model3d-em-acoustics-documents.json'), 'utf8'));
const example = async name => JSON.parse(await readFile(join(EXAMPLES, `${name}.json`), 'utf8'));
const CASES = {
  driven: {start: async () => { const d = await example('em_driven3d_dielectric_slab'); delete d.physics; delete d.materials; return d; },
    record: 'em-driven3d-run-v1', bars: {electric_field_magnitude: / V\/m /, electric_field_phase_y: / degrees /}},
  induction: {start: () => example('induction_rod_in_solenoid'), record: 'em-induction-heating3d-run-v1',
    bars: {temperature: / K /, magnetic_flux_density_magnitude: / T /, loss_density: / W\/m³ /, heat_flux_magnitude: / W\/m² /}},
  pressure: {start: () => example('acoustic_duct'), record: 'acoustics-pressure3d-run-v1',
    bars: {acoustic_pressure_magnitude: / Pa /, acoustic_pressure_phase: / degrees /, sound_pressure_level: / dB /}},
  modes: {start: () => example('acoustic_box_modes'), record: 'acoustics-modes3d-run-v1', bars: {acoustic_pressure: / Pa /}},
};
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: doc.physics ? 2 : 1, application: 'model3d', document: doc});

async function open(browser, viewport, url = base) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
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
      why: document.getElementById('m3-frame-why')?.textContent ?? null};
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
const quantities = page => page.$$eval('#m3-quantity option', o => o.map(x => x.value));
const entries = page => page.$$eval('#m3-mode option', o => o.map(x => x.value)).catch(() => []);
async function field(page, kind, key, value) {
  const sel = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await checked(page);
}
const noteOf = (page, kind, key) => page.evaluate(([k, y]) => {
  const input = document.querySelector(`[data-m3-heat="${k}"][data-m3-key="${y}"]`);
  return input ? document.getElementById(`${input.id}-note`)?.textContent ?? '' : null; }, [kind, key]);
async function submit(page, form, values) {
  for (const [name, value] of Object.entries(values)) {
    const sel = `${form} [name=${name}]`;
    if (await page.$eval(sel, e => e.tagName) === 'SELECT') await page.selectOption(sel, value); else await page.fill(sel, value);
  }
  await page.click(`${form} button[type=submit]`); await checked(page);
}

/** The start document opened, then the case's keys set on screen, as a person would. */
async function setOnScreen(page, kind) {
  await openFile(page, `${kind}.json`, sessionText(await CASES[kind].start())); await checked(page);
  if (kind === 'driven') {
    await node(page, 'heat'); await page.click('[data-m3-wave="em.driven3d"]'); await checked(page);
    await field(page, 'wp', 'ports', 'port_in, port_out');
    await field(page, 'wo', 'order', '2');
    await node(page, 'wave:material'); await field(page, 'weps', 'dielectric', '2.2 + 0.02i');
  } else if (kind === 'induction') {
    await node(page, 'wave:coil:solenoid'); await field(page, 'wcoil', 'solenoid:current', '12 A');
    await node(page, 'wave');
    await submit(page, '[data-m3-wave-convection]', {name: 'domain.z1', h: '10 W/(m^2 K)', ambient: '300 K'});
  } else if (kind === 'pressure') {
    await node(page, 'wave'); await field(page, 'wf', 'frequency', '200, 300, 343 Hz');
  } else {
    await node(page, 'wave'); await field(page, 'wmc', 'count', '6');
    await submit(page, '[data-m3-wave-bc]', {key: 'prescribed_acoustic_pressure', name: 'z1', value: '0 Pa'});
  }
}

const browser = await chromium.launch();
try {
  // ---- B4 and B3 --------------------------------------------------------------------------------
  for (const kind of Object.keys(CASES)) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await setOnScreen(page, kind);
    const t0 = Date.now();
    await page.click('#m3-run'); await completed(page, 1);
    const seconds = (Date.now() - t0) / 1000;
    const heaps = [await heapMb(page)];
    for (const e of await entries(page)) {
      await page.selectOption('#m3-mode', e); await page.waitForTimeout(100);
      for (const q of await quantities(page)) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100); heaps.push(await heapMb(page)); }
    }
    for (const q of await quantities(page)) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100); heaps.push(await heapMb(page)); }
    const first = await save(page);
    await openFile(page, 'project.json', first); await checked(page);
    const again = await save(page);
    const a = entry(first), c = entry(again), s = a.session;
    const b4 = {version: s.version, result: s.runs?.[0]?.result, digestEqual: a.digest === c.digest,
      documentEqual: sha(canonical(s.document)) === sha(canonical(c.session.document)),
      sameAsRouteTests: canonical(s.document) === canonical(DOCUMENTS[kind]),
      valuesEqual: sha(canonical(s.runs[0].values)) === sha(canonical(c.session.runs[0].values)), bytes: first.length};
    let older = null;
    if (before) {
      const {page: old} = await open(browser, {width: 1440, height: 900}, before);
      await openFile(old, 'project.json', first);
      await old.waitForTimeout(3000);
      const words = await old.evaluate(() => document.body.textContent.match(/This model3d session holds a [a-z0-9._]+ document, which this Studio does not run[^.]*\./)?.[0] ?? null);
      older = {words, refused: !!words};
      await old.close();
    }
    record(`B4 ${kind}`, b4.version === 2 && b4.result === CASES[kind].record && b4.digestEqual && b4.documentEqual && b4.valuesEqual
      && b4.sameAsRouteTests && (older === null || older.refused), {...b4, older});
    record(`B3 ${kind}`, Math.max(...heaps) <= HEAP_MB && !seen.pageErrors.length,
      {seconds, recordBytes: first.length, maxHeapMb: Number(Math.max(...heaps).toFixed(1)), pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- B1 -----------------------------------------------------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    for (const kind of Object.keys(CASES)) {
      const tag = `${kind}-${viewport.width}`;
      const {page, seen} = await open(browser, viewport);
      await setOnScreen(page, kind);
      await node(page, 'wave');
      await page.screenshot({path: join(out, `${tag}-setup.png`)});
      await page.click('#m3-run'); await completed(page, 1);
      const states = [];
      const menu = await entries(page);
      for (const e of menu.length ? menu : [null]) {
        if (e !== null) { await page.selectOption('#m3-mode', e); await page.waitForTimeout(150); }
        for (const q of await quantities(page)) {
          await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
          states.push({field: q, entry: e, ...(await canvasState(page, '#m3-result-canvas'))});
          if (e === null || e === menu[menu.length - 1]) await page.screenshot({path: join(out, `${tag}-${e ?? 0}-${q}.png`)});
        }
      }
      const pick = {driven: ['10', '5', '20'], induction: ['0.5', '0.5', '0.25'], pressure: ['100', '75', '500'], modes: ['250', '200', '150']}[kind];
      for (const [k, a] of ['x', 'y', 'z'].entries()) await page.fill(`[data-m3-probe] [name=${a}]`, pick[k]);
      await page.click('[data-m3-probe] button[type=submit]');
      await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
      const probe = await page.textContent('#m3-probe-result');
      const violations = await csp(page);
      const narrow = viewport.width === 390 ? states.every(s => s.scrollWidth <= s.innerWidth) : true;
      const bars = Object.entries(CASES[kind].bars).every(([q, re]) => states.filter(s => s.field === q).every(s => s.bar && re.test(s.bar)));
      const probeOk = {driven: /\|E\| = /, induction: /T = .* K, \|B\| = /, pressure: /p = .*Pa \(\|p\| = /, modes: /p = .* Pa at /}[kind].test(probe);
      record(`B1 ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length && states.every(s => s.visible && s.drawn > 0)
        && narrow && bars && probeOk, {console: seen.console, pageErrors: seen.pageErrors, csp: violations, probe, entries: menu.length,
        bars: states.map(s => s.bar).slice(0, 6), states: states.length});
      await page.close();
    }
  }

  // ---- B2 -----------------------------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'driven.json', sessionText(DOCUMENTS.driven)); await checked(page);
    await node(page, 'wave:material');
    const sel = '[data-m3-heat="weps"][data-m3-key="dielectric"]';
    await page.fill(sel, '2.2 - 0.02i'); await page.press(sel, 'Enter'); await page.waitForTimeout(300);
    const note = await noteOf(page, 'weps', 'dielectric');
    await page.screenshot({path: join(out, 'refusal-gain.png')});
    record('B2 Im εr < 0', /^Im εr must not be negative/.test(note) && !seen.pageErrors.length, {note});
    await page.close();
  }
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openFile(page, 'induction.json', sessionText(DOCUMENTS.induction)); await checked(page);
    await node(page, 'wave:coil:solenoid');
    const sel = '[data-m3-heat="wcoil"][data-m3-key="solenoid:inner_radius"]';
    await page.fill(sel, '2 mm'); await page.press(sel, 'Enter'); await page.waitForTimeout(300);
    const note = await noteOf(page, 'wcoil', 'solenoid:inner_radius');
    await page.screenshot({path: join(out, 'refusal-coil-radii.png')});
    record('B2 inner radius at the outer one', note === 'A coil\'s inner radius must be below its outer radius.' && !seen.pageErrors.length, {note});
    // a coil through the conductor (inner radius 0.5 mm < the rod's 1 mm): the setter takes it, the engine refuses
    await page.fill(sel, '0.5 mm'); await page.press(sel, 'Enter'); await checked(page);
    await page.click('#m3-run');
    await page.waitForFunction(() => /winding passes through/.test(document.getElementById('mp-messages')?.textContent || '')
      && !document.getElementById('m3-run-cancel'), null, {timeout: 300000}).catch(() => null);
    const shown = await page.evaluate(() => document.getElementById('mp-messages')?.textContent || '');
    await page.screenshot({path: join(out, 'refusal-coil-conductor.png')});
    // the engine's words (simcase.em_induction_heating3d), with its path; corrected during implementation: the first
    // version of this check looked for "conductor", which the engine does not say
    const words = 'physics.heat.coils.solenoid: the winding passes through the conducting region(s) rod; a stranded coil lies in non-conducting material';
    record('B2 coil through the conductor', shown.includes(words) && !seen.pageErrors.length, {shown: shown.slice(0, 400)});
    await page.close();
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
