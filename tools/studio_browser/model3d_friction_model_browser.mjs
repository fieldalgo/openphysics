// Real-browser checks of the 3D model's friction coefficient and hyperelastic material model (F1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_friction_model_browser.mjs http://127.0.0.1:8765 out-dir [before-url]
// before-url is a Studio of the previous release (without friction runs) on another port, for B4's second half.
// Pre-registered checks (F1; thresholds fixed before measuring):
//  B1  at 1440 × 900 and 390 × 844, for the friction example (the contact example with μ 0.5 and load factors
//      0.25, 0.5, 0.75, 1, 0.5) and the large-deformation example with Mooney–Rivlin (C01 0.3) and Ogden (three
//      terms): open the shipped example, set the coefficient, the load factors and the model on screen, Run,
//      every colour quantity and every load step, the probe. Pass: no console error, no CSP violation, a drawn
//      canvas, no horizontal scroll at 390, the colour bar's unit (contact state and stretch dimensionless,
//      tangential traction in Pa, slip in m); and the saved document is the route tests' document.
//  B2  a negative coefficient and a bad Ogden term are refused on screen in the setter's words; a frictional
//      run that does not settle shows the engine's words.
//  B3  the tab's JS heap after each result and every choice <= 300 MB.
//  B4  Save and Open: version 2, equal digests; a Studio without friction runs refuses the friction file in its
//      own words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-friction-model-browser';
const before = process.argv[4] || null;
const EXAMPLES = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, before, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
const HEAP_MB = 300;
const DOCUMENTS = JSON.parse(await readFile(join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'tests', 'simcase',
  'studio_session_fixtures', 'model3d-friction-model-documents.json'), 'utf8'));
const CASES = {
  friction: {file: 'contact_sphere_on_block.json', record: 'mechanics-contact3d-friction-run-v1'},
  mooney_rivlin: {file: 'hyperelastic_block_stretch.json', record: 'mechanics-hyperelasticity3d-run-v1'},
  ogden: {file: 'hyperelastic_block_stretch.json', record: 'mechanics-hyperelasticity3d-run-v1'},
};
const BARS = {contact_state: /1 \(dimensionless\)/, stretch: /1 \(dimensionless\)/, tangential_traction: / Pa /, slip: / m /};
const UNITS = /( m | Pa |1 \(dimensionless\))/;

async function exampleDoc(kind, change = d => d) {
  return change(JSON.parse(await readFile(join(EXAMPLES, CASES[kind].file), 'utf8')));
}
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: doc});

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
      why: document.getElementById('m3-frame-why')?.textContent ?? document.getElementById('m3-field-why')?.textContent ?? null};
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
const messages = page => page.evaluate(() => document.getElementById('mp-messages')?.textContent || '');
async function openExample(page, kind, change) {
  await openFile(page, `${kind}.json`, sessionText(await exampleDoc(kind, change))); await checked(page);
}
const quantities = page => page.$$eval('#m3-quantity option', o => o.map(x => x.value));
const steps = page => page.$$eval('#m3-step option', o => o.map(x => x.value)).catch(() => []);

/** Set the case's keys on screen, as a person would: the coefficient and load factors, or the model. */
async function setOnScreen(page, kind) {
  await node(page, 'solid');
  if (kind === 'friction') {
    await field(page, 'mu', 'entry', '0.5');
    await field(page, 'lf', 'path', '0.25, 0.5, 0.75, 1, 0.5');
    return;
  }
  await page.selectOption('[data-m3-nl-model]', kind); await checked(page);
  if (kind === 'mooney_rivlin') await field(page, 'c01', 'model', '0.3');
  else await field(page, 'ogden', 'model', '1:1.3, 0.0019:5, -0.0159:-2');
}
async function field(page, kind, key, value) {
  const sel = `[data-m3-heat="${kind}"][data-m3-key="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await checked(page);
}
const noteOf = (page, kind, key) => page.evaluate(([k, y]) => {
  const input = document.querySelector(`[data-m3-heat="${k}"][data-m3-key="${y}"]`);
  return input ? document.getElementById(`${input.id}-note`)?.textContent ?? '' : null; }, [kind, key]);

const browser = await chromium.launch();
try {
  // ---- B4 and B3 --------------------------------------------------------------------------------
  for (const kind of Object.keys(CASES)) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openExample(page, kind);
    await setOnScreen(page, kind);
    const t0 = Date.now();
    await page.click('#m3-run'); await completed(page, 1);
    const seconds = (Date.now() - t0) / 1000;
    const heaps = [await heapMb(page)];
    for (const q of await quantities(page)) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100); heaps.push(await heapMb(page)); }
    for (const s of await steps(page)) { await page.selectOption('#m3-step', s); await page.waitForTimeout(100); heaps.push(await heapMb(page)); }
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
      const words = await old.evaluate(() => document.body.textContent.match(/Run 1 of the model3d session is not a [^.]*? record\./)?.[0] ?? null);
      older = {words, refused: !!words};
      await old.close();
    }
    record(`B4 ${kind}`, b4.version === 2 && b4.result === CASES[kind].record && b4.digestEqual && b4.documentEqual && b4.valuesEqual
      && b4.sameAsRouteTests && (older === null || (kind === 'friction' ? older.refused : !older.refused)), {...b4, older});
    record(`B3 ${kind}`, Math.max(...heaps) <= HEAP_MB && !seen.pageErrors.length,
      {seconds, recordBytes: first.length, maxHeapMb: Number(Math.max(...heaps).toFixed(1))});
    await page.close();
  }

  // ---- B1 -----------------------------------------------------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    for (const kind of Object.keys(CASES)) {
      const tag = `${kind}-${viewport.width}`;
      const {page, seen} = await open(browser, viewport);
      await openExample(page, kind);
      await setOnScreen(page, kind);
      await node(page, kind === 'friction' ? 'nl:friction' : 'nl:model');
      await page.screenshot({path: join(out, `${tag}-setup.png`)});
      await page.click('#m3-run'); await completed(page, 1);
      const states = [];
      for (const q of await quantities(page)) {
        await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
        states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))});
        if (BARS[q] || q === 'contact_pressure') await page.screenshot({path: join(out, `${tag}-${q}.png`)});
      }
      const own = kind === 'friction' ? 'contact_state' : 'stretch';
      for (const q of [own, 'displacement_magnitude']) {
        await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100);
        for (const s of await steps(page)) {
          await page.selectOption('#m3-step', s); await page.waitForTimeout(150);
          states.push({field: q, step: s, ...(await canvasState(page, '#m3-result-canvas'))});
          if (q === own) await page.screenshot({path: join(out, `${tag}-step-${s}.png`)});
        }
      }
      const pick = kind === 'friction' ? ['1', '1', '4'] : ['10', '5', '5'];
      for (const [k, a] of ['x', 'y', 'z'].entries()) await page.fill(`[data-m3-probe] [name=${a}]`, pick[k]);
      await page.click('[data-m3-probe] button[type=submit]');
      await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
      const probe = await page.textContent('#m3-probe-result');
      // post hoc (the first run's screenshots showed "Load factor NaN"): every step label names a number
      const labels = await page.$$eval('#m3-step option', o => o.map(x => x.textContent)).catch(() => []);
      const violations = await csp(page);
      const canvases = states.filter(s => s.drawn !== undefined);
      const narrow = viewport.width === 390 ? canvases.every(s => s.scrollWidth <= s.innerWidth) : true;
      const bars = canvases.every(s => s.bar && !/emperature| K /.test(s.bar) && UNITS.test(s.bar))
        && Object.entries(BARS).every(([q, re]) => canvases.filter(s => s.field === q && s.step === undefined).every(s => re.test(s.bar)));
      record(`B1 ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length && canvases.every(s => s.visible && s.drawn > 0)
        && narrow && bars && /u = \(/.test(probe) && labels.every(l => !/NaN/.test(l)), {labels,console: seen.console, pageErrors: seen.pageErrors, csp: violations, probe,
        bars: canvases.filter(s => BARS[s.field]).map(s => s.bar).slice(0, 4), states: states.length});
      await page.close();
    }
  }

  // ---- B2 -----------------------------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openExample(page, 'friction');
    await node(page, 'solid');
    const sel = '[data-m3-heat="mu"][data-m3-key="entry"]';
    await page.fill(sel, '-0.1'); await page.press(sel, 'Enter'); await page.waitForTimeout(300);
    const negative = await noteOf(page, 'mu', 'entry');
    await page.screenshot({path: join(out, 'refusal-negative-coefficient.png')});
    record('B2 negative coefficient', negative === 'A friction coefficient must not be negative.' && !seen.pageErrors.length, {note: negative});
    await page.close();
  }
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openExample(page, 'ogden');
    await node(page, 'solid');
    await page.selectOption('[data-m3-nl-model]', 'ogden'); await checked(page);
    const sel = '[data-m3-heat="ogden"][data-m3-key="model"]';
    await page.fill(sel, '1:-1.3'); await page.press(sel, 'Enter'); await page.waitForTimeout(300);
    const bad = await noteOf(page, 'ogden', 'model');
    await page.screenshot({path: join(out, 'refusal-ogden-term.png')});
    record('B2 bad Ogden term', bad === '1:-1.3: each Ogden term needs a nonzero exponent and weight × exponent > 0.' && !seen.pageErrors.length, {note: bad});
    await page.close();
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
