// Real-browser checks of the 3D model's Contact, Plasticity and Large deformation (N1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_nonlinear_browser.mjs http://127.0.0.1:8765 out-dir [before-url]
// before-url is a Studio without these kinds (main before N1 in a worktree) on another port, for B4's
// second half.
// Pre-registered checks (N1; thresholds fixed before measuring):
//  B1  at 1440 × 900 and 390 × 844, for each of the three shipped examples (examples/simcase/
//      contact_sphere_on_block.json, plasticity_bar_cycle.json, hyperelastic_block_stretch.json, opened as a
//      model3d session at physics.solid): the setup pages, Run, every colour quantity and (plasticity, large
//      deformation) every load step, the probe: no console error, no CSP violation, the result canvas visible
//      and not empty, no horizontal scroll at 390, the colour bar's words in the quantity's unit (contact
//      pressure in Pa; the equivalent plastic strain and the stretch dimensionless); screenshots kept.
//  B2  the refusals on screen: a missing yield stress, a contact document at element_order 2, a plasticity
//      path past the limit load.
//  B3  the tab's JS heap after each result and after every choice <= 300 MB.
//  B4  Save and Open of a project with each kind's run: version 2, the digest, the document and the run's
//      values equal; a Studio without these kinds refuses the file in its own words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-nonlinear-browser';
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
const KINDS = {
  contact: {file: 'contact_sphere_on_block.json', record: 'mechanics-contact3d-run-v1', type: 'mechanics.contact3d', unit: / Pa /},
  plasticity: {file: 'plasticity_bar_cycle.json', record: 'mechanics-plasticity3d-run-v1', type: 'mechanics.plasticity3d', unit: /1 \(dimensionless\)/},
  hyper: {file: 'hyperelastic_block_stretch.json', record: 'mechanics-hyperelasticity3d-run-v1', type: 'mechanics.hyperelasticity3d', unit: /1 \(dimensionless\)/},
};
const UNITS = /( m | Pa |1 \(dimensionless\))/;

async function exampleDoc(kind, change = d => d) {
  const data = JSON.parse(await readFile(join(EXAMPLES, KINDS[kind].file), 'utf8'));
  const [entry] = Object.values(data.physics);
  data.physics = {solid: entry};
  return change(data);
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

const browser = await chromium.launch();
try {
  // ---- B4 and B3: Save and Open; the heap ---------------------------------------------------------
  for (const kind of Object.keys(KINDS)) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await openExample(page, kind);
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
      valuesEqual: sha(canonical(s.runs[0].values)) === sha(canonical(c.session.runs[0].values)), bytes: first.length};
    let older = null;
    if (before) {
      const {page: old} = await open(browser, {width: 1440, height: 900}, before);
      await openFile(old, 'project.json', first);
      await old.waitForFunction(() => /which this Studio does not run/.test(document.body.textContent), null, {timeout: 30000}).catch(() => {});
      const words = await old.evaluate(() => document.body.textContent.match(/This model3d session holds a \S+ document, which this Studio does not run; it runs .*? documents\./)?.[0] ?? null);
      older = {words, refused: !!words && words.includes(KINDS[kind].type)};
      await old.close();
    }
    record(`B4 ${kind}`, b4.version === 2 && b4.result === KINDS[kind].record && b4.digestEqual && b4.documentEqual && b4.valuesEqual
      && (older === null || older.refused), {...b4, older});
    record(`B3 ${kind}`, Math.max(...heaps) <= HEAP_MB && !seen.pageErrors.length,
      {seconds, recordBytes: first.length, heapMb: heaps.map(h => Number(h.toFixed(1))), maxHeapMb: Number(Math.max(...heaps).toFixed(1))});
    await page.close();
  }

  // ---- B1: every quantity and every load step at two sizes ----------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    for (const kind of Object.keys(KINDS)) {
      const tag = `${kind}-${viewport.width}`;
      const {page, seen} = await open(browser, viewport);
      await openExample(page, kind);
      for (const key of ['solid', 'solid:material']) { await node(page, key); await page.screenshot({path: join(out, `${tag}-${key.replace(/:/g, '-')}.png`)}); }
      await page.click('#m3-run'); await completed(page, 1);
      const states = [];
      const own = (await quantities(page))[0];
      for (const q of await quantities(page)) {
        await page.selectOption('#m3-quantity', q); await page.waitForTimeout(150);
        states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))});
        if (q === own || q === 'von_mises_stress') await page.screenshot({path: join(out, `${tag}-${q}.png`)});
      }
      for (const q of [own, 'displacement_magnitude']) {
        await page.selectOption('#m3-quantity', q); await page.waitForTimeout(100);
        for (const s of await steps(page)) {
          await page.selectOption('#m3-step', s); await page.waitForTimeout(150);
          states.push({field: q, step: s, ...(await canvasState(page, '#m3-result-canvas'))});
          if (q === own) await page.screenshot({path: join(out, `${tag}-step-${s}.png`)});
        }
      }
      const pick = {contact: ['1', '1', '4'], plasticity: ['20', '5', '5'], hyper: ['10', '5', '5']}[kind];
      for (const [k, a] of ['x', 'y', 'z'].entries()) await page.fill(`[data-m3-probe] [name=${a}]`, pick[k]);
      await page.click('[data-m3-probe] button[type=submit]');
      await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
      const probe = await page.textContent('#m3-probe-result');
      const violations = await csp(page);
      const canvases = states.filter(s => s.drawn !== undefined);
      const narrow = viewport.width === 390 ? canvases.every(s => s.scrollWidth <= s.innerWidth) : true;
      const ownBar = canvases.find(s => s.field === own && s.step === undefined)?.bar || '';
      const bars = canvases.every(s => s.bar && !/emperature| K /.test(s.bar) && UNITS.test(s.bar)) && KINDS[kind].unit.test(ownBar);
      const words = /u = \(/.test(probe) && !/T = /.test(probe);
      record(`B1 ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length && canvases.every(s => s.visible && s.drawn > 0)
        && narrow && bars && words, {console: seen.console, pageErrors: seen.pageErrors, csp: violations, probe, ownBar, states});
      await page.close();
    }
  }

  // ---- B2: the refusals on screen ----------------------------------------------------------------
  {
    const cases = [
      ['missing yield stress', 'plasticity', d => { delete d.materials.steel.yield_stress; return d; }, false, /Yield stress is missing for steel\./],
      ['contact element_order 2', 'contact', d => { d.physics.solid.element_order = 2; return d; }, false, /element_order 2 is not taken/],
      ['past the limit load', 'plasticity', d => { const p = d.physics.solid; delete p.prescribed_displacement;
        p.traction = {right: ['300 MPa', '0 MPa', '0 MPa']}; p.load_factors = {values: [0.5, 1]};
        d.materials.steel = {youngs_modulus: '200 GPa', poisson_ratio: 0.3, yield_stress: '250 MPa'}; return d; }, true, /does not converge past load factor/],
    ];
    for (const [name, kind, change, run, words] of cases) {
      const {page, seen} = await open(browser, {width: 1440, height: 900});
      await openExample(page, kind, change);
      if (run) { await page.click('#m3-run');
        await page.waitForFunction(w => new RegExp(w).test(document.getElementById('mp-messages')?.textContent || ''), words.source, {timeout: 300000}).catch(() => {}); }
      const text = await messages(page);
      await page.screenshot({path: join(out, `refusal-${name.replace(/ /g, '-')}.png`)});
      record(`B2 ${name}`, words.test(text) && !seen.pageErrors.length, {messages: text.slice(0, 600), pageErrors: seen.pageErrors});
      await page.close();
    }
  }
} catch (e) {
  record('script', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
