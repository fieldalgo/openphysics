// Real-browser checks of the 3D model's Solid mechanics (thermal stress, S1) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_stress_browser.mjs http://127.0.0.1:8765 out-dir [before-url]
// before-url is a Studio without thermal stress (for example main before S1 in a worktree) on another port,
// for PX4's second half.
// Pre-registered checks (S1; thresholds fixed before measuring):
//  PX4  (browser half) Save and Open of the project with a thermal stress run: version 2, the session
//       digest, the document and the run's values equal; a Studio without thermal stress refuses the file
//       in its own words (the kind it does not run) and its tab is unchanged;
//  PX5  (browser half) card 1 with Solid mechanics at 40 µm and at 10 µm: the run's time to the result and
//       the record's size recorded; the tab's JS heap after the result and every colour choice <= 300 MB;
//  PX6  W12 (1440 × 900 and 390 × 844) for Solid mechanics, Elastic material, Fixed, Roller, Free, Thermal
//       expansion, the run page coloured by each quantity, and the probe: no console error, no CSP
//       violation, the result canvas visible and not empty, no horizontal scroll at 390; screenshots kept.
//       W13 keyboard only: Add Solid mechanics, a support, Run and the colour menu, no pointer event;
//  PX7  Compare: a thermal stress pair (two runs at two stress-free temperatures): its displacement,
//       von Mises and reaction cells equal the pair helper on /values; a mixed pair (a steady heat run and
//       a thermal stress run) is refused in the compare guard's words.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-stress-browser';
const before = process.argv[4] || null;
await mkdir(out, {recursive: true});
const report = {base, before, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
//: illustrative values of this check (E in Pa, nu, alpha in 1/K), as the Studio stress tests use
const ELASTIC = {Si: ['1.3e11', '0.28', '2.6e-6'], 'Si (top)': ['1.3e11', '0.28', '2.6e-6'], SiO2: ['7e10', '0.17', '5e-7'],
  Cu: ['1.2e11', '0.34', '1.7e-5']};
const QUANTITIES = ['displacement_magnitude', 'displacement_x', 'displacement_y', 'displacement_z', 'von_mises_stress',
  'stress_xx', 'stress_yy', 'stress_zz', 'stress_xy', 'stress_yz', 'stress_xz', 'temperature'];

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
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const completed = (page, n, timeout = 900000) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout});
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
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth};
  }, selector);
}
const pageState = page => page.evaluate(() => ({scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth}));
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
  await node(page, 'mech');
  await page.fill('[data-m3-add-support] [name=name]', name); await page.selectOption('[data-m3-add-support] [name=kind]', kind);
  await page.click('[data-m3-add-support] button[type=submit]'); await checked(page);
}
/** Card 1 as a thermal stress model: Solid mechanics, E, nu and alpha per material, z0 fixed (and x0, y0 rollers). */
async function stressCard(page, {size = null, rollers = false} = {}) {
  await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
  if (size) {
    const sel = '[data-m3-field="mesh.element_size"]';
    await node(page, 'mesh'); await page.fill(sel, size); await page.press(sel, 'Enter'); await page.waitForTimeout(150); await checked(page);
  }
  await node(page, 'heat'); await page.click('[data-m3-mechanics="add"]'); await checked(page);
  for (const [m, [e, nu, a]] of Object.entries(ELASTIC)) {
    await node(page, 'mech:material');
    await field(page, 'E', m, e); await field(page, 'nu', m, nu); await field(page, 'alpha', m, a);
  }
  await addSupport(page, 'z0', 'fixed');
  if (rollers) { await addSupport(page, 'x0', 'roller'); await addSupport(page, 'y0', 'roller'); }
}

const browser = await chromium.launch();
try {
  // ---- PX4: Save and Open; a Studio without thermal stress refuses the file, tab unchanged ---------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await stressCard(page);
    await page.click('#m3-run'); await completed(page, 1);
    const first = await save(page);
    await openFile(page, 'project.json', first); await checked(page);
    const again = await save(page);
    const a = entry(first), c = entry(again), s = a.session;
    const px4 = {version: s.version, result: s.runs?.[0]?.result, digestEqual: a.digest === c.digest,
      documentEqual: sha(canonical(s.document)) === sha(canonical(c.session.document)),
      valuesEqual: sha(canonical(s.runs[0].values)) === sha(canonical(c.session.runs[0].values))};
    let older = null;
    if (before) {
      const {page: old, seen: oldSeen} = await open(browser, {width: 1440, height: 900}, before);
      const tab = () => old.evaluate(() => ({title: document.title, main: document.querySelector('main')?.innerHTML.length ?? null}));
      const was = await tab();
      await openFile(old, 'project.json', first);
      await old.waitForFunction(() => /which this Studio does not run/.test(document.body.textContent), null, {timeout: 30000}).catch(() => {});
      const words = await old.evaluate(() => [...document.querySelectorAll('#file-status, #mp-messages, [role=alert], .notice')].map(e => e.textContent).join(' | '));
      const now = await tab();
      older = {words, tabUnchanged: was.title === now.title && was.main === now.main, pageErrors: oldSeen.pageErrors};
      await old.close();
    }
    const ok = px4.version === 2 && px4.result === 'mechanics-thermoelastic3d-run-v1' && px4.digestEqual && px4.documentEqual
      && px4.valuesEqual && !seen.pageErrors.length
      && (!older || (/This model3d session holds a mechanics\.thermoelastic3d document, which this Studio does not run/.test(older.words) && older.tabUnchanged));
    record('PX4 browser', ok, {...px4, older, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX6: W12 at both sizes, then W13 keyboard only --------------------------------------------
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `${viewport.width}x${viewport.height}`;
    const {page, seen} = await open(browser, viewport);
    await stressCard(page, {rollers: true});
    const views = {};
    for (const key of ['mech', 'mech:material', 'mech:support:z0', 'mech:support:x0', 'mech:free', 'mph:expansion']) {
      await node(page, key);
      views[key] = await pageState(page);
      await page.screenshot({path: join(out, `px6-${key.replace(/:/g, '-')}-${tag}.png`), fullPage: true});
    }
    await page.click('#m3-run'); await completed(page, 1);
    const states = {};
    for (const q of QUANTITIES) {
      await page.selectOption('#m3-quantity', q); await page.waitForTimeout(600);
      states[q] = await canvasState(page, '#m3-result-canvas');
      await page.screenshot({path: join(out, `px6-run-${q}-${tag}.png`), fullPage: true});
    }
    const bounds = await page.evaluate(() => document.querySelector('[data-m3-probe]') ? 1 : 0);
    await page.fill('[data-m3-probe] [name=x]', '100'); await page.fill('[data-m3-probe] [name=y]', '100'); await page.fill('[data-m3-probe] [name=z]', '300');
    await page.press('[data-m3-probe] [name=z]', 'Enter');
    await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 60000});
    const probe = await page.evaluate(() => document.getElementById('m3-probe-result').textContent);
    await page.screenshot({path: join(out, `px6-probe-${tag}.png`), fullPage: true});
    const scale = await page.evaluate(() => document.getElementById('m3-deformation')?.textContent || '');
    const c = await csp(page);
    const narrow = viewport.width === 390;
    const ok = !seen.console.length && !seen.pageErrors.length && !c.length && bounds === 1 && probe.length > 0 && /^Deformation × /.test(scale)
      && Object.values(states).every(s => s.visible && s.drawn > 0.02 * s.pixels && (!narrow || s.scrollWidth <= s.innerWidth))
      && Object.values(views).every(v => !narrow || v.scrollWidth <= v.innerWidth);
    record(`PX6 W12 ${tag}`, ok, {views, states, probe, scale, console: seen.console, pageErrors: seen.pageErrors, csp: c});
    await page.close();
  }
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await page.focus('[data-model3d-card="layer-stack-3d"]'); await page.keyboard.press('Enter'); await checked(page);
    await page.focus('[data-m3-node="heat"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-mechanics="add"]'); await page.keyboard.press('Enter'); await checked(page);
    for (const [m, values] of Object.entries(ELASTIC)) {
      for (const [kind, v] of [['E', values[0]], ['nu', values[1]], ['alpha', values[2]]]) {
        await page.focus('[data-m3-node="mech:material"]'); await page.keyboard.press('Enter');
        await page.focus(`[data-m3-heat="${kind}"][data-m3-key="${m}"]`); await page.keyboard.press('Control+A');
        await page.keyboard.type(v); await page.keyboard.press('Enter'); await checked(page);
      }
    }
    await page.focus('[data-m3-node="mech"]'); await page.keyboard.press('Enter');
    await page.focus('[data-m3-add-support] [name=name]'); await page.keyboard.press('Control+A'); await page.keyboard.type('z0');
    await page.keyboard.press('Enter'); await checked(page);
    await page.focus('#m3-run'); await page.keyboard.press('Enter'); await completed(page, 1);
    await page.focus('#m3-quantity'); await page.keyboard.press('ArrowDown'); await page.waitForTimeout(600);
    const shown = await page.evaluate(() => document.getElementById('m3-quantity').value);
    const pointer = await page.evaluate(() => window.__pointer);
    record('PX6 W13', pointer === 0 && shown !== 'von_mises_stress' && !seen.pageErrors.length, {pointer, shown, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX7: Compare ---------------------------------------------------------------------------------
  {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await stressCard(page);
    await page.click('#m3-run'); await completed(page, 1);
    await node(page, 'mph:expansion'); await field(page, 'sfree', 'T0', '310 K');
    await page.click('#m3-run'); await completed(page, 2);
    await page.click('[data-page="Compare"]');
    await page.waitForSelector('#m3-compare-values');
    const cells = await page.evaluate(() => Object.fromEntries([...document.querySelectorAll('#m3-compare-values tbody tr')].map(r => [r.querySelector('th').textContent, [...r.querySelectorAll('td')].map(d => d.textContent)])));
    const want = await page.evaluate(async ids => {
      const C = await import('/workspace-assets/workspace-model3d-compare.mjs');
      const [a, b] = await Promise.all(ids.map(async id => ({values: await (await fetch(`/api/model3d/runs/${id}/values`)).json()})));
      return Object.fromEntries(C.stressCompareRows(a, b).map(r => [r[0], r.slice(1)]));
    }, seen.runs.slice(-2));
    const keys = Object.keys(want);
    const same = keys.length > 0 && keys.every(k => JSON.stringify(cells[k]) === JSON.stringify(want[k]));
    // a mixed pair: remove Solid mechanics, run steady heat, compare Run 2 (stress) with Run 3 (heat)
    await page.click('[data-page="Model"]');
    await node(page, 'mech'); await page.click('[data-m3-mechanics="remove"]'); await checked(page);
    await page.click('#m3-run'); await completed(page, 3);
    await page.click('[data-page="Compare"]');
    await page.waitForSelector('#m3-compare-a');
    await page.selectOption('#m3-compare-a', '1'); await page.selectOption('#m3-compare-b', '2');   // Run 2 (stress), Run 3 (heat)
    await page.waitForSelector('#m3-compare-kind');
    const mixed = await page.evaluate(() => document.getElementById('m3-compare-kind')?.textContent);
    await page.screenshot({path: join(out, 'px7-mixed.png'), fullPage: true});
    record('PX7', same && /^Compare takes two runs of one kind; Run \d is (heat transfer|thermal stress), Run \d is (heat transfer|thermal stress)\.$/.test(mixed || '')
      && /thermal stress/.test(mixed) && /heat transfer/.test(mixed) && !seen.pageErrors.length,
      {cells: Object.fromEntries(keys.map(k => [k, cells[k]])), want, mixed, pageErrors: seen.pageErrors});
    await page.close();
  }

  // ---- PX5: card 1 with Solid mechanics at 40 µm and at 10 µm ----------------------------------------
  for (const size of [null, '10']) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    await stressCard(page, {size});
    const t0 = Date.now();
    await page.click('#m3-run'); await completed(page, 1, 1800000);
    const runMs = Date.now() - t0;
    for (const q of QUANTITIES) { await page.selectOption('#m3-quantity', q); await page.waitForTimeout(600); }
    const cdp = await page.context().newCDPSession(page);
    await cdp.send('HeapProfiler.collectGarbage');
    const {usedSize} = await cdp.send('Runtime.getHeapUsage');
    const id = seen.runs.at(-1);
    const sizes = await page.evaluate(async id => ({record: (await (await fetch(`/api/model3d/runs/${id}/record?maps=kept`)).text()).length,
      values: (await (await fetch(`/api/model3d/runs/${id}/values`)).text()).length,
      mesh: (await (await fetch(`/api/model3d/runs/${id}/values`)).json()).mesh}), id);
    const heapMb = usedSize / 2 ** 20;
    record(`PX5 ${size ? size + ' um' : '40 um'}`, heapMb <= 300 && !seen.pageErrors.length, {runToResultMs: runMs, heapMb: Number(heapMb.toFixed(1)),
      recordBytes: sizes.record, valuesBytes: sizes.values, tetrahedra: sizes.mesh?.tetrahedra, nodes: sizes.mesh?.nodes,
      renderer: 'SwiftShader (headless Chromium)', note: 'server RSS is recorded by the caller (ps)', pageErrors: seen.pageErrors});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
