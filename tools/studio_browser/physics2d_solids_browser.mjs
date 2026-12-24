// Real-browser checks of the topology and homogenization adapters of Studio's 2D physics page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository dependency).
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_solids_browser.mjs http://127.0.0.1:8765 out-dir
// ST8, fixed before measuring, at 1440 × 900 and 1280 × 800: each shipped example opened with File › Open shows on this
// page; a value edited, run; every field painted; the mesh lines on and off; the probe; the tensor table or the
// compliance curve; the warnings with code and place; the refusal at its row; Save and Open give equal files; no
// horizontal scroll and the view inside the viewport; no console error or CSP violation.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-solids-browser';
const examples = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);
const CASES = [
  {file: 'topology_cantilever2d.json', title: 'Topology optimization', fields: 3, mesh: false, curve: true,
    warn: {select: 'materials.steel', name: 'youngs_modulus', value: '200 kPa', path: 'materials.steel.youngs_modulus'},
    refuse: {select: 'design', name: 'volume_fraction', value: '1.5', words: /volume_fraction: 1\.5 is /}},
  {file: 'homogenization_fiber_composite.json', title: 'Effective stiffness of a cell', fields: 10, mesh: true, tensor: 3,
    warn: {select: 'materials.epoxy', name: 'youngs_modulus', value: '200 kPa', path: 'materials.epoxy.youngs_modulus'},
    refuse: {select: 'materials.glass', name: 'poisson_ratio', value: '0.7', words: /poisson_ratio/}},
  {file: 'homogenization_via_sheet.json', title: 'Effective conductivity of a cell', fields: 5, mesh: true, tensor: 2,
    warn: {select: 'materials.copper', name: 'thermal_conductivity', value: '5e5 W/(m K)', path: 'materials.copper.thermal_conductivity'},
    refuse: null},
];
// the page's own list of warnings: the code, the sentence and a button that names the place
const warningLines = page => page.$$eval('[data-p2d-warnings] li', ls => ls.map(l => { const code = l.dataset.p2dWarning, place = l.querySelector('button')?.textContent ?? '';
  return `${code} ${place}: ${l.textContent.slice(code.length).replace(place, '').trim()}`; }));
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data;
  let hash = 0, painted = 0; for (let i = 0; i < d.length; i += 4) { hash = (hash * 31 + d[i] * 7 + d[i + 2]) >>> 0;
    if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 3) painted++; } return {hash, painted}; });
async function edit(page, {select, name, value}) {
  await page.click(`[data-p2d-select="${select}"]`);
  await page.fill(`#inspector [name="${name}"]`, value);
  await page.click('#inspector form button[type="submit"]');
  await settle(page, 600);
}
async function save(page, file) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  await download.saveAs(join(out, file));
  return readFile(join(out, file), 'utf8');
}

async function check(browser, c, [width, height]) {
  const page = await browser.newPage({viewport: {width, height}, acceptDownloads: true}), errors = [];
  page.on('dialog', d => d.accept());   // another document may take the place of an edited one
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', join(examples, c.file));
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  const detail = {opened: await page.textContent('#view-detail')};
  await edit(page, c.warn);
  detail.estimate = await page.textContent('[data-p2d-estimate]');
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-canvas]', {timeout: 120000});
  await settle(page);
  detail.warnings = await warningLines(page);
  const fields = await page.$$eval('[data-p2d-field] option', os => os.map(o => o.value));
  detail.painted = {};
  for (const f of fields) { await page.selectOption('[data-p2d-field]', f); await settle(page, 150); detail.painted[f] = (await pixels(page)).painted; }
  await page.selectOption('[data-p2d-field]', fields[0]); await settle(page);
  detail.meshOn = await page.isChecked('[data-p2d-mesh]');
  const first = (await pixels(page)).hash;
  await page.click('[data-p2d-mesh]'); await settle(page);
  detail.meshChanges = (await pixels(page)).hash !== first;
  await page.click('[data-p2d-mesh]'); await settle(page);
  detail.meshBack = (await pixels(page)).hash === first;
  await page.focus('[data-p2d-canvas]'); await page.keyboard.press('Enter'); await settle(page);
  detail.probe = await page.textContent('[data-p2d-probe]');
  detail.tensor = await page.$$eval('[data-p2d-tensor] tbody tr', rs => rs.map(r => r.querySelectorAll('td').length));
  detail.curve = await page.$$eval('svg.p2d-history circle', cs => cs.length);
  detail.values = await page.$$eval('[data-p2d-values] tr', rs => rs.length);
  detail.layout = await page.evaluate(() => { const v = document.querySelector('[data-p2d-canvas]'); v.scrollIntoView({block: 'center'}); const r = v.getBoundingClientRect();
    return {scroll: document.documentElement.scrollWidth - document.documentElement.clientWidth, left: r.left, right: r.right, inner: innerWidth, height: r.height}; });
  await settle(page);
  await page.screenshot({path: join(out, `${c.file.replace('.json', '')}-${width}.png`)});
  const text = await save(page, 'session-a.json');
  await page.setInputFiles('[data-p2d-session]', join(out, 'session-a.json')); await settle(page, 800);
  const again = await save(page, 'session-b.json');
  detail.session = text === again && JSON.parse(text).runs.length === 1;
  if (c.refuse) {
    await edit(page, c.refuse);
    detail.refused = await page.$eval('[data-p2d-refused]', e => [e.dataset.p2dRefused, e.textContent]).catch(() => null);
    detail.stale = await page.getAttribute('[data-p2d-stale]', 'data-p2d-stale');
  }
  detail.errors = errors; detail.csp = await page.evaluate(() => window.__csp);
  const l = detail.layout;
  record(`ST8 ${c.file} ${width}x${height}`, detail.opened.startsWith(c.title) && fields.length === c.fields && Object.values(detail.painted).every(n => n > 1000) &&
    detail.warnings.length === (c.curve ? 2 : 1) && (!c.curve || detail.warnings[1].startsWith('W-ITERATION-LIMIT at physics.design.iteration_limit: ')) && detail.warnings[0].startsWith(`W-MAGNITUDE at ${c.warn.path}: `) && detail.meshOn === c.mesh && detail.meshChanges && detail.meshBack &&
    / = .* at x = /.test(detail.probe) && (c.tensor ? detail.tensor.length === c.tensor && detail.tensor.every(n => n === c.tensor) : detail.tensor.length === 0) &&
    (c.curve ? detail.curve > 10 : detail.curve === 0) && detail.values >= 6 && l.scroll <= 0 && l.left >= 0 && l.right <= l.inner + 0.5 && l.height >= 200 && detail.session &&
    (!c.refuse || (detail.refused?.[0] === c.refuse.select && c.refuse.words.test(detail.refused[1]) && detail.stale === 'true')) && !errors.length && !detail.csp.length, detail);
  await page.close();
}

// A run belongs to the document it was started from (review of 2026-12-23): the topology run is left behind for a periodic
// cell. Its result never appears; the server has ended its process, so the cell runs at once; no console error, also
// while the page is resized between the two.
async function leave(browser) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}}), errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', join(examples, CASES[0].file));
  await page.waitForSelector('[data-p2d-run]:not([disabled])');
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-canvas]', {timeout: 120000});       // a first result on the page, then a second run
  const ended = await page.textContent('#file-status');
  const started = page.waitForResponse(r => r.url().endsWith('/api/physics2d/run'));
  await page.click('[data-p2d-run]');
  const first = (await (await started).json()).run;
  // the page holds a run, so opening another file asks first: answered yes (and asked once)
  let asked = 0; page.on('dialog', d => { asked++; d.accept(); });
  await page.setInputFiles('[data-p2d-file]', join(examples, CASES[2].file));
  await page.setViewportSize({width: 1300, height: 820});
  await page.waitForFunction(() => document.querySelector('#file-status').textContent.includes('cancelled'));
  const detail = {ended, told: await page.textContent('#file-status'), canvas: await page.$$eval('[data-p2d-canvas]', c => c.length)};
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-canvas]', {timeout: 120000});
  detail.fields = await page.$$eval('[data-p2d-field] option', os => os.length);
  detail.label = await page.textContent('[data-p2d-stale]');
  detail.first = await page.evaluate(async id => (await (await fetch(`/api/physics2d/runs/${id}`)).json()).status, first);
  detail.errors = errors;
  detail.asked = asked;
  record('a run left behind', detail.asked === 1 && /ended with 1 warning/.test(ended) && /was cancelled/.test(detail.told) && detail.canvas === 0 && detail.fields === CASES[2].fields &&
    detail.label === 'Run 1 matches the model' && detail.first === 'cancelled' && !errors.length, detail);
  await page.close();
}

const browser = await chromium.launch();
try { for (const size of [[1440, 900], [1280, 800]]) for (const c of CASES) await check(browser, c, size); await leave(browser); } finally { await browser.close(); }
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
