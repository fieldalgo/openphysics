// Real-browser checks of Studio's sweep page (/sweep).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Run by the validate.yml job studio-3d-faces-browser. It needs Playwright with a Chromium it can launch
// (tools/studio_browser/package.json). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8773 &
//   node tools/studio_browser/sweep_browser.mjs http://127.0.0.1:8773 [out-dir]
// The check that kills a server starts one of its own, on a free port and with a folder of its own for the runs.
// Checks (written before the code, 2027-01-01):
//  choice    an example chosen after another stays when the answer to the first comes last.
//  keyboard  DS-7: with the keyboard alone an example is chosen, its values typed, all points solved, one shown, the table
//            downloaded (the bytes of sweep.csv), another sweep started and stopped; a button that has the focus keeps it as
//            the table grows.
//  reload    DS-3: after a reload in the middle of a sweep the document, the progress and the solved points are back, and
//            the page follows the sweep to its end.
//  restart   DS-4: Studio is killed in the middle of a sweep and started again: the solved points, and why it ended.
//  refused   DS-5: a value that the reader refuses is named with its place and nothing can be solved; a document whose middle
//            point fails in its solve shows the reason there, and the other two are solved (needs meshloom's kernel).
//  thirty    DS-6: 30 points: no task of the page over 200 ms from Solve to the last point and while the points, the numbers
//            and the graph are looked at; every answer about the state within 1 s.
//  narrow    DS-7: at 390 x 844 nothing is wider than the page, before a run, during it, with a point open and a refusal.
//  words     DS-8: in Korean no text of the page is left in English, in every state above; back in English, none in Korean.
//  maps      SM-1, SM-2, SM-8: a quantity of a 3D and of a plane model at each point: the ends of the colors are those of all
//            solved points, and stay, with the quantity and the direction of view, from point to point (within 1 s); a point's
//            own; with the keyboard alone; a browser without 3D drawing says so and shows the rest.
//  goon      SM-4, SM-5: with the keyboard: a stopped sweep goes on with its other points; one of another version does not.
//  several   SM-3, SM-6, SM-7: two points at once, without the distributions: what the page says meanwhile and afterwards.
//  links     SM-10: the workspace's tools open this page and the fit, in English and in Korean.
//  file      DS-9: a document opened and saved without an edit has the same bytes; a range keeps both ends.
// Every check also fails on a console error, a page error or a violation of the page's content policy. It writes
// report.json and screenshots to out-dir and exits non-zero if a check fails.
import {spawn} from 'node:child_process';
import {createRequire} from 'node:module';
import {mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync} from 'node:fs';
import {createServer} from 'node:net';
import {tmpdir} from 'node:os';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8773', out = process.argv[3] || 'sweep-browser';
const only = process.env.SWEEP_BROWSER_ONLY?.split(',');
mkdirSync(out, {recursive: true});
const kept = mkdtempSync(join(tmpdir(), 'studio-sweeps-'));
let server = null;
const freePort = () => new Promise(done => { const s = createServer(); s.listen(0, '127.0.0.1', () => { const {port} = s.address(); s.close(() => done(port)); }); });
async function serve(port) {
  server = spawn(process.env.PYTHON || 'python', ['-m', 'simcase.studio', '--no-browser', '--port', String(port)],
    {env: {...process.env, OPENPHYSICS_STUDIO_SWEEPS: kept}, stdio: 'ignore'});
  for (let i = 0; i < 300; i++) { try { if ((await fetch(`http://127.0.0.1:${port}/sweep`)).ok) return; } catch { /* not yet */ } await new Promise(r => setTimeout(r, 200)); }
  throw new Error('Studio did not start');
}
const end = signal => new Promise(done => { if (!server || server.exitCode !== null || server.signalCode) return done(); server.once('exit', done); server.kill(signal); });

const example = name => JSON.parse(readFileSync(new URL(`../../examples/simcase/${name}.json`, import.meta.url), 'utf8'));
const VOLTAGE = 'physics.dc.prescribed_electric_potential.right';
function strip(values, size = '0.25 mm') {
  const d = example('multiphysics_joule_thermoelastic_strip'); d.mesh.element_size = size;
  d.study = {type: 'sweep', parameter: VOLTAGE, values: {unit: 'V', values}}; return JSON.stringify(d);
}
const range = (n, step) => Array.from({length: n}, (_, i) => Number(((i + 1) * step).toFixed(6)));

const browser = await chromium.launch(), report = {};
let failed = 0;
async function check(name, work, viewport = {width: 1440, height: 900}) {
  if (only && !only.includes(name)) return;
  const context = await browser.newContext({viewport, acceptDownloads: true, locale: 'en-US'}), page = await context.newPage(), detail = {}, errors = [];
  page.on('dialog', d => d.accept());
  page.on('console', m => { if (m.type() === 'error' && !page.quiet) errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(`${e.violatedDirective} ${e.blockedURI}`)); });
  let ok = false;
  try { await ready(page); ok = await work(page, detail) === true; errors.push(...await page.evaluate(() => window.__csp)); } catch (e) { detail.error = String(e).slice(0, 400); }
  await page.screenshot({path: join(out, `${name}.png`), fullPage: true}).catch(() => {});
  ok = ok && !errors.length; if (!ok) failed++;
  report[name] = {ok, ...detail, errors}; console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify({...detail, errors}).slice(0, 700)}`);
  await context.close();
}
async function ready(page, go = true, at = base) { if (go) await page.goto(at + '/sweep'); await page.waitForSelector('body[data-sweep-ready="true"]', {timeout: 30000}); }
const state = page => page.evaluate(() => { const r = window.sweepPage.state.result; return r && {run: r.run, status: r.status, done: r.points.filter(p => p.status === 'done').length, n: r.values.length}; });
const ended = (page, run = null) => page.waitForFunction(run => { const s = window.sweepPage.state; return s.result && s.result.run !== run && s.result.status !== 'running' && !s.following; }, run, {timeout: 120000});
const solved = (page, n = 1) => page.waitForFunction(n => window.sweepPage.state.result?.points.filter(p => p.status === 'done').length >= n, n, {timeout: 120000});
async function open(page, text, name = 'typed.json') {
  await page.setInputFiles('#document-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
  await page.waitForFunction(name => document.getElementById('document-name').textContent === name, name, {timeout: 15000});
}
async function solve(page) {
  await page.waitForFunction(() => !document.getElementById('run').disabled, null, {timeout: 15000});
  const before = await page.evaluate(() => window.sweepPage.state.run); await page.click('#run');
  await page.waitForFunction(b => window.sweepPage.state.result && window.sweepPage.state.result.run !== b, before, {timeout: 15000});
}
async function download(page, act) { const [file] = await Promise.all([page.waitForEvent('download', {timeout: 10000}), act()]); return readFileSync(await file.path()); }
/** Tab until the element that the selector names has the focus. */
async function tabTo(page, selector) {
  for (let i = 0; i < 80; i++) { if (await page.evaluate(s => document.activeElement?.matches(s), selector)) return; await page.keyboard.press('Tab'); }
  throw new Error(`the keyboard does not reach ${selector}`);
}
/** Until the picture of point k is drawn. */
const mapped = (page, k) => page.waitForFunction(k => document.body.dataset.sweepMap?.split('/')[1] === String(k), k, {timeout: 15000});
const overflow = page => page.evaluate(() => {
  const w = document.documentElement.clientWidth, wide = [...document.querySelectorAll('body *')].filter(e => !e.closest('.table-wrap *, pre, svg') && e.getBoundingClientRect().right > w + 1).map(e => e.id || e.className || e.tagName);
  return document.documentElement.scrollWidth > w ? ['page', ...wide] : wide;
});
/** The texts a reader sees that are words of the page: not names, paths and sentences of a document or of the engine. */
const wordsOf = page => page.evaluate(() => {
  const own = el => !el.closest('option[value*="."], optgroup, pre, [data-sweep-told], [data-sweep-warning], [data-sweep-why], #refusal, #runs, #number, #unit, #parameter, svg, figcaption, #document-name, [lang], .problem, header strong, #table thead');
  const walk = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT), texts = [];
  for (let n = walk.nextNode(); n; n = walk.nextNode()) { const el = n.parentElement; if (n.textContent.trim() && !el.closest('script,[hidden]') && own(el)) texts.push(n.textContent.trim()); }
  return texts;
});
const inKorean = texts => texts.filter(t => /[A-Za-z]{2,}/.test(t) && !/[가-힣]/.test(t) && !/^[-+\d.e]+ ?[A-Za-zµ/^0-9 ()]*$/.test(t));
const inEnglish = texts => texts.filter(t => /[가-힣]/.test(t) && t !== '한국어');

await check('choice', async (page, d) => {
  const held = []; let asked = null; const wait = new Promise(r => { asked = r; });
  await page.route('**/api/sweep/examples/slab', async route => { held.push(route); asked(); });   // its answer comes last
  await page.selectOption('#example', 'slab'); await wait;
  await page.selectOption('#example', 'strip'); await page.waitForFunction(() => document.getElementById('document-name').textContent === 'multiphysics_joule_thermoelastic_strip.json', null, {timeout: 15000});
  const late = page.waitForResponse(r => r.url().endsWith('/examples/slab'));
  for (const route of held) await route.continue();
  await (await late).finished(); await page.waitForTimeout(700);
  d.shown = await page.evaluate(() => [document.getElementById('example').value, document.getElementById('document-name').textContent]);
  return d.shown[0] === 'strip' && d.shown[1] === 'multiphysics_joule_thermoelastic_strip.json';
});

await check('keyboard', async (page, d) => {
  const old = (await state(page))?.run ?? null;              // a run of before: this computer keeps them
  await tabTo(page, '#example'); await page.keyboard.type('A heated strip'); await page.waitForFunction(() => document.getElementById('document-name').textContent === 'multiphysics_joule_thermoelastic_strip.json' && document.getElementById('values').value === '0.05, 0.1, 0.15, 0.2', null, {timeout: 15000});
  await tabTo(page, '#values'); await page.keyboard.press('Control+a'); await page.keyboard.type('0.05, .1, 2e-1');
  await page.waitForFunction(() => document.getElementById('preview').textContent === '3 points: 0.05 V, 0.1 V, 0.2 V' && !document.getElementById('run').disabled, null, {timeout: 10000});
  await tabTo(page, '#run'); await page.keyboard.press('Enter'); await ended(page, old); d.said = await page.textContent('#status');
  await tabTo(page, '#csv'); const csv = await download(page, () => page.keyboard.press('Enter'));
  d.csv = csv.toString('utf8') === await (await fetch(`${base}/api/sweep/runs/${(await state(page)).run}/csv`)).text() && csv.length > 1000;
  await tabTo(page, '[data-sweep-look="1"]'); await page.keyboard.press('Enter'); d.point = await page.textContent('#point-heading');
  d.focus = await page.evaluate(() => document.activeElement.id);
  await open(page, strip(range(6, 0.03), '0.02 mm')); const before = (await state(page)).run;
  await page.focus('#values'); await tabTo(page, '#run'); await page.keyboard.press('Enter');
  await page.waitForFunction(b => window.sweepPage.state.result?.run !== b && document.activeElement.id === 'stop', before, {timeout: 15000});
  await solved(page); await page.focus('[data-sweep-look="0"]'); await solved(page, 2); await page.waitForTimeout(100); d.held = await page.evaluate(() => document.activeElement.dataset.sweepLook);
  await tabTo(page, '#stop'); await page.keyboard.press('Enter'); await ended(page, before); d.stopped = await page.textContent('#status');
  return /^Finished: 3 of 3 points solved/.test(d.said) && d.csv && d.point === 'Point 2: 0.1 V' && d.focus === 'point-heading' && d.held === '0' && /^Stopped\. [1-5] of 6 points were solved/.test(d.stopped);
});
await check('reload', async (page, d) => {
  const text = strip(range(5, 0.04), '0.02 mm'); await open(page, text); await solve(page); await solved(page);
  await page.reload(); await ready(page, false); d.after = await state(page); d.document = await page.evaluate(t => window.sweepPage.state.text === t, text);
  d.rows = await page.locator('#table .state-done').count(); d.line = await page.textContent('#status'); d.values = await page.inputValue('#values');
  await ended(page); d.end = await state(page);
  return d.after.status === 'running' && d.after.done >= 1 && d.rows >= 1 && d.document && d.values === '0.04, 0.08, 0.12, 0.16, 0.2' && d.end.status === 'done' && d.end.done === 5;
});
await check('restart', async (page, d) => {
  const port = await freePort(); await serve(port); await ready(page, true, `http://127.0.0.1:${port}`);
  await open(page, strip(range(6, 0.03), '0.02 mm')); await solve(page); await solved(page); page.quiet = true;
  await end('SIGKILL'); await page.waitForSelector('#refusal:not([hidden])', {timeout: 15000}); d.lost = await page.textContent('#refusal');
  await serve(port); await ended(page); d.line = await page.textContent('#status'); d.cleared = await page.locator('#refusal').isHidden();
  page.quiet = false; await page.reload(); await ready(page, false); d.again = await page.textContent('#status');
  await page.click('[data-sweep-look="0"]'); await page.waitForSelector('#point-body pre', {state: 'attached', timeout: 10000});
  await solve(page); await solved(page); await page.click('#stop'); await ended(page); await end('SIGTERM');
  return /does not answer/.test(d.lost) && d.cleared && /^Studio was closed while this sweep was running\. [1-5] of 6/.test(d.line) && d.again === d.line;
});
const PLATE = (() => { const t = example('multiphysics_cold_plate3d'); t.mesh.element_size = '1 mm'; t.study = {type: 'sweep', parameter: 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]', values: {unit: 'm/s', values: [0.2, 50, 0.1]}}; return JSON.stringify(t); })();
await check('refused', async (page, d) => {
  const slab = example('multiphysics_heated_slab'); slab.study = {type: 'sweep', parameter: 'physics.heat1.prescribed_temperature.top', values: {unit: 'K', values: [310, -5]}};
  await open(page, JSON.stringify(slab)); d.told = await page.textContent('#told li'); d.disabled = await page.isDisabled('#run');
  await page.fill('#values', '310, 32O'); d.typed = await page.textContent('#values-problem'); d.points = await page.textContent('#preview');
  page.quiet = true; await page.fill('#values', '310, 320, 310'); await page.waitForFunction(() => /^Value 3/.test(document.getElementById('values-problem').textContent), null, {timeout: 8000}); d.twice = await page.textContent('#values-problem'); page.quiet = false;
  await open(page, strip([0.05, 0.1], '0.1 mm'), 'strip.json'); d.ready = await page.isEnabled('#run');
  await page.selectOption('#parameter', ''); d.unpicked = [await page.isDisabled('#run'), await page.textContent('#preview')];
  await open(page, PLATE, 'plate.json'); await solve(page); await ended(page); d.line = await page.textContent('#status');
  d.states = await page.locator('#table tbody td:nth-child(2)').allTextContents(); await page.click('[data-sweep-look="1"]'); d.why = await page.textContent('[data-sweep-why]');
  return /study\.values\[1\]/.test(d.told) && d.disabled && d.typed === '“32O” is not a number.' && d.points === '' && d.ready && d.unpicked.join() === 'true,Choose the value to change; then give its values.' && d.states.join() === 'solved,could not be solved,solved' && d.why.length > 20 && /1 could not be solved\.$/.test(d.line);
});
await check('thirty', async (page, d) => {
  await open(page, strip(range(30, 0.005), '0.1 mm'));
  await page.evaluate(() => { window.__tasks = []; new PerformanceObserver(l => window.__tasks.push(...l.getEntries().map(e => e.duration))).observe({entryTypes: ['longtask']});
    window.__answers = []; const real = window.fetch; window.fetch = async (...a) => { const t = performance.now(), r = await real(...a); if (/runs\/[^/]+(\/result)?$/.test(String(a[0]))) window.__answers.push(performance.now() - t); return r; }; });
  await solve(page); let looks = 0; const until = Date.now() + 120000;      // a page that stopped following says 'running' for ever
  while ((await state(page)).status === 'running' && Date.now() < until) { const b = page.locator('[data-sweep-look]'); const n = await b.count(); if (n) { await b.nth(n - 1).click({timeout: 2000}).catch(() => {}); looks++; } await page.waitForTimeout(250); }
  await ended(page); for (const k of [0, 15, 29]) { await page.click(`[data-sweep-look="${k}"]`); await page.waitForTimeout(150); }
  await page.check('#every'); for (let i = 0; i < 10; i++) { await page.selectOption('#number', {index: i * 5}); await page.waitForTimeout(50); }
  d.maps = []; for (let k = 28; k > 22; k--) { const t = Date.now(); await page.click('#map-back'); await mapped(page, k); d.maps.push(Date.now() - t); }
  d.looks = looks; d.end = await state(page); d.longest = Math.round(Math.max(0, ...await page.evaluate(() => window.__tasks))); d.slowest = Math.round(Math.max(...await page.evaluate(() => window.__answers)));
  d.dots = await page.locator('[data-sweep-dot]').count();
  return d.end.done === 30 && d.longest <= 200 && d.slowest <= 1000 && d.dots === 30 && Math.max(...d.maps) <= 1000;
});
await check('narrow', async (page, d) => {
  const seen = d.seen = {}; await page.selectOption('#language', 'en'); seen.start = await overflow(page);
  await open(page, strip(range(6, 0.03), '0.03 mm')); await page.check('[name=how][value=range]'); seen.range = await overflow(page);
  await page.check('[name=how][value=list]'); await solve(page); await solved(page); seen.running = await overflow(page); await ended(page);
  await page.click('[data-sweep-look="2"]'); await page.waitForSelector('#point-body pre', {state: 'attached'}); for (const s of await page.locator('#point summary').all()) await s.click(); seen.point = await overflow(page);
  await mapped(page, 2); seen.map = await overflow(page);
  await open(page, PLATE, 'plate.json'); seen.plate = await overflow(page); await page.fill('#values', 'x'); seen.problem = await overflow(page);
  return Object.values(seen).every(s => !s.length);
}, {width: 390, height: 844});
await check('words', async (page, d) => {
  const left = d.left = {}; const look = async name => { await page.selectOption('#language', 'ko'); const ko = inKorean(await wordsOf(page)); await page.selectOption('#language', 'en'); const en = inEnglish(await wordsOf(page)); if (ko.length || en.length) left[name] = {ko, en}; };
  await look('runs'); await open(page, JSON.stringify(example('vector_slab_sweep')), 'modes.json'); await look('modes');
  await open(page, JSON.stringify(example('gallery_heated_plate')), 'single.json'); await look('single');
  await open(page, strip(range(6, 0.03), '0.02 mm')); await page.check('[name=how][value=range]'); await look('range'); await page.fill('#count', '1'); await look('problem');
  await page.check('[name=how][value=list]'); await solve(page); await solved(page); await look('running'); await page.click('#stop'); await ended(page); await page.click('[data-sweep-look="0"]'); await page.waitForSelector('#point-body pre', {state: 'attached'}); await look('stopped'); await mapped(page, 0); await look('map');
  await page.uncheck('#keep-fields'); await page.selectOption('#workers', '2').catch(() => {}); await look('choices'); await solve(page); await solved(page); await look('several'); await ended(page); await page.click('[data-sweep-look="0"]'); await page.waitForSelector('#map-none:not([hidden])'); await look('not kept');
  await page.selectOption('#language', 'ko'); await page.reload(); await ready(page, false); d.kept = await page.evaluate(() => document.documentElement.lang);
  await page.selectOption('#language', 'en'); return !Object.keys(left).length && d.kept === 'ko';
});
const BAR = values => { const t = example('multiphysics_joule_thermoelastic_bar3d'); t.study = {type: 'sweep', parameter: 'physics.dc.prescribed_electric_potential.left', values: {unit: 'V', values}}; return JSON.stringify(t); };
const scale = page => page.evaluate(() => { const c = document.querySelector('#map-stage canvas'); return {low: Number(c.dataset.low), high: Number(c.dataset.high), field: c.dataset.field, camera: c.dataset.camera ?? ''}; });
const stored = async (page, k, physics, field) => (await fetch(`${base}/api/sweep/runs/${(await state(page)).run}/points/${k}/field/${physics}/${field}`)).json();
const close = (a, b) => Math.abs(a - b) <= 1e-12 * Math.max(Math.abs(a), Math.abs(b), 1e-300);
await check('maps', async (page, d) => {
  await open(page, BAR([0.05, 0.1, 0.2]), 'bar.json'); await solve(page); await ended(page); await page.click('[data-sweep-look="0"]'); await mapped(page, 0);
  const all = await stored(page, 0, 'structure', 'von_mises_stress'); d.ends = all.every;
  await page.focus('#map-stage canvas'); await page.keyboard.press('ArrowLeft'); await page.keyboard.press('ArrowLeft'); await page.waitForTimeout(100); const first = d.first = await scale(page), turned = await page.locator('#map-stage canvas').screenshot();
  await tabTo(page, '#map-physics'); await page.focus('#map-next'); d.ms = [];
  for (const k of [1, 2]) { const t = Date.now(); await page.keyboard.press('Enter'); await mapped(page, k); d.ms.push(Date.now() - t); const s = await scale(page); d[`at${k}`] = s; if (s.low !== first.low || s.high !== first.high || s.field !== first.field || s.camera !== first.camera) d.moved = k; }
  d.focus = await page.evaluate(() => document.activeElement.id);                                   // the last point: on the button that still works
  for (const k of [1, 0]) { await page.keyboard.press('Enter'); await mapped(page, k); }
  await page.evaluate(() => document.activeElement.blur()); d.back = Buffer.compare(turned, await page.locator('#map-stage canvas').screenshot()) === 0;   // the same view and the same colors again
  await page.uncheck('#map-same'); await page.waitForFunction(() => document.body.dataset.sweepMap.endsWith('/false')); d.own = await scale(page);
  await page.check('#map-same'); await page.selectOption('#map-physics', 'heat'); await page.selectOption('#map-field', 'heat_flux.magnitude'); await page.waitForFunction(() => document.querySelector('#map-stage canvas').dataset.field === 'heat_flux.magnitude'); await page.click('#map-next'); await mapped(page, 1); d.kept = (await scale(page)).field;
  await page.screenshot({path: join(out, 'maps-3d.png'), fullPage: true});
  await open(page, strip([0.1, 0.2], '0.1 mm'), 'strip.json'); await solve(page); await ended(page); await page.click('[data-sweep-look="1"]'); await mapped(page, 1);
  await page.selectOption('#map-physics', 'heat'); await page.selectOption('#map-field', 'temperature'); await page.waitForFunction(() => document.querySelector('#map-stage canvas[data-plane]')?.dataset.field === 'temperature');
  const plane = await stored(page, 1, 'heat', 'temperature'); d.plane = await scale(page);
  const colors = () => page.evaluate(() => { const c = document.querySelector('#map-stage canvas'), g = c.getContext('2d').getImageData(0, 0, c.width, c.height).data, seen = new Set(); for (let i = 0; i < g.length; i += 4) seen.add(g[i] << 16 | g[i + 1] << 8 | g[i + 2]); return seen.size; });
  d.colors = await colors(); await page.click('#map-back'); await mapped(page, 0); d.fewer = await colors();     // a quarter of the rise: fewer of the same colors
  await page.addInitScript(() => { const real = HTMLCanvasElement.prototype.getContext; HTMLCanvasElement.prototype.getContext = function (kind, ...more) { return String(kind).startsWith('webgl') ? null : real.call(this, kind, ...more); }; });
  await open(page, BAR([0.1]), 'bar.json'); await solve(page); await ended(page); page.quiet = true; await page.reload(); await ready(page, false); await page.click('[data-sweep-look="0"]'); await page.waitForSelector('#map-problem:not([hidden])'); d.flat = await page.textContent('#map-problem'); d.numbers = await page.locator('#point-body details').count();
  return close(first.low, all.every.min) && close(first.high, all.every.max) && all.every.points === 3 && !d.moved && Math.max(...d.ms) <= 1000 && d.focus === 'map-back' && d.back && close(d.own.low, all.field.surface.min) && close(d.own.high, all.field.surface.max) && d.kept === 'heat_flux.magnitude'
    && close(d.plane.low, plane.every.min) && close(d.plane.high, plane.every.max) && d.colors > 40 && d.fewer < d.colors && /cannot draw in 3D/.test(d.flat) && d.numbers === 2;
});
await check('goon', async (page, d) => {
  await open(page, strip(range(6, 0.03), '0.02 mm')); await solve(page); await solved(page, 2); await page.click('#stop'); await ended(page); const before = await state(page);
  d.says = await page.textContent('#go-on'); await tabTo(page, '#go-on'); await page.keyboard.press('Enter');
  await page.waitForFunction(() => window.sweepPage.state.result.status === 'running' && document.activeElement.id === 'stop', null, {timeout: 10000}); await ended(page); const after = await state(page);
  d.same = after.run === before.run; d.done = after.done; d.line = await page.textContent('#status'); d.gone = await page.locator('#go-on').isHidden();
  await page.route(/\/api\/sweep\/runs\/[^/]+(\/result)?$/, async route => { const r = await route.fetch(), j = await r.json(); j.status = 'stopped'; j.go_on = {ok: false, reason: 'version'}; j.reduced = {asked: 4, workers: 2, peak_bytes: 5e9, available_bytes: 11e9}; for (const p of [...j.points, ...(j.rows ?? [])].filter((_, i, a) => i % (a.length / (j.rows ? 2 : 1)) === 5)) p.status = 'cancelled'; await route.fulfill({json: j}); });
  await page.reload(); await ready(page, false); d.version = await page.textContent('#run-note'); d.none = await page.locator('#go-on').isHidden(); d.reduced = await page.textContent('#reduced');
  return d.says === `Solve the remaining ${6 - before.done} points` && d.same && d.done === 6 && /^Finished: 6 of 6/.test(d.line) && d.gone && /another version of Studio/.test(d.version) && d.none && d.reduced === '2 points at once instead of 4: one takes up to 5 GB, and 11 GB were free.';
});
await check('several', async (page, d) => {
  const {cores} = await (await fetch(`${base}/api/sweep/machine`)).json(); d.cores = cores; if (cores < 2) return true;
  await open(page, strip(range(6, 0.03), '0.02 mm')); await page.selectOption('#workers', '2'); d.note = await page.textContent('#workers-note'); await page.uncheck('#keep-fields'); await page.waitForFunction(() => window.sweepPage.state.check.save_fields === false && !document.getElementById('run').disabled);
  const saved = JSON.parse((await download(page, () => page.click('#save-document'))).toString('utf8')); d.results = saved.results;
  await solve(page); await page.waitForFunction(() => window.sweepPage.state.result.now?.points?.length === 2, null, {timeout: 30000}); d.line = await page.textContent('#status'); d.both = await page.locator('#table .state-solving').count();
  await ended(page); d.end = await page.textContent('#status'); await page.click('[data-sweep-look="1"]'); await page.waitForSelector('#map-none:not([hidden])'); d.why = await page.textContent('#map-none');
  return /of memory are free now|cannot tell/.test(d.note) && d.results.save_fields === false && /^\d of 6 points have ended; solving points \d, \d$/.test(d.line) && d.both === 2 && /^Finished: 6 of 6/.test(d.end) && /did not keep its distributions/.test(d.why);
});
await check('links', async (page, d) => {
  await page.goto(`${base}/workspace`); await page.waitForFunction(() => document.querySelector('#cad-language option[value=ko]'), null, {timeout: 20000}); await page.evaluate(() => { document.getElementById('workspace-tools').open = true; });
  d.opened = []; const text = p => page.textContent(`#workspace-tools a[href="${p}"]`); d.en = [await text('/sweep'), await text('/fit')]; await page.selectOption('#cad-language', 'ko'); await page.waitForTimeout(300); d.ko = [await text('/sweep'), await text('/fit')];
  for (const p of ['/sweep', '/fit']) { const [next] = await Promise.all([page.context().waitForEvent('page'), page.click(`#workspace-tools a[href="${p}"]`)]); await next.waitForLoadState(); d.opened.push(new URL(next.url()).pathname); await next.close(); }
  await page.selectOption('#cad-language', 'en'); return d.opened.join() === '/sweep,/fit' && d.ko.every(t => /[가-힣]/.test(t)) && d.en.every(t => !/[가-힣]/.test(t));
});
await check('file', async (page, d) => {
  const text = `${JSON.stringify(example('multiphysics_joule_thermoelastic_strip'), null, 3).replace('"300 K"', '"3.00e2 K"')}\r\n`;
  await open(page, text, 'mine.json'); d.same = (await download(page, () => page.click('#save-document'))).toString('utf8') === text;
  await page.selectOption('#parameter', VOLTAGE); await page.check('[name=how][value=range]'); await page.fill('#from', '0.05'); await page.fill('#to', '0.3'); await page.fill('#count', '4'); await page.selectOption('#unit', 'V');
  await page.waitForFunction(() => /^4 points: 0\.05 V, .* 0\.3 V$/.test(document.getElementById('preview').textContent), null, {timeout: 8000});
  const saved = (await download(page, () => page.click('#save-document'))).toString('utf8'); d.study = JSON.parse(saved).study; d.digits = saved.includes('"3.00e2 K"');
  return d.same && d.digits && d.study.parameter === VOLTAGE && d.study.values.values[0] === 0.05 && d.study.values.values[3] === 0.3 && d.study.values.values.length === 4;
});
await browser.close(); await end('SIGTERM'); rmSync(kept, {recursive: true, force: true});
writeFileSync(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
