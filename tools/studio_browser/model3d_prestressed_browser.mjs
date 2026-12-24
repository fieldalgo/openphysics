// Real-browser check of the 3D page's Natural frequencies under load: documents opened with File › Open, run there, and
// the shown values against simcase's own run of the same file.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and, as PYTHON (default
// python), an interpreter with simcase. From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8770 &
//   node tools/studio_browser/model3d_prestressed_browser.mjs http://127.0.0.1:8770 out-dir
// Checks, registered before the implementation (SP4, SP6, SP7, SP8, SP10, SP12, SP14, SP15, SP17; 2026-12-23):
//  T  the example: the frequency table and the static state are the summary's to the shown digits; every mode and every
//     quantity of both views draws; a cut and a probe answer.
//  W  loads of 0.99 and 1.01 times the load that buckles the bar on its static supports: at 1.01 the notice stands above
//     the table, no frequency is shown without its mark (settings, tree, messages, results, compare, CSV files), and
//     nothing about the run is green or says "complete"; at 0.99 none of it.
//  B  a run belongs to the document it started with: an edit while it runs, a refusal of the solve with an edit after it,
//     Undo, and Run again straight after Cancel.
//  C  Cancel while it solves: no run is left, the server's process has ended within 2 s.
//  S  save, open in a new page and save again: the same text; every mode and the static state show without a run.
//  V  1440x900, 1280x800 and 390x844: nothing wider than the window. The whole way by keyboard alone.
//  K  the Korean page: the kind's own words are Korean, and a change of the language changes them.
// No page error, console error or refused content in any of them. It writes report.json and screenshots to out-dir and
// exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import {mkdir, readFile, rm, writeFile} from 'node:fs/promises';
import {join, resolve} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8770', out = resolve(process.argv[3] || 'model3d-prestressed-browser');
const only = process.argv[4] || '';                                      // letters of the checks to run, such as WB; all without them
await mkdir(out, {recursive: true});
const example = JSON.parse(await readFile('examples/simcase/prestressed_modes_tension_bar.json', 'utf8'));
const pulled = (mpa, more = {}) => {
  const d = structuredClone(example); d.physics.bar.traction.z1[2] = `${mpa} MPa`; Object.assign(d.physics.bar, more); return d;
};
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail = {}) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`); };
async function solved(name, doc) {
  const file = join(out, name + '.json');
  await writeFile(file, JSON.stringify(doc)); await rm(join(out, name + '-run'), {recursive: true, force: true});
  const done = spawnSync(process.env.PYTHON || 'python', ['-m', 'simcase', 'run', file, '-q', '-o', join(out, name + '-run')], {encoding: 'utf8'});
  if (done.status !== 0) throw new Error(done.stderr.slice(-400));
  return JSON.parse(await readFile(join(out, name + '-run', 'summary.json'), 'utf8'));
}
const browser = await chromium.launch(), problems = [];
async function opened(doc, {lang = 'en', width = 1440, height = 900} = {}) {
  const page = await browser.newPage({viewport: {width, height}});
  page.setDefaultTimeout(30000);
  page.on('pageerror', e => problems.push(String(e)));
  page.on('console', m => { if (m.type() === 'error') problems.push(m.text()); });
  await page.goto(`${base}/workspace?lang=${lang}`);
  await page.waitForSelector('[data-template="physics2d"]');
  await page.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json', buffer: Buffer.from(typeof doc === 'string' ? doc : JSON.stringify(doc))});
  await page.waitForFunction(() => document.querySelector('#m3-run'), null, {timeout: 30000});
  return page;
}
const ready = page => page.waitForFunction(() => { const b = document.querySelector('#m3-run'); return b && !b.disabled; }, null, {timeout: 60000});
async function run(page, n = 1) {
  await ready(page); await page.click('#m3-run');
  await page.waitForSelector(`[data-m3-node="run:${n}"]`, {timeout: 120000});
  await page.waitForSelector('#m3-frequencies');
}
const table = (page, id) => page.$$eval(`${id} tbody tr`, rows => rows.map(r => [...r.children].map(c => c.textContent)));
const field = async (page, node, key, value) => {
  await page.click(`[data-m3-node="${node}"]`);
  await page.fill(`[data-m3-heat="pm"][data-m3-key="${key}"]`, value); await page.press(`[data-m3-heat="pm"][data-m3-key="${key}"]`, 'Tab');
};
const canvas = page => page.$eval('#m3-result-canvas', c => c.toDataURL().length + ':' + c.toDataURL().slice(-400));
const hz = text => { const [, n, u] = /^([\d.]+) (Hz|kHz|MHz)/.exec(text); return Number(n) * {Hz: 1, kHz: 1e3, MHz: 1e6}[u]; };
const six = v => Number(v.toPrecision(6));
const MARK = 'not of a real state';
async function check(name, body) {
  if (only && !only.includes(name[0])) return;
  const before = problems.length;
  let ok = false, detail = {};
  try { ({ok, ...detail} = await body()); } catch (e) { detail = {error: String(e).slice(0, 500)}; }
  record(name, ok && problems.length === before, {...detail, problems: problems.slice(before)});
}

await check('T the example', async () => {
  const s = await solved('example', example), page = await opened(example);
  await run(page);
  const rows = await table(page, '#m3-frequencies'), values = Object.fromEntries(await table(page, '#m3-values')), pictures = new Set(), titles = [];
  const table_ok = rows.length === s.modes.length && rows.every((r, i) => six(hz(r[1])) === six(s.modes[i].frequency.value));
  const state = values['Largest static von Mises stress'].startsWith(`${six(s.static_state.maximum_von_mises_stress.value)} Pa`) && values['Largest static displacement |u|'].startsWith(`${six(s.static_state.maximum_displacement.value)} m`);
  const look = async () => { await page.waitForTimeout(120); pictures.add(await canvas(page)); titles.push(await page.getAttribute('.m3-colourbar', 'aria-label')); };
  for (const m of ['1', '2', '3', '4']) { await page.selectOption('#m3-mode', m); await look(); }
  for (const view of ['mode', 'static']) {
    await page.selectOption('#m3-pre-view', view);
    for (const q of await page.$$eval('#m3-quantity option', o => o.map(x => x.value))) { await page.selectOption('#m3-quantity', q); await look(); }
  }
  const units = titles.slice(8).every(t => /^Static state under the load: .* (m|Pa) \(red\)$/.test(t)) && titles.slice(0, 8).every(t => /relative \(red\)$/.test(t));
  await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '100'); await page.click('#m3-section-go');
  await page.waitForSelector('#m3-cut-bar');
  await page.fill('[data-m3-probe] [name=x]', '5'); await page.fill('[data-m3-probe] [name=y]', '5'); await page.fill('[data-m3-probe] [name=z]', '100');
  await page.click('[data-m3-probe] button'); await page.waitForFunction(() => /Mode 4 \(/.test(document.querySelector("#m3-probe-result").textContent));
  const probe = await page.textContent('#m3-probe-result'), zz = Number(/zz ([\d.e+-]+)/.exec(probe)[1]);
  await page.screenshot({path: join(out, 'example.png')}); await page.close();
  return {ok: table_ok && state && units && pictures.size >= 15 && Math.abs(zz / 1e8 - 1) < 1e-3, rows, values, pictures: pictures.size, titles, probe};
});

const buckling = structuredClone(pulled(-100)); buckling.physics.bar.type = 'mechanics.buckling3d';
buckling.physics.bar.supports = buckling.physics.bar.prestress_supports; delete buckling.physics.bar.prestress_supports; buckling.physics.bar.mode_count = 1;
const critical = -100 * (await solved('buckling', buckling)).modes[0].load_factor.value;
const unmarked = text => [...text.matchAll(/[\d.]+ k?Hz(?! \(not of a real state\))/g)].map(m => m[0]);
await check('W the two sides of the buckling load', async () => {
  const page = await opened(pulled(0.99 * critical));
  await run(page);
  const calm = await page.innerText('body'), calm_ok = !calm.includes(MARK) && /Run 1 complete/.test(calm) && !await page.$('[data-m3-pre-warning]') && !await page.$('[data-run-warnings]');
  await field(page, 'pre:traction:z1', 'traction:z1', `0, 0, ${1.01 * critical} MPa`);
  await run(page, 2);
  const s = await solved('beyond', pulled(1.01 * critical)), said = s.diagnostics.filter(d => d.severity === 'warning');
  const top = async sel => (await page.locator(sel).first().boundingBox()).y;
  const above = await top('[data-m3-pre-warning]') < await top('#m3-frequencies') && await top('[data-run-warnings]') < await top('#m3-frequencies');
  const listed = await page.innerText('[data-run-warnings]'), same = said.length === 1 && said.every(d => listed.includes(d.code) && listed.includes(d.path) && listed.includes(d.message));
  const parts = {settings: await page.innerText('#inspector'), messages: await page.innerText('#mp-messages'), menu: (await page.$$eval('#m3-mode option', o => o.map(x => x.textContent))).join('\n')};
  await page.fill('[data-m3-probe] [name=x]', '5'); await page.fill('[data-m3-probe] [name=y]', '5'); await page.fill('[data-m3-probe] [name=z]', '100');
  await page.click('[data-m3-probe] button'); await page.waitForFunction(() => /Hz/.test(document.querySelector('#m3-probe-result').textContent)); parts.probe = await page.innerText('#m3-probe-result');
  const steps = await page.$$eval('#m3-run-steps li', l => l.map(x => getComputedStyle(x).color)), green = steps.filter(c => { const [r, g, b] = c.match(/\d+/g).map(Number); return g > r && g > b; });
  const complete = /complete|Done/.test(parts.messages + await page.innerText('.m3-run-job'));
  for (const which of ['frequencies', 'shape']) {
    const [file] = await Promise.all([page.waitForEvent('download'), page.click(`[data-m3-modes-csv="${which}"]`)]);
    parts['csv ' + which] = (await readFile(await file.path(), 'utf8')).startsWith('# WARNING W-PRESTRESS-UNSTABLE') ? '' : '1 Hz';
  }
  await page.screenshot({path: join(out, 'beyond.png')});
  parts.tree = await page.innerText('[data-m3-node="run:2"]') + (await page.innerText('[data-m3-node="run:2"]')).includes(MARK);
  await page.click('[data-m3-node="results"]');
  const lists = await page.$$eval('#inspector li', l => l.map(x => x.textContent)); parts.results = lists[1];
  await page.click('[data-page="Compare"]'); await page.waitForSelector('#m3-compare-values');
  const compare = await table(page, '#m3-compare-values'), frequencies = compare.filter(r => /^Frequency/.test(r[0]));
  parts.compare = frequencies.map(r => r[2]).join('\n');
  const compared = frequencies.length === 4 && frequencies.every(r => !r[1].includes(MARK) && r[3] === '—') && /^Run 2: /.test(await page.innerText('[data-m3-pre-warning]'));
  await page.screenshot({path: join(out, 'compare.png')}); await page.close();
  const bare = Object.fromEntries(Object.entries(parts).map(([k, t]) => [k, unmarked(t)]).filter(([, l]) => l.length));
  return {ok: calm_ok && above && same && !green.length && !complete && !Object.keys(bare).length && compared && /true$/.test(parts.tree), critical, calm_ok, above, same, steps, complete, bare, compared, frequencies, lists};
});

await check('B a run belongs to its document', async () => {
  const slow = pulled(100); slow.mesh.element_size = '3 mm';
  const page = await opened(slow), detail = {};
  await ready(page); await page.click('#m3-run'); await page.waitForSelector('#m3-run-cancel');
  await field(page, 'pre:modes', 'modes', '3');                                                   // (a) an edit while it runs
  await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 120000}); await page.waitForSelector('#m3-frequencies');
  detail.a = {rows: (await table(page, '#m3-frequencies')).length, stage: await page.innerText('.m3-stage'), inputs: /inputs have changed/.test(await page.innerText('#inspector')), can_run: await page.isEnabled('#m3-run')};
  await page.click('#undo-edit'); await page.waitForFunction(() => /up to date|No need to run/.test(document.querySelector('#m3-run-why').textContent), null, {timeout: 20000});   // (e)
  detail.undo = await page.innerText('#m3-run-why');
  await field(page, 'pre:traction:z1', 'traction:z1', '0, 0, -9 GPa');                           // (b) refused by the solve
  await ready(page); await page.click('#m3-run'); await page.waitForSelector('[data-m3-run-failure]', {timeout: 120000});
  detail.refused = {message: await page.innerText('[data-m3-run-failure]'), marked: (await page.innerText('#inspector'))};
  await page.click('[data-m3-run-failure] [data-m3-show]'); detail.shown = await page.innerText('#m3-pre-refused');
  await field(page, 'pre:modes', 'modes', '2'); await ready(page);
  await page.click('[data-m3-node="pre"]');                                                        // where the refusal was shown
  detail.after = {failure: await page.$$eval('[data-m3-run-failure]', l => l.length), refused: await page.$$eval('#m3-pre-refused', l => l.length)};
  await page.click('#undo-edit'); await page.waitForSelector('[data-m3-run-failure]', {timeout: 20000});
  await field(page, 'pre:traction:z1', 'traction:z1', '0, 0, 50 MPa'); await ready(page);
  await page.click('#m3-run'); await page.waitForSelector('#m3-run-cancel'); await page.click('#m3-run-cancel'); await page.waitForSelector('#m3-run');   // (d)
  await run(page, 2); detail.d = (await page.$$('[data-m3-node^="run:"]')).length;
  await page.close();
  return {ok: detail.a.rows === 4 && detail.a.inputs && detail.a.can_run && /inputs changed since this run/.test(detail.a.stage) && /at or above the buckling load/.test(detail.refused.message) && /at or above the buckling load/.test(detail.shown) && detail.after.failure === 0 && detail.after.refused === 0 && detail.d === 2, detail};
});

await check('C Cancel ends the solve', async () => {
  const slow = pulled(100); slow.mesh.element_size = '2.5 mm';
  const page = await opened(slow); let id = null;
  page.on('response', async a => { if (a.url().endsWith('/api/model3d/run')) id = (await a.json()).run; });
  await ready(page); await page.click('#m3-run');
  for (let k = 0, step = ''; k < 400 && step !== 'solve'; k++) { step = id ? (await (await page.request.get(`${base}/api/model3d/runs/${id}`)).json()).step : ''; if (step !== 'solve') await page.waitForTimeout(50); }
  await page.waitForTimeout(3000);
  const [reply] = await Promise.all([page.waitForResponse(r => r.url().endsWith('/cancel')), page.click('#m3-run-cancel')]);
  const body = await reply.json(), took = reply.request().timing().responseEnd;
  await page.waitForFunction(() => /Run cancelled; nothing kept/.test(document.body.innerText));
  const runs = (await page.$$('[data-m3-node^="run:"]')).length;
  await ready(page); await page.close();
  return {ok: body.cancelled && body.step === 'solve' && body.solve.exited && took < 2000 && runs === 0, body, took, runs};
});

await check('S save, open and save again', async () => {
  const page = await opened(pulled(1.01 * critical)); await run(page);
  const save = async p => {
    const [file] = await Promise.all([p.waitForEvent('download'), p.evaluate(() => document.querySelector('#menu-export-session').click()).then(() => p.click('dialog[open] button:has-text("Download")'))]);
    return readFile(await file.path(), 'utf8');
  };
  const first = await save(page), calls = [], again = await opened(first);
  again.on('request', r => { if (/\/runs\/|\/run$/.test(r.url())) calls.push(r.url()); });
  await again.click('[data-m3-node="run:1"]'); await again.waitForSelector('#m3-frequencies');
  const text = await again.innerText('#inspector'), pictures = new Set();
  for (const m of ['1', '2', '3', '4']) { await again.selectOption('#m3-mode', m); await again.waitForTimeout(120); pictures.add(await canvas(again)); }
  await again.selectOption('#m3-pre-view', 'static');
  for (const q of ['static_displacement_z', 'static_von_mises_stress', 'static_stress_xz']) { await again.selectOption('#m3-quantity', q); await again.waitForTimeout(120); pictures.add(await canvas(again)); }
  const second = await save(again);
  await page.close(); await again.close();
  return {ok: first === second && pictures.size === 7 && calls.length === 0 && !unmarked(text).length && text.includes(MARK), same: first === second, pictures: pictures.size, calls, bare: unmarked(text)};
});

for (const [width, height] of [[1440, 900], [1280, 800], [390, 844]]) await check(`V ${width}x${height}`, async () => {
  const page = await opened(pulled(1.01 * critical), {width, height}); await run(page);
  const wide = await page.evaluate(() => [document.documentElement.scrollWidth, innerWidth]);
  const over = await page.$$eval('#inspector *', l => l.filter(e => e.getBoundingClientRect().right > document.querySelector('#inspector').getBoundingClientRect().right + 1).map(e => e.tagName + '#' + e.id).slice(0, 5));
  await page.screenshot({path: join(out, `size-${width}.png`)}); await page.close();
  return {ok: wide[0] <= wide[1] && !over.length, wide, over};
});
await check('V by keyboard alone', async () => {
  const page = await opened(pulled(100)); await ready(page);
  const reach = async sel => { for (let k = 0; k < 400; k++) { if (await page.evaluate(s => document.activeElement?.matches(s), sel)) return true; await page.keyboard.press('Tab'); } throw new Error('not reached: ' + sel); };
  await page.focus('[data-m3-node]'); await reach('#m3-run'); await page.keyboard.press('Enter');
  await page.waitForSelector('#m3-frequencies', {timeout: 120000});
  await reach('#m3-mode'); await page.keyboard.press('ArrowDown'); await page.waitForFunction(() => document.querySelector('#m3-frequencies tr[aria-current] th')?.textContent === '2');
  const kept = await page.evaluate(() => document.activeElement?.id);
  await reach('[data-m3-probe] [name=x]'); await page.keyboard.type('5'); await page.keyboard.press('Tab'); await page.keyboard.type('5'); await page.keyboard.press('Tab'); await page.keyboard.type('100'); await page.keyboard.press('Enter');
  await page.waitForFunction(() => /Mode 2 \(/.test(document.querySelector('#m3-probe-result').textContent));
  await page.close();
  return {ok: kept === 'm3-mode', kept};
});
await check('K the Korean page', async () => {
  const page = await opened(pulled(1.01 * critical), {lang: 'ko'}); await run(page);
  const text = await page.innerText('#inspector'), job = await page.innerText('.m3-run-job'), dock = await page.innerText('#mp-messages');
  await page.screenshot({path: join(out, 'korean.png')});
  await page.selectOption('#cad-language', 'en'); await page.waitForFunction(m => document.querySelector('#m3-frequencies caption').textContent.includes(m), MARK);
  await page.close();
  return {ok: /실제 상태의 값이 아님/.test(text) && /이 하중은/.test(text) && /끝남/.test(job) && !/완료/.test(job + dock) && /확인할 것 1개/.test(text) && /확인할 것 1개/.test(dock), job, dock};
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
