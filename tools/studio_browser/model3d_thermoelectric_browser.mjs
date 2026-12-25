// Real-browser check of thermoelectric documents on Studio's 3D page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json) and a Python with simcase.
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   PYTHON=python node tools/studio_browser/model3d_thermoelectric_browser.mjs http://127.0.0.1:8769 out-dir
// Checks, registered before the page was written:
//  S4  the four examples opened through the file input: the terminals, heat rates, power and temperatures on the screen
//      are those of `simcase run` on the same file, in the screen's six digits; no page error, no console error;
//  S5  the couple's COP and the generator's efficiency appear only after a side is chosen, with their definition; the
//      hot side of the cooler and a run in time give a reason and no number;
//  S6  a document with a duplicate key is refused in the reader's words and the model that was open stays;
//  S7  Cancel during a solve says so within 2 s, keeps no run, and Run works again;
//  S8  a run's warning is on its page unopened, its notices are folded with their number, both as `simcase run` gives them;
//  S9  a start temperature outside a table written as kelvin is refused with the hint, and its tree row is marked; a
//      current with no steady state ends in the solver's words;
//  S10 an edited current keeps its unit, runs, and Undo restores it; a value without a unit is refused beside its field;
//  S11 on the Korean page no English word is left in the settings pane, the tree's rows of the device, the colour bar and
//      the notice, but the names of the document and of result files; the language can be switched on an open run.
//  S12 (added after the page was written) another document waits for the run that is going, also before the server has named
//      the run, and the page says so; the run comes in; after 16 minutes a run is still followed and Cancel is there.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {mkdir, mkdtemp, readFile, writeFile} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8769';
const out = process.argv[3] || 'model3d-thermoelectric-browser';
const python = process.env.PYTHON || 'python';
const examples = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
await mkdir(out, {recursive: true});
const work = await mkdtemp(join(tmpdir(), 'thermoelectric-'));

const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail = {}) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${ok ? detail.shown ?? '' : JSON.stringify(detail)}`);
};
const six = v => String(Number(Number(v).toPrecision(6)));
const commandLine = async (name, text) => {
  const file = join(work, name + '.json'), folder = join(work, name);
  await writeFile(file, text);
  execFileSync(python, ['-m', 'simcase', 'run', file, '-o', folder], {stdio: 'pipe'});
  return JSON.parse(await readFile(join(folder, 'summary.json'), 'utf8'));
};
const browser = await chromium.launch();
const errorsOf = page => {
  const errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  page.on('console', m => { if (m.type() === 'error' && !/status of 4\d\d/.test(m.text())) errors.push(m.text()); });
  return errors;
};
async function open(page, name, text) {
  await page.setInputFiles('#session-file', {name: name + '.json', mimeType: 'application/json', buffer: Buffer.from(text)});
}
async function start(name, text, lang = 'en') {
  const page = await browser.newPage({viewport: {width: 1440, height: 1000}}), errors = errorsOf(page);
  await page.goto(`${base}/workspace?lang=${lang}`);
  await page.waitForSelector('[data-template="physics2d"]');
  await open(page, name, text);
  await page.waitForSelector('[data-m3-node="te"]', {timeout: 30000});
  return {page, errors};
}
async function run(page, number = 1) {
  await page.waitForSelector('#m3-run:not([disabled])', {timeout: 30000});
  await page.click('#m3-run');
  await page.waitForSelector(`[data-m3-node="run:${number}"]`, {timeout: 90000});
  await page.waitForSelector('#m3-values');
}
const cells = (page, selector) => page.$$eval(`${selector} tbody tr`, rows => rows.map(r => [...r.children].map(c => c.textContent)));

const text = {};
for (const name of ['couple_cooler', 'generator_leg', 'pulse_cooling', 'contact_cooling'])
  text[name] = await readFile(join(examples, `thermoelectric_${name}.json`), 'utf8');

for (const [name, document] of Object.entries(text)) {
  const want = await commandLine(name, document), {page, errors} = await start(name, document);
  await run(page);
  const b = want.balance, last = q => six(q.value ?? q.values.at(-1)), missing = [];
  const terminals = Object.fromEntries((await cells(page, '#m3-te-terminals')).map(([k, v, i]) => [k, [v, i]]));
  for (const f of Object.keys(b.inward_current)) {
    const row = [`${last(b.terminal_electric_potential[f])} V`, `${last(b.inward_current[f])} A`];
    if (JSON.stringify(terminals[f]) !== JSON.stringify(row)) missing.push([f, row, terminals[f]]);
  }
  const heat = Object.fromEntries(await cells(page, '#m3-te-heat'));
  for (const [f, q] of Object.entries(b.outward_heat_rate_by_boundary)) if (heat[f] !== `${last(q)} W`) missing.push([f, last(q), heat[f]]);
  const power = Object.fromEntries(await cells(page, '#m3-te-power'));
  if (power['Electric power in'] !== `${last(b.inward_electric_power)} W`) missing.push(['power', power]);
  if (b.resistor_power && power['Power in the external resistor'] !== `${last(b.resistor_power)} W`) missing.push(['resistor', power]);
  const values = Object.fromEntries(await cells(page, '#m3-values'));
  for (const [label, key] of [['Temperature, highest', 'maximum_temperature'], ['Temperature, lowest', 'minimum_temperature']])
    if (!values[label]?.startsWith(`${last(want[key])} K`)) missing.push([key, last(want[key]), values[label]]);
  for (const [n, c] of Object.entries(want.contact ?? {}))
    for (const [region, lo, hi, mean] of await cells(page, `[data-m3-te-contact="${n}"]`)) {
      const s = c.sides[region], row = ['minimum_temperature', 'maximum_temperature', 'mean_temperature'].map(k => `${last(s[k])} K`);
      if (JSON.stringify([lo, hi, mean]) !== JSON.stringify(row)) missing.push([region, row, [lo, hi, mean]]);
    }
  if (name === 'contact_cooling') {
    await page.selectOption('#m3-quantity', 'heat_flux_magnitude');
    await page.waitForFunction(() => document.querySelector('.m3-cb-title')?.textContent === 'Heat flux |q|');
    await page.fill('#m3-section-at', '0.2'); await page.selectOption('#m3-section-axis', 'x'); await page.click('#m3-section-go');
    await page.waitForSelector('#m3-cut-bar', {timeout: 10000}).catch(() => missing.push('no cut'));
    await page.fill('[data-m3-probe] [name=x]', '0.1'); await page.fill('[data-m3-probe] [name=y]', '0.1'); await page.fill('[data-m3-probe] [name=z]', '1');
    await page.click('[data-m3-probe] button[type=submit]');
    await page.waitForFunction(() => /T = .* K, V = .* V, \|J\|/.test(document.querySelector('#m3-probe-result')?.textContent ?? ''), null, {timeout: 10000}).catch(() => missing.push('no probe'));
  }
  if (name === 'pulse_cooling') {
    await page.$eval('#m3-time-slider', e => { e.value = '14'; e.dispatchEvent(new Event('change', {bubbles: true})); });
    await page.waitForFunction(() => document.querySelector('#m3-time-label')?.textContent.includes('(15/'), null, {timeout: 10000}).catch(() => missing.push('no time'));
    await page.selectOption('#m3-quantity', 'electric_potential');
    await page.waitForFunction(() => document.querySelector('.m3-cb-title')?.textContent === 'Electric potential', null, {timeout: 10000}).catch(() => missing.push('no potential in time'));
    const at = Object.fromEntries((await cells(page, '#m3-te-terminals')).map(([k, v]) => [k, v])).z0, v = `${six(b.terminal_electric_potential.z0.values[13])} V`;
    if (at !== v) missing.push(['potential at time 14', v, at]);
    if (await page.locator('#m3-te-side').count()) missing.push('a run in time offers a figure of merit');
  }
  record(`S4 ${name}`, !missing.length && !errors.length, {missing, errors, shown: `${values['Temperature, lowest']} to ${values['Temperature, highest']}`});
  await page.screenshot({path: join(out, name + '.png')});
  if (name === 'couple_cooler' || name === 'generator_leg') {
    const side = name === 'couple_cooler' ? 'bridge.z1' : 'z1', before = await page.locator('#m3-te-figure').count();
    await page.selectOption('#m3-te-side', side);
    const figure = await page.innerText('#m3-te-figure'), definition = await page.innerText('#m3-te-definition');
    const q = -b.outward_heat_rate_by_boundary[side].value;
    const value = name === 'couple_cooler' ? `Coefficient of performance (COP) = ${six(q / b.inward_electric_power.value)}` : `Efficiency = ${six(100 * b.resistor_power.value / q)} %`;
    let ok = before === 0 && figure === value && definition.includes(`(${side}):`) && definition.includes('÷');
    if (name === 'couple_cooler') {
      await page.selectOption('#m3-te-side', 'pad_n.z0');
      ok &&= (await page.innerText('#m3-te-figure')).startsWith('No heat enters through this side');
    }
    record(`S5 ${name}`, ok, {figure, value, definition, shown: `${figure} · ${definition}`});
  }
  await page.close();
}
{
  const {page, errors} = await start('kept', text.contact_cooling);
  await open(page, 'twice', text.generator_leg.replace('"initial_temperature":', '"initial_temperature": "300 K", "initial_temperature":'));
  await page.waitForFunction(() => /Session open failed: .*initial_temperature/.test(document.body.innerText), null, {timeout: 15000}).catch(() => {});
  const said = (await page.innerText('body')).split('\n').find(l => /Session open failed/.test(l)) ?? '';
  const kept = await page.locator('[data-m3-node="te:contact:solder"]').count();
  record('S6', /initial_temperature/.test(said) && kept === 1 && !errors.length, {said, kept, errors, shown: said});
  await page.close();
}
{
  const long = JSON.parse(text.contact_cooling);
  long.mesh.element_size = '0.04 mm';
  const {page, errors} = await start('long', JSON.stringify(long));
  await page.waitForSelector('#m3-run:not([disabled])'); await page.click('#m3-run');
  await page.waitForFunction(() => /Solving/.test(document.querySelector('#m3-run-steps li.current')?.textContent ?? ''), null, {timeout: 60000});
  await page.waitForTimeout(1500);
  const t0 = Date.now(); await page.click('#m3-run-cancel');
  await page.waitForFunction(() => /Run cancelled/.test(document.querySelector('#mp-messages')?.textContent ?? ''), null, {timeout: 5000}).catch(() => {});
  const seconds = (Date.now() - t0) / 1000, runs = await page.locator('[data-m3-node^="run:"]').count();
  await open(page, 'again', text.generator_leg); await page.waitForSelector('[data-m3-node="te:prescribed_temperature:z1"]'); await run(page);
  record('S7', seconds <= 2 && runs === 0 && !errors.length, {seconds, runs, errors, shown: `${seconds} s`});
  await page.close();
}
{
  const {page, errors} = await start('celsius', text.generator_leg.replace('"initial_temperature": "380 K"', '"initial_temperature": "25 K"'));
  await page.waitForSelector('[data-m3-run-refusal]', {timeout: 15000}).catch(() => {});
  const said = await page.innerText('#mp-messages'), marked = await page.locator('[data-m3-node="te:other"].has-problem').count(), off = await page.locator('#m3-run[disabled]').count();
  await page.screenshot({path: join(out, 'celsius.png')});
  const hot = JSON.parse(text.contact_cooling), stack = hot.geometry.components.device;      // two legs, too large a current
  delete hot.physics.cooler.contact;
  stack.features[0].layers = [{name: 'a', thickness: 0.8, material: 'p_type'}, {name: 'b', thickness: 0.8, material: 'n_type'}]; stack.domain.zmax = 1.6;
  hot.materials = {p_type: hot.materials.p_type, n_type: {electrical_conductivity: '5e4 S/m', thermal_conductivity: '3 W/(m K)', seebeck_coefficient: '-150 uV/K'}};
  hot.physics.cooler.inward_current = {z0: '3 A'}; hot.physics.cooler.prescribed_temperature = {z0: '300 K', z1: '300 K'};
  await open(page, 'hot', JSON.stringify(hot)); await page.waitForSelector('[data-m3-node="te:inward_current:z0"]');
  await page.waitForSelector('#m3-run:not([disabled])'); await page.click('#m3-run');
  await page.waitForSelector('[data-m3-run-failure]', {timeout: 90000}).catch(() => {});
  const end = await page.innerText('#mp-messages');
  record('S9', said.includes('"25 degC"') && said.includes('not extrapolated') && marked === 1 && off === 1 && /no steady state was found/.test(end) && /ower the current/.test(end) && !errors.length,
    {said, marked, off, end, errors, shown: said.trim().slice(0, 160)});
  await page.close();
}
{
  // a conductivity outside its usual range: the warning is on the page without opening anything, the notices are folded
  const strange = JSON.parse(text.contact_cooling), missing = [];
  strange.materials.copper.thermal_conductivity = '1e6 W/(m K)';
  const want = (await commandLine('strange', JSON.stringify(strange))).diagnostics, told = kind => want.filter(d => d.severity === kind);
  const {page, errors} = await start('strange', JSON.stringify(strange));
  await run(page);
  const lines = await page.locator('[data-run-warnings] li').allInnerTexts();
  if (lines.length !== told('warning').length || !lines.length || !(await page.locator('[data-run-warnings] li').first().isVisible())) missing.push(['warnings', lines]);
  for (const d of told('warning')) if (!lines.some(l => l.includes(d.code) && l.includes(d.path) && l.includes(d.message))) missing.push(d);
  const fold = page.locator('#m3-te-notices');
  if (!(await fold.locator('summary').innerText()).includes(`(${told('info').length})`) || await fold.locator('li').first().isVisible()) missing.push('the notices are not folded');
  await fold.locator('summary').click();
  const notices = await fold.locator('li').allInnerTexts();
  if (notices.length !== told('info').length || !told('info').every((d, k) => notices[k] === `${d.code} · ${d.path}: ${d.message}`)) missing.push(['notices', notices]);
  await page.selectOption('#cad-language', 'ko');
  await page.waitForFunction(() => document.querySelector('[data-run-warnings]')?.innerText.includes('이 실행의 경고'), null, {timeout: 5000}).catch(() => missing.push('the warning stays English on the Korean page'));
  await page.screenshot({path: join(out, 'warnings.png')});
  record('S8', !missing.length && !errors.length, {missing, errors, shown: lines[0]});
  await page.close();
}
{
  const {page, errors} = await start('edit', text.contact_cooling), field = '[data-m3-te="inward_current"][data-m3-te-key="z0"]', missing = [];
  await page.click('[data-m3-node="te:inward_current:z0"]');
  await page.fill(field, '0.3'); await page.press(field, 'Tab');
  if (!(await page.locator('.m3-si', {hasText: 'Write a number and its unit'}).count())) missing.push('no problem beside the field');
  if (!(await page.locator('#m3-run[disabled]').count())) missing.push('Run is offered with a draft');
  await page.fill(field, '180 mA'); await page.press(field, 'Tab');
  await page.waitForFunction(() => document.querySelector('[data-m3-node="te:inward_current:z0"]')?.textContent.includes('180 mA'));
  await run(page);
  const changed = JSON.parse(text.contact_cooling); changed.physics.cooler.inward_current.z0 = '180 mA';
  const want = await commandLine('edited', JSON.stringify(changed)), shown = (await cells(page, '#m3-values')).find(r => r[0] === 'Temperature, lowest')[1];
  if (!shown.startsWith(`${six(want.minimum_temperature.value)} K`)) missing.push([shown, want.minimum_temperature.value]);
  await page.click('#undo-edit');
  await page.waitForFunction(() => document.querySelector('[data-m3-node="te:inward_current:z0"]')?.textContent.includes('230 mA'), null, {timeout: 5000}).catch(() => missing.push('no undo'));
  record('S10', !missing.length && !errors.length, {missing, errors, shown});
  await page.close();
}
{
  // names of the document and its regions, units, signs of quantities and the file format's name may stay
  const names = /\b(summary\.json|fields\.npz|thermoelectric_\w+|CSV|JSON|COP|temperature_table|solder|copper|p_type|n_type|leg|pad_[np]|bridge|deg[CF]|mm|mA|mOhm|Ohm|uV|cm|Domain|x|y|z)\b/g;
  const left = [], {page, errors} = await start('korean', text.contact_cooling, 'ko');
  const look = async where => {
    for (const selector of ['#inspector', '[data-m3-node^="te"]', '[data-m3-node="study"]', '.m3-colourbar', '#m3-surface-span', '#mp-messages', '#breadcrumb', '#sequence'])
      for (const t of await page.locator(selector).allInnerTexts())
        for (const w of t.replace(names, '').match(/[A-Za-z]{3,}/g) ?? []) left.push([where, selector, w]);
  };
  for (const node of ['te', 'te:inward_current:z0', 'te:contact:solder', 'te:other', 'materials', 'study']) { await page.click(`[data-m3-node="${node}"]`); await look(node); }
  await run(page); await page.selectOption('#m3-te-side', 'z1'); await look('run');
  await page.screenshot({path: join(out, 'korean.png')});
  await page.selectOption('#cad-language', 'en'); await page.waitForFunction(() => document.querySelector('#inspector')?.innerText.includes('Terminals'), null, {timeout: 5000}).catch(() => left.push('no switch to English'));
  await page.selectOption('#cad-language', 'ko'); await page.waitForFunction(() => document.querySelector('#inspector')?.innerText.includes('단자'), null, {timeout: 5000}).catch(() => left.push('no switch to Korean'));
  await look('switched back');
  await open(page, 'pulse', text.pulse_cooling);
  await page.click('#leave-go');      // the run just made is not saved, so the page asks first
  await page.waitForFunction(() => document.querySelector('[data-m3-node="te:inward_current:z0"]') && !document.querySelector('[data-m3-node="run:1"]')); await run(page); await look('run in time');
  record('S11', !left.length && !errors.length, {left, errors});
  await page.close();
}
{
  const {page, errors} = await start('late', text.generator_leg), cancelled = [];
  let name; const named = new Promise(r => { name = r; });
  await page.route('**/api/model3d/run', async route => { const reply = await route.fetch(); await named; await route.fulfill({response: reply}); }, {times: 1});
  page.on('request', r => { if (/\/runs\/[^/]+\/cancel$/.test(r.url())) cancelled.push(r.url()); });
  await page.waitForSelector('#m3-run:not([disabled])', {timeout: 30000}); await page.click('#m3-run'); await page.waitForTimeout(500);
  // a run that is going holds the page, also before the server has named it: another document waits, and the run comes in
  await open(page, 'pulse', text.pulse_cooling); await page.waitForTimeout(1500);
  const said = (await page.textContent('#file-status')).trim(), pulse = '[data-m3-node="te:inward_current:z0"]', stayed = await page.locator(pulse).count() === 0;
  name(); await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 60000});
  const reached = await page.locator(pulse).count();
  record('S12 a late run', said === 'Wait for the 3D run to finish, or cancel it.' && stayed && reached === 0 && !cancelled.length, {said, stayed, reached, cancelled: cancelled.length});
  await open(page, 'pulse', text.pulse_cooling); await page.click('#leave-go'); await page.waitForSelector(pulse, {timeout: 15000});
  // the clock moved on by 16 minutes during a run that goes on
  await page.route('**/api/model3d/runs/*', async route => { const reply = await route.fetch(), body = await reply.json(); await route.fulfill({response: reply, json: {...body, status: 'running', step: 'solve'}}); });
  await page.waitForSelector('#m3-run:not([disabled])', {timeout: 30000}); await page.click('#m3-run'); await page.waitForSelector('#m3-run-cancel');
  await page.evaluate(() => { const now = Date.now; Date.now = () => now() + 16 * 60 * 1000; }); await page.waitForTimeout(1500);
  const cancel = await page.locator('#m3-run-cancel').count();
  record('S12 a long run', cancel === 1 && !errors.length, {cancel, errors});
  await page.close();
}
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
