// Real-browser check that what is typed into a settings field reaches the model whole, on every page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Run by the validate.yml job studio-3d-faces-browser. It needs Playwright with a Chromium it can launch
// (tools/studio_browser/package.json). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/typing_browser.mjs http://127.0.0.1:8765 [out-dir]
// On each page one field is changed and the next is typed in at a person's pace, while the server's answer to the
// first change is on its way: it comes at once, 0.45 s late, or late and as an error. The second field must keep every
// key and the focus, and the document the page then holds must have both values. The multiphysics page is also typed
// in with an input method (Korean, a composition open when the answer comes). A run that is done meanwhile must not take
// the field either, and a value typed but not applied must stop Save, Export and Run. Exits non-zero if one fails.
import {createRequire} from 'node:module';
import {readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const row = text => page => page.locator('#tree [role=treeitem]', {hasText: text}).first().click();
const node = selector => page => page.locator(selector).first().click();
// page, example, its tree row, the first field and its text, the second field and its text, the key that applies a
// text, and where the document holds the two values
const CASES = [
  ['multiphysics', 'multiphysics_heated_slab', node('[data-mp-node="geometry"]'), '#mp-f-geometry-components-xs-domain-xmin', '-0.6125', '#mp-f-geometry-components-xs-domain-xmax', '0.8125', 'Tab',
    d => [d.geometry.components.xs.domain.xmin, d.geometry.components.xs.domain.xmax]],
  ['3D model', 'conjugate_block_duct3d', node('[data-m3-node="domain"]'), '#m3f-domain-xmin', '1', '#m3f-domain-xmax', '212.5', 'Tab',
    d => { const {domain} = Object.values(d.geometry.components)[0]; return [domain.xmin, domain.xmax]; }],
  ['3D frames', 'frame_portal_lateral_load', node('[data-frame-select="sections"]'), '[data-frame-field="geometry.frame.sections.beam.width"] input', '210 mm',
    '[data-frame-field="geometry.frame.sections.beam.height"] input', '412.5 mm', 'Enter', d => [d.geometry.frame.sections.beam.width, d.geometry.frame.sections.beam.height]],
  ['Plates and shells', 'shell_cross_ply_panel', row('Rectangle'), '#inspector [name="xmin"]', '0.01', '#inspector [name="xmax"]', '0.2125', 'Enter',
    d => [d.geometry.domain.xmin, d.geometry.domain.xmax]],
  ['2D physics', 'flow_channel_post', row('Materials'), '#inspector [name="dynamic_viscosity"]', '1.42 Pa s', '#inspector [name="mass_density"]', '1260.5 kg/m^3', 'Enter',
    d => [d.materials.glycerol.dynamic_viscosity, d.materials.glycerol.mass_density]],
  ['Transient magnetics', 'transient_eddy_busbar_pair', row('Times'), '#inspector [name="stop"]', '0.002 s', '#inspector [name="steps"]', '212', 'Enter',
    d => [d.study.time.values.at(-1) * (d.study.time.unit === 'ms' ? 1e-3 : 1), d.study.time.values.length - 1]],
];
const value = text => { const n = Number(text.replace(/ s$/, '')); return Number.isFinite(n) ? n : text; };
const ANSWERS = {'at once': null, late: false, 'late, an error': true};

async function open(browser, name) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  await page.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json',
    buffer: readFileSync(new URL(`../../examples/simcase/${name}.json`, import.meta.url))});
  await page.waitForFunction(() => /Opened /.test(document.getElementById('file-status').textContent), null, {timeout: 30000});
  await page.waitForTimeout(1200);
  return page;
}
/** every later POST is answered after 0.45 s, as an error if `error` */
const slow = (page, error) => page.route('**/api/**', async route => {
  if (route.request().method() !== 'POST') return route.continue();
  await new Promise(r => setTimeout(r, 450));
  return error ? route.fulfill({status: 500, contentType: 'application/json', body: '{"detail":"late failure"}'}) : route.continue().catch(() => {});
});
/** the document as the page saves it (the page's own Save session, or Export › Model with runs) */
async function held(page) {
  const waiting = page.waitForEvent('download', {timeout: 8000});
  await page.evaluate(() => (document.querySelector('[data-p2d-save],[data-mag-save],[data-shell-save],[data-frame-save]') ?? document.getElementById('menu-export-session')).click());
  await page.waitForTimeout(300);
  if (await page.locator('#save-name-input').isVisible()) await page.keyboard.press('Enter');
  return JSON.parse(readFileSync(await (await waiting).path(), 'utf8')).document;
}
let failed = 0;
const report = [];
const record = (name, ok, detail) => { if (!ok) failed++; report.push({name, ok, ...detail}); console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`); };

const browser = await chromium.launch();
const tasks = [], runs = [];                 // each check has a page of its own; those that run a model go one after the other
for (const [title, name, select, first, a, second, b, key, read] of CASES) {
  for (const [answer, error] of Object.entries(ANSWERS)) tasks.push(async () => {
    const page = await open(browser, name);
    await select(page); await page.waitForTimeout(400);
    if (error !== null) await slow(page, error);
    await page.locator(first).fill(a); await page.locator(first).press(key);
    await page.waitForTimeout(120);
    await page.locator(second).click(); await page.keyboard.press('Control+a');
    await page.keyboard.type(b, {delay: 110});
    const typed = await page.locator(second).inputValue(), focus = await page.locator(second).evaluate(e => e === document.activeElement);
    await page.keyboard.press(key); await page.waitForTimeout(1200);
    const document = read(await held(page).catch(() => null) ?? {geometry: {}, materials: {}, study: {}});
    record(`${title} · answer ${answer}`, typed === b && focus && JSON.stringify(document) === JSON.stringify([value(a), value(b)]), {typed, focus, document});
    await page.close();
  });
}
// a value typed and not applied yet: on the pages with an Apply button, Save (Ctrl+S, File › Export, the page's own
// button) and Run say so and write or start nothing; the text stays, also over an answer; after Apply it is saved
for (const [title, name, select, first, a, second, b, key, read] of CASES.filter(c => c[7] === 'Enter')) tasks.push(async () => {
  const page = await open(browser, name), files = [], started = [];
  page.on('download', d => files.push(d)); page.on('request', r => { if (/\/run$/.test(r.url())) started.push(r.url()); });
  await select(page); await page.waitForTimeout(400);
  const said = [], status = () => page.locator('#file-status').innerText();
  await page.locator(second).fill(b); await page.keyboard.press('Control+s'); await page.waitForTimeout(500); said.push(await status());
  for (const press of ['#menu-export-session', '#save-project', '[data-p2d-save],[data-mag-save],[data-shell-save],[data-frame-save]', '[data-p2d-run],[data-mag-run],[data-shell-run],[data-frame-run]']) {
    await page.evaluate(s => document.querySelector(s).click(), press); await page.waitForTimeout(300); said.push(await status());
  }
  const stopped = !files.length && !started.length && said.every(s => /not applied/.test(s));
  await page.locator(first).fill(a); await page.locator(first).press(key); await page.waitForTimeout(900);
  const kept = await page.locator(second).inputValue();
  await page.locator(second).press(key); await page.waitForTimeout(900);
  const document = read(await held(page).catch(() => null) ?? {geometry: {}, materials: {}, study: {}});
  // the last two are fields of one form on two of the pages: Enter in the first applies both
  record(`${title} · typed, not applied`, stopped && kept === b && JSON.stringify(document) === JSON.stringify([value(a), value(b)]), {files: files.length, runs: started, said, kept, document});
  await page.close();
});
// a run that is done shows its results, but not in place of a field that is being typed in
for (const [title, name, select, second, b, read] of CASES.slice(0, 2).map(([title, name, select, , , ...rest], n) => [title, n ? 'flow_duct_stokes3d' : name, select, rest[0], rest[1], rest[3]])) runs.push(async () => {
  const page = await open(browser, name);
  await select(page); await page.waitForTimeout(400);
  await page.locator(name.startsWith('multi') ? '#run-multiphysics' : '#m3-run').click({timeout: 60000});
  await page.locator(second).click(); await page.keyboard.press('Control+a'); await page.keyboard.type(b.slice(0, 3));
  await page.waitForFunction(() => document.getElementById('breadcrumb').textContent.match(/^Results|Run 1/), null, {timeout: 120000});
  await page.waitForTimeout(600); await page.keyboard.type(b.slice(3), {delay: 60});
  const typed = await page.locator(second).inputValue();
  await page.keyboard.press('Tab'); await page.waitForTimeout(1200);
  const document = read(await held(page))[1];
  record(`${title} · a run done meanwhile`, typed === b && document === value(b), {typed, document});
  await page.close();
});
// the pages that store a value as it is typed, or as its field is left: a run done or refused meanwhile
for (const [title, card, run, field, text] of [['Optical modes', 'optical', '#run-optical', '#shape-w', '505.12'],
  ['Heat transfer', 'heat', '#run-heat', '#inspector [data-heat="width"]', '30.425'], ['Joule heating', 'joule', '#run-joule', '#inspector input[type=number]', '2.145']]) {
  for (const refused of [false, true]) (refused ? tasks : runs).push(async () => {
    const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true}), errors = [];
    page.on('pageerror', e => errors.push(String(e)));
    await page.goto(base + '/workspace'); await page.waitForSelector('[data-model3d-card]');
    await page.locator(`[data-template="${card}"]`).first().click(); await page.waitForTimeout(800);
    if (refused) await slow(page, true);
    let answers = 0; page.on('response', r => { if (/\/api\//.test(r.url())) answers++; });
    await page.locator(run).click(); await page.waitForTimeout(100);
    await page.locator(field).first().click(); await page.keyboard.press('Control+a'); await page.keyboard.type(text.slice(0, -2));
    if (refused) await page.waitForTimeout(1500);
    else await page.waitForFunction(() => document.getElementById('breadcrumb').textContent.startsWith('Results'), null, {timeout: 120000});
    await page.waitForTimeout(400); await page.keyboard.type(text.slice(-2), {delay: 60});
    const typed = await page.evaluate(() => document.activeElement.value);
    await page.keyboard.press('Tab'); await page.waitForTimeout(600);
    const waiting = page.waitForEvent('download', {timeout: 8000});
    await page.evaluate(() => document.getElementById('save-project').click());
    const file = readFileSync(await (await waiting).path(), 'utf8'), numbers = (file.match(/-?\d+(\.\d+)?(e-?\d+)?/g) ?? []);
    record(`${title} · a run ${refused ? 'refused' : 'done'} meanwhile`, typed === text && numbers.includes(text) && answers > 0 && !errors.length, {typed, answers, errors, numbers: numbers.slice(0, 40)});
    await page.close();
  });
}
// Tab alone, from one changed field to the next, where a field is applied as it is left
for (const [title, name, select, first, a, second, b, , read] of CASES.slice(0, 2)) tasks.push(async () => {
  const page = await open(browser, name);
  await select(page); await page.waitForTimeout(400);
  await page.locator(first).click();
  for (const text of [a, b]) { await page.keyboard.press('Control+a'); await page.keyboard.type(text, {delay: 90}); await page.keyboard.press('Tab'); await page.waitForTimeout(40); }
  await page.waitForTimeout(1200);
  const document = read(await held(page));
  record(`${title} · Tab from field to field`, JSON.stringify(document) === JSON.stringify([value(a), value(b)]), {document});
  await page.close();
});
// an input method: the composition is open while the answer comes
tasks.push(async () => {
  const page = await open(browser, 'multiphysics_heated_slab'), cdp = await page.context().newCDPSession(page);
  await slow(page, false);
  const field = page.locator('#inspector [data-mp-text]').first();
  await field.fill('slab'); await field.press('Enter'); await field.focus(); await page.keyboard.press('End');
  const compose = async text => { await cdp.send('Input.imeSetComposition', {text, selectionStart: text.length, selectionEnd: text.length}); await page.waitForTimeout(200); };
  for (const text of ['ㅎ', '하', '한']) await compose(text);
  await cdp.send('Input.insertText', {text: '한'});
  for (const text of ['ㄱ', '그', '글']) await compose(text);
  await cdp.send('Input.insertText', {text: '글'});
  const typed = await field.inputValue();
  await page.keyboard.press('Tab'); await page.waitForTimeout(900);
  const name = (await held(page)).name;
  record('multiphysics · an input method', typed === 'slab한글' && name === 'slab한글', {typed, name});
  await page.close();
});
// one that stops fails, and the others go on
const run = task => task().catch(e => record('a check stopped', false, {error: String(e.stack).slice(0, 600)}));
const all = async list => { while (list.length) await run(list.shift()); };
await Promise.all([runs, tasks, tasks, tasks].map(all));
await browser.close();
if (process.argv[3]) writeFileSync(join(process.argv[3], 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
