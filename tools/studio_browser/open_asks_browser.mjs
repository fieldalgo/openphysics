// Real-browser check that a file opened, or a reload, takes nothing away that no file holds without a word.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Run by the validate.yml job studio-3d-faces-browser, against the server of unsaved_browser.mjs, which checks the same of the
// pages of their own. It needs Playwright with a Chromium it can launch (tools/studio_browser/package.json). From the
// repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/open_asks_browser.mjs http://127.0.0.1:8765 [out-dir]
// One value is changed and applied, and then:
//  same     (multiphysics, 3D model) another file of the kind is opened: Studio asks; Cancel keeps the edit, and Open without
//           saving opens the file; without an edit nothing is asked;
//  save     (3D model) Save, then open writes a file with the edit and opens the other;
//  other    a multiphysics file over edited optical, heat and Joule heating inputs, and the reverse: asked too; a file of a
//           page of its own replaces none of them and asks nothing;
//  project  a project file over an edit of each model of the project: asked;
//  reload   (3D frames, plates and shells, 2D physics, 2D magnetics) the edit comes back from the Library, and a run too.
// Particles and rays: another document asks before a finished run goes. CAD: a depth typed and not applied stops Save, which
// writes again once it is typed back. Korean: the question over an edited 3D model. Exits non-zero if one fails.
import {createRequire} from 'node:module';
import {readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const example = name => readFileSync(new URL(`../../examples/simcase/${name}.json`, import.meta.url), 'utf8');
const row = text => page => page.locator('#tree [role=treeitem]', {hasText: text}).first().click();
const node = selector => page => page.locator('#tree ' + selector).first().click();
// page: how it is opened (a file or a card), its tree row, field and new text, another file of its kind
const PAGES = {
  optical: {card: 'optical', row: node('[data-node="Geometry"]'), field: '#shape-w', text: '512'},
  heat: {card: 'heat', row: node('[data-node="Geometry"]'), field: '#inspector [data-heat="width"]', text: '33'},
  joule: {card: 'joule', row: node('[data-node="Study"]'), field: '#inspector [data-joule="iteration.iteration_limit"]', text: '77'},
  multiphysics: {file: 'multiphysics_heated_slab', row: node('[data-mp-node="geometry"]'), field: '#mp-f-geometry-components-xs-domain-xmax', text: '0.8125', other: 'multiphysics_joule_thermoelastic_strip'},
  '3D model': {file: 'elastic_arm3d', row: node('[data-m3-node="domain"]'), field: '#m3f-domain-xmax', text: '82.5', other: 'conjugate_block_duct3d'},
  '3D frames': {file: 'frame_portal_lateral_load', row: node('[data-frame-select="sections"]'), field: '[data-frame-field="geometry.frame.sections.beam.width"] input', text: '233 mm', other: 'frame_portal_lateral_load'},
  'Plates and shells': {file: 'shell_cross_ply_panel', row: row('Rectangle'), field: '#inspector [name="xmax"]', text: '0.2125', other: 'plate_mindlin_square', run: '[data-shell-run]'},
  '2D physics': {file: 'flow_channel_post', row: row('Materials'), field: '#inspector [name="mass_density"]', text: '1260.5 kg/m^3', other: 'flow_lid_cavity', run: '[data-p2d-run]'},
  '2D magnetics': {file: 'transient_eddy_busbar_pair', row: row('Times'), field: '#inspector [name="steps"]', text: '212', other: 'transient_eddy_busbar_pair', run: '[data-mag-run]'},
};
const OWN = ['3D frames', 'Plates and shells', '2D physics', '2D magnetics'];

const browser = await chromium.launch(), report = [];
let failed = 0;
const checks = [];
const check = (name, work) => { checks.push([name, work]); };
async function perform(name, work) {
  const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true}), page = await context.newPage(), detail = {}, errors = [];
  page.asked = []; page.answer = false;
  page.on('dialog', d => { page.asked.push(d.type() + ': ' + d.message()); return page.answer || d.type() === 'beforeunload' ? d.accept() : d.dismiss(); });
  page.on('pageerror', e => errors.push(String(e)));
  let ok = false;
  try { await page.goto(base + '/workspace'); await page.waitForSelector('[data-model3d-card]'); ok = await work(page, detail) === true && !errors.length; } catch (e) { detail.error = String(e).slice(0, 300); }
  if (!ok) failed++;
  report.push({name, ok, ...detail, errors});
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify({...detail, errors})}`);
  await context.close();
}
const status = page => page.locator('#file-status').innerText();
const choose = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
/** Waits until the page asks something or says that the file is open: the question, or ''. */
async function question(page, before = 0) {
  for (let i = 0; i < 60; i++) {
    const text = await page.evaluate(() => [...document.querySelectorAll('dialog[open]')].map(d => d.innerText.replace(/\s+/g, ' ')).join(' '));
    if (text) return text;
    if (page.asked.length > before) return page.asked.at(-1);
    if (i > 15 && /^(Opened|Model inputs restored)|열었음/.test(await status(page))) return '';
    await page.waitForTimeout(100);
  }
  return '';
}
async function open(page, p) {
  if (p.card) { await page.locator(`[data-template="${p.card}"]`).first().click(); await page.waitForTimeout(700); return; }
  await choose(page, 'first.json', example(p.file)); await page.waitForFunction(() => /^Opened/.test(document.getElementById('file-status').textContent)); await page.waitForTimeout(700);
}
async function value(page, p) { try { await p.row(page); await page.waitForTimeout(200); return await page.locator(p.field).first().inputValue({timeout: 2000}); } catch { return null; } }
async function edit(page, p) { await value(page, p); await page.locator(p.field).first().fill(p.text); await page.locator(p.field).first().press('Enter'); await page.waitForTimeout(700); }
const cancel = async page => { if (await page.locator('dialog[open]').count()) await page.keyboard.press('Escape'); await page.waitForTimeout(200); };
const go = page => page.locator('#leave-confirm[open] #leave-go').click();
async function download(page, act) {
  const waiting = page.waitForEvent('download', {timeout: 6000}).catch(() => null); await act(); await page.waitForTimeout(300);
  if (await page.locator('#save-name-dialog[open]').count()) await page.keyboard.press('Enter');
  const file = await waiting; return file ? readFileSync(await file.path(), 'utf8') : null;
}
async function run(page, p) { await page.locator(p.run).first().click(); await page.waitForFunction(() => /^Run 1 complete/.test(document.getElementById('file-status').textContent), null, {timeout: 60000}); await page.waitForTimeout(300); }

for (const name of ['multiphysics', '3D model']) check(`${name} · same`, async (page, d) => {
  const p = PAGES[name]; await open(page, p); await choose(page, 'again.json', example(p.file)); d.idle = await question(page); await page.waitForTimeout(500);
  await edit(page, p); await choose(page, 'other.json', example(p.other)); d.asked = await question(page); await cancel(page); d.kept = await value(page, p);
  await choose(page, 'other.json', example(p.other)); await question(page);
  if (await page.locator('#leave-confirm[open]').count()) await go(page); else await page.click('#confirm-load');
  await page.waitForTimeout(1200); d.after = await value(page, p);
  return d.idle === '' && !!d.asked && d.kept === p.text && d.after !== p.text;
});
for (const [name, p] of Object.entries(PAGES).filter(([name]) => !OWN.includes(name))) check(`${name} · project`, async (page, d) => {
  await page.locator('[data-template="heat"]').first().click(); await page.waitForTimeout(600);
  const file = await download(page, () => page.keyboard.press('Control+s')); await page.reload(); await page.waitForSelector('[data-model3d-card]');
  await open(page, p); await edit(page, p); await choose(page, 'project.json', file); d.asked = await question(page); await cancel(page); d.kept = await value(page, p);
  await choose(page, 'project.json', file); await question(page); await go(page); await page.waitForTimeout(1000); d.said = await status(page);
  return /edits/.test(d.asked) && d.kept === p.text && /^Opened project/.test(d.said);
});
for (const name of OWN) check(`${name} · reload`, async (page, d) => {
  const p = PAGES[name], work = !!p.run; await open(page, p); await edit(page, p); if (work) await run(page, p); await page.waitForTimeout(1000);
  await page.reload(); await page.waitForSelector('[data-kept-page]'); d.offer = await page.locator('.library-kept').innerText();
  await page.click('[data-kept-page]'); await page.waitForTimeout(1000); d.said = await status(page); d.back = await value(page, p);
  const file = await download(page, () => page.keyboard.press('Control+s')); d.runs = JSON.parse(file).runs?.length ?? 0; await page.waitForTimeout(1000);
  page.asked.length = 0; await page.reload(); await page.waitForSelector('[data-model3d-card]'); await page.waitForTimeout(700); d.after = await page.locator('[data-kept-page]').count(); d.asked = page.asked.slice();
  return d.back === p.text && d.runs === (work ? 1 : 0) && (!work || /1 run/.test(d.offer)) && d.after === 0 && !d.asked.length;      // saved: no record is left
});
check('Particles and rays · run', async (page, d) => {
  await choose(page, 'a.json', example('tracing_electron_gap')); await page.waitForSelector('[data-trace-run]:not([disabled])'); await run(page, {run: '[data-trace-run]'});
  await choose(page, 'b.json', example('tracing_electron_gap')); d.asked = await question(page); await page.waitForTimeout(300); d.said = await status(page);
  return /a run that no file holds/.test(d.asked) && /kept as it is/.test(d.said);
});
for (const name of ['3D model']) check(`${name} · save`, async (page, d) => {
  const p = PAGES[name]; await open(page, p); await edit(page, p); await choose(page, 'other.json', example(p.other)); d.asked = await question(page);
  const file = await download(page, () => page.click('#leave-save')); await page.waitForTimeout(1500); d.wrote = !!file && file.includes(p.text); d.after = await value(page, p); d.said = await status(page);
  return d.wrote && d.after !== p.text && /^Opened/.test(d.said);
});
for (const name of ['optical', 'heat', 'joule']) check(`${name} · other`, async (page, d) => {
  const p = PAGES[name]; await open(page, p); await edit(page, p); await choose(page, 'wall.json', example('layered_wall')); d.asked = await question(page); await cancel(page); d.kept = await value(page, p);
  await choose(page, 'flow.json', example('flow_channel_post')); d.stays = await question(page);         // a page of its own: these inputs stay in the tab
  return /edits/.test(d.asked) && d.kept === p.text && d.stays === '';
});
check('multiphysics · other', async (page, d) => {
  await open(page, PAGES.optical); const inputs = await download(page, () => page.evaluate(() => document.getElementById('save-project').click())); await page.reload(); await page.waitForSelector('[data-model3d-card]');
  const p = PAGES.multiphysics; await open(page, p); await edit(page, p); await choose(page, 'inputs.json', inputs); d.asked = await question(page); await cancel(page); d.kept = await value(page, p);
  return /edits/.test(d.asked) && d.kept === p.text;
});
check('CAD · typed, not applied', async (page, d) => {
  await page.goto(base + '/workspace?card=cad-sketch&fresh=1'); const depth = page.locator('form.cad-feature-params input[type=number]').first(); await depth.waitFor(); const was = await depth.inputValue();
  await depth.fill('7.25'); d.typed = await download(page, () => page.keyboard.press('Control+s')); d.said = await status(page); d.still = await depth.inputValue();
  await depth.fill(was); d.back = await download(page, () => page.keyboard.press('Control+s'));
  return d.typed === null && /Depth \(mm\).*not applied/.test(d.said) && d.still === '7.25' && !!d.back;
});
check('3D model · Korean', async (page, d) => {
  const p = PAGES['3D model']; await open(page, p); await page.selectOption('#cad-language', 'ko'); await page.waitForTimeout(500);
  await edit(page, p); await choose(page, 'other.json', example(p.other)); d.asked = await question(page);
  return /파일에 없는 것/.test(d.asked) && !/Replace|Cancel/.test(d.asked);
});
// three pages at a time, each in a browser context of its own (its own recovery)
await Promise.all([0, 1, 2].map(async () => { while (checks.length) await perform(...checks.shift()); }));
await browser.close();
if (process.argv[3]) writeFileSync(join(process.argv[3], 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
