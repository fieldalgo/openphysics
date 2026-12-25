// Real-browser check that the pages of their own lose nothing typed or changed without a word.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Run by the validate.yml job studio-3d-faces-browser. It needs Playwright with a Chromium it can launch
// (tools/studio_browser/package.json). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/unsaved_browser.mjs http://127.0.0.1:8765 [out-dir]
// On each page (3D frames, plates and shells, 2D physics, transient magnetics): a value typed and not applied is still
// there after another row, another tab and the Library, and stops Save from any row, which then shows it; the words of
// that stop go with what they are about; opening another document of the kind, and a reload, ask before a change that
// no file holds is lost, and only then; Save says when the value it writes is refused. Exits non-zero if one does not.
import {createRequire} from 'node:module';
import {readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const row = text => page => page.locator('#tree [role=treeitem]', {hasText: text}).first().click();
const node = selector => page => page.locator(selector).first().click();
// page, example, the field's row, another row, the field, its text, where the document holds it, a text that the page takes and the
// server refuses (the other pages refuse such a text themselves, and it does not reach the document)
const CASES = [
  ['3D frames', 'frame_portal_lateral_load', node('[data-frame-select="sections"]'), node('[data-frame-select="nodes"]'),
    '[data-frame-field="geometry.frame.sections.beam.width"] input', '233 mm', d => d.geometry.frame.sections.beam.width, 'abc'],
  ['Plates and shells', 'shell_cross_ply_panel', row('Rectangle'), row('Loads'), '#inspector [name="xmax"]', '0.2125', d => String(d.geometry.domain.xmax)],
  ['2D physics', 'flow_channel_post', row('Materials'), node('#tree [role=treeitem]'), '#inspector [name="mass_density"]', '1260.5 kg/m^3', d => d.materials.glycerol.mass_density],
  ['Transient magnetics', 'transient_eddy_busbar_pair', row('Times'), node('#tree [data-mag-select]'), '#inspector [name="steps"]', '212', d => String(d.study.time.values.length - 1)],
];
const text = name => readFileSync(new URL(`../../examples/simcase/${name}.json`, import.meta.url));
let failed = 0;
const report = [];
const record = (name, ok, detail) => { if (!ok) failed++; report.push({name, ok, ...detail}); console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`); };
const browser = await chromium.launch();

async function open(name) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const seen = {page, files: [], asked: [], answer: false};
  page.on('download', d => seen.files.push(d));
  page.on('dialog', d => { seen.asked.push([d.type(), d.message()]); return seen.answer ? d.accept() : d.dismiss(); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  await answered(page, () => again(seen, name));
  return seen;
}
/** opens the example's file with File › Open; on the page of its kind it takes the place of the one shown */
async function again({page}, name) {
  await page.evaluate(() => { document.getElementById('file-status').textContent = ''; });
  await page.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json', buffer: text(name)});
  await page.waitForFunction(() => /Opened |is kept as it is/.test(document.getElementById('file-status').textContent), null, {timeout: 30000});
}
/** does what makes the page ask the server's check of its document, and waits until the answer is drawn */
async function answered(page, act) {
  const answer = page.waitForResponse(r => /\/check$/.test(r.url()), {timeout: 30000});
  await act(); await (await answer).finished();
  await page.waitForTimeout(150);
}
const apply = (page, field) => answered(page, () => page.locator(field).first().press('Enter'));
const status = page => page.locator('#file-status').innerText();
const save = async page => { await page.keyboard.press('Control+s'); await page.waitForTimeout(250); };
const written = async file => { const d = JSON.parse(readFileSync(await file.path(), 'utf8')); return d.document ?? d; };

const tasks = [];
for (const [title, name, mine, other, field, value, read, refused] of CASES) {
  tasks.push(async () => { // a typed value over other rows, tabs and the Library
    const s = await open(name), {page} = s, at = () => page.locator(field).first().inputValue();
    await mine(page); await page.waitForTimeout(300);
    const before = await at();
    await page.locator(field).first().fill(value);
    await other(page); await page.waitForTimeout(300);
    const gone = await page.locator(field).count();
    await save(page);
    const stopped = !s.files.length && /not applied/.test(await status(page)), shown = await page.locator(field).count() ? await at() : null;
    const focus = await page.evaluate(f => document.activeElement === document.querySelector(f), field);
    record(`${title} · Save on another row`, gone === 0 && stopped && shown === value && focus, {gone, stopped, shown, focus, said: await status(page)});
    await other(page); await page.waitForTimeout(300);
    const left = await status(page), panel = await page.locator('#inspector').innerText();
    record(`${title} · the words go with the field`, !/not applied/.test(left) && !/not applied/.test(panel), {left});
    await mine(page); await page.waitForTimeout(200);
    const kept = {};
    for (const tab of ['Results', 'Connections', 'Compare', 'Model']) {
      const button = page.locator(`.page-tabs [data-page="${tab}"]`);
      if (!await button.isVisible() || await button.isDisabled()) continue;
      await button.click(); await page.waitForTimeout(250);
    }
    if (!await page.locator(field).count()) await mine(page);
    kept.tabs = await at();
    await page.locator('.page-tabs [data-page="Applications"]').click(); await page.waitForTimeout(250);
    await page.locator('.page-tabs [data-page="Model"]').click(); await page.waitForTimeout(250);
    if (!await page.locator(field).count()) await mine(page);
    kept.library = await at();
    record(`${title} · other tabs and the Library`, kept.tabs === value && kept.library === value, kept);
    await save(page); const again1 = await status(page);
    await page.locator(field).first().fill(before); await page.waitForTimeout(200);
    record(`${title} · set back by hand`, /not applied/.test(again1) && !/not applied/.test(await status(page)), {again1, after: await status(page)});
    await page.locator(field).first().fill(value); await apply(page, field);
    await save(page);
    const held = s.files.length === 1 ? read(await written(s.files[0])) : null;
    record(`${title} · applied, then saved`, held === value && !s.asked.length, {files: s.files.length, held, asked: s.asked});
    await page.close();
  });
  tasks.push(async () => { // another document of the kind, and a reload
    const s = await open(name), {page} = s;
    await answered(page, () => again(s, name)); const fresh = s.asked.length;
    await mine(page); await page.locator(field).first().fill(value);
    await again(s, name); await page.waitForTimeout(300);
    const typed = s.asked.length, stayed = await page.locator(field).first().inputValue();
    await apply(page, field);
    await again(s, name); const applied = s.asked.length;
    record(`${title} · opening another document asks`, fresh === 0 && typed === 1 && stayed === value && applied === 2 && s.asked.every(a => a[0] === 'confirm'), {fresh, typed, stayed, applied, asked: s.asked});
    await page.reload({timeout: 1000, waitUntil: 'commit'}).catch(() => {}); await page.waitForTimeout(300);
    const asks = s.asked.at(-1)[0] === 'beforeunload' && !!(await page.locator(field).count());
    await save(page); const held = s.files.length === 1 ? read(await written(s.files[0])) : null, n = s.asked.length;
    await again(s, name); const silent = s.asked.length === n;
    await page.reload(); await page.waitForSelector('[data-model3d-card]');
    record(`${title} · a reload asks until it is saved`, asks && held === value && silent && s.asked.length === n, {asks, held, silent, asked: s.asked});
    await page.close();
  });
  if (refused) tasks.push(async () => { // a refused value is written, and Save says so, also when the answer comes after it
    for (const late of [false, true]) {
      const s = await open(name), {page} = s;
      await mine(page); await page.locator(field).first().fill(refused); if (late) await answered(page, async () => { await page.locator(field).first().press('Enter'); await save(page); }); else { await apply(page, field); await save(page); }
      const said = await status(page), held = s.files.length === 1 ? read(await written(s.files[0])) : null;
      record(`${title} · a refused value is saved with a word${late ? ', at once' : ''}`, held === refused && /does not run as it is: ./.test(said), {held, said});
      await page.close();
    }
  });
}
tasks.push(async () => { // the page's own list of examples and its own Open ask too, and yes opens
  const s = await open('shell_cross_ply_panel'), {page} = s;
  await row('Rectangle')(page); await page.locator('#inspector [name="xmax"]').fill('0.2125'); await apply(page, '#inspector [name="xmax"]');
  await page.locator('[data-shell-example]').selectOption('1'); await page.waitForTimeout(400);
  const no = [s.asked.length, await page.locator('[data-shell-example]').inputValue(), await page.locator('#inspector [name="xmax"]').inputValue()];
  s.answer = true; await answered(page, () => page.locator('[data-shell-example]').selectOption('1'));
  const yes = [s.asked.length, await page.locator('#inspector [name="xmax"]').count()];
  record('Plates and shells · the list of examples asks', JSON.stringify([no, yes]) === JSON.stringify([[1, '', '0.2125'], [2, 0]]), {no, yes, asked: s.asked});
  await page.close();
});
tasks.push(async () => { // a ply is moved only when no ply has a value waiting
  const s = await open('shell_cross_ply_panel'), {page} = s, angle = i => page.locator(`[data-shell-ply="${i}"] [name="rotation"]`);
  await page.locator('#tree [role=treeitem]').filter({hasText: /Section|Plies|Layers|Laminate/}).first().click(); await page.waitForTimeout(300);
  await angle(1).fill('33 deg'); await page.locator('[data-shell-ply-remove="0"]').click(); await page.waitForTimeout(250);
  const stopped = await status(page), kept = await angle(1).inputValue();
  for (const button of ['[data-shell-ply-apply="1"]', '[data-shell-ply-remove="0"]']) await answered(page, () => page.locator(button).click());
  record('Plates and shells · a ply with a value waiting', /plies are as they were/.test(stopped) && kept === '33 deg' && await angle(0).inputValue() === '33 deg', {stopped, kept, now: await angle(0).inputValue()});
  await page.close();
});
// each has a page of its own; four at a time
// one that stops (a field that is not there, a question that does not come) fails, and the others go on
const run = task => task().catch(e => record('a check stopped', false, {error: String(e.stack).slice(0, 600)}));
await Promise.all([0, 1, 2, 3].map(async () => { while (tasks.length) await run(tasks.shift()); }));
await browser.close();
if (process.argv[3]) writeFileSync(join(process.argv[3], 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
