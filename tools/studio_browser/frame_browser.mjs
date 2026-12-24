// Real-browser checks of Studio's 3D frames page in the workspace (gate F8).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/frame_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (before measuring), at 1440 × 900 and 390 × 844:
//  F8 open/run   each of the four examples opened, a value edited, run, its results shown: the deformed shape and
//                the six diagrams (static) or the mode list with a selection (modes, buckling), each a drawn canvas;
//                no console error or CSP violation; at 390 × 844 no horizontal scroll and the view inside it.
//  F8 probe      the probe at a drawn station reads a station value and says so.
//  F8 save/open  an unedited example saves as its file; an edited document saved, opened and saved again gives the
//                same bytes; a session saved, opened and saved again gives the same bytes.
//  F8 keyboard   the model tree with the keyboard alone (one tab stop, arrows, Home/End, Enter); Tab moves on from
//                the tree into the settings, and the Run button and the 3D view are reached by Tab.
//  F8 refusal    a refusal shown at the field its path names, its tree row marked.
//  F9 language   (2026-12-23) English to Korean and back on a solved, edited frame: the diagram, its scale, the drawing
//                (every pixel), every number, the text typed into a field and not applied, and the bytes and names of
//                the saved document and session are the same; the words, the message and the probe change.
//  F10 opening   (2026-12-23, after a first-use check) in Korean: a multiphysics document and a frame document without its
//                frame block, opened over a frame, leave no frame on screen; a frame with an unsaved run is replaced only
//                after a question; the card shows the frame as it was left; tab, status line and Ctrl+S know the frame.
//  F11 member    a member removed with its member loads, the page saying what went and what stays; Undo gives the same
//                document back byte for byte and Redo removes it again; the other models' Undo is not touched.
//  F12 undo      an optical width edited, then each page without edits: Undo is off, Ctrl+Z changes nothing, and the
//                width is as edited when the optical model is shown again. No model under the Library is undone.
//  F13 late      a unit switch whose answer is held back while a value is edited, and while another frame is opened,
//                writes nothing; edits that no file holds are asked about; the project's save dialog names the frame.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {createHash} from 'node:crypto';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'frame-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sha = text => createHash('sha256').update(text, 'utf8').digest('hex');
// the example, a value edit (tree group, field path, value)
const CASES = [
  {index: 0, name: 'portal', file: 'frame_portal_lateral_load', group: 'sections', field: 'geometry.frame.sections.beam.height', value: '450 mm', modes: false},
  {index: 1, name: 'cantilever', file: 'frame_cantilever_tip_load', group: 'sections', field: 'geometry.frame.sections.bar.width', value: '120 mm', modes: false},
  {index: 2, name: 'beam-modes', file: 'frame_beam_modes', group: 'study', field: 'physics.frame.mode_count', value: '6', modes: true},
  {index: 3, name: 'column-buckling', file: 'frame_column_buckling', group: 'study', field: 'physics.frame.mode_count', value: '3', modes: true},
];
const DIAGRAMS = ['N', 'Vy', 'Vz', 'T', 'My', 'Mz'];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="frames"]');
  await page.click('[data-template="frames"]');
  await page.waitForSelector('[data-frame-run]', {timeout: 30000});
  await page.waitForSelector('[data-frame-example] option[value="3"]', {state: 'attached', timeout: 30000});
  return {page, seen};
}
/** pixels of the WebGL canvas that differ from its background */
const drawnPixels = page => page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 251) + Math.abs(d[i + 1] - 252) + Math.abs(d[i + 2] - 253) > 24) n++; return n; });
const settle = page => page.waitForTimeout(300);
/** the drawn pixel nearest the canvas centre, in page coordinates */
const drawnSpot = page => page.$eval('[data-frame-canvas]', cv => { const c = document.createElement('canvas'); c.width = cv.width; c.height = cv.height;
  const g = c.getContext('2d'); g.drawImage(cv, 0, 0); const d = g.getImageData(0, 0, c.width, c.height).data, r = cv.getBoundingClientRect();
  let best = null; for (let y = 0; y < c.height; y += 2) for (let x = 0; x < c.width; x += 2) { const i = 4 * (y * c.width + x);
    if (d[i + 1] > d[i] + 40 && d[i + 1] > d[i + 2]) { const q = (x - c.width / 2) ** 2 + (y - c.height / 2) ** 2;     // a green diagram pixel
      if (!best || q < best.q) best = {q, x: r.left + x * r.width / c.width, y: r.top + y * r.height / c.height}; } }
  return best; });

async function save(page, selector, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click(selector)]);
  const file = join(out, name);
  await download.saveAs(file);
  return {file, text: await readFile(file, 'utf8')};
}

async function runCase(browser, viewport, c) {
  const {page, seen} = await openPage(browser, viewport);
  const detail = {viewport};
  await page.selectOption('[data-frame-example]', String(c.index));
  await page.waitForSelector('[data-frame-canvas]', {timeout: 30000}); await page.waitForTimeout(800);
  if (viewport.width > 400) {                       // an unedited example saves as its file
    await page.click('[data-frame-select="document"]'); await settle(page);
    const saved = await save(page, '[data-frame-save-document]', `${c.name}-unedited.json`);
    detail.unedited = saved.text === await readFile(`examples/simcase/${c.file}.json`, 'utf8');
  }
  await page.click(`[data-frame-select="${c.group}"]`); await settle(page);
  const form = `[data-frame-field="${c.field}"]`;
  await page.fill(`${form} [name="value"]`, c.value);
  await page.click(`${form} button[type="submit"]`); await page.waitForTimeout(800);
  detail.estimate = await page.textContent('[data-frame-estimate]').catch(() => null);
  const t0 = Date.now();
  await page.click('[data-frame-run]');
  await page.waitForSelector(c.modes ? '[data-frame-modes]' : '[data-frame-end-rows]', {timeout: 180000});
  detail.runSeconds = (Date.now() - t0) / 1000;
  await page.waitForTimeout(500);
  detail.drawn = {};
  if (c.modes) {
    detail.drawn.mode1 = await drawnPixels(page);
    const label1 = await page.textContent('[data-frame-scale-label]');
    await page.check('[data-frame-mode][value="1"]'); await settle(page);
    detail.drawn.mode2 = await drawnPixels(page);
    detail.modeLabels = [label1, await page.textContent('[data-frame-scale-label]')];
    detail.modeRows = await page.$$eval('[data-frame-modes] tr', rs => rs.length - 1);
  } else {
    for (const show of ['deformed', ...DIAGRAMS]) {
      await page.selectOption('[data-frame-show]', show); await settle(page);
      detail.drawn[show] = await drawnPixels(page);
    }
    await page.selectOption('[data-frame-show]', 'My'); await settle(page);
    await page.$eval('[data-frame-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
    const spot = await drawnSpot(page);
    if (spot) { await page.mouse.move(spot.x, spot.y); await settle(page); }
    detail.probe = await page.textContent('[data-frame-probe]');
    detail.scaleLabel = await page.textContent('[data-frame-scale-label]');
    detail.tables = await page.$$eval('[data-frame-end-rows] tr', rs => rs.length - 1);
  }
  detail.canvasInside = await page.$eval('[data-frame-canvas]', cv => { const r = cv.getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth + 0.5; });
  detail.csp = await page.evaluate(() => window.__csp);
  detail.console = seen.console; detail.pageErrors = seen.pageErrors;
  detail.hscroll = await page.evaluate(() => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1);
  await page.screenshot({path: join(out, `${c.name}-${viewport.width}.png`), fullPage: false});
  const drawnOk = Object.values(detail.drawn).every(n => n > 500);
  const resultsOk = c.modes ? /^Mode 1: × /.test(detail.modeLabels[0]) && /^Mode 2: × /.test(detail.modeLabels[1]) && detail.modeRows >= 2
    : /, station .* m from its start: .* \(a station value; nothing between stations is computed\)/.test(detail.probe ?? '') &&
      /^Diagram My: 1 kN m = .* m$/.test(detail.scaleLabel) && detail.tables >= 2;
  const ok = !detail.console.length && !detail.pageErrors.length && !detail.csp.length && drawnOk && resultsOk &&
    (viewport.width > 400 ? detail.unedited : (!detail.hscroll && detail.canvasInside));
  record(`F8 open/run ${c.name}-${viewport.width}`, ok, detail);
  if (viewport.width > 400) {
    await page.click('[data-frame-select="document"]'); await settle(page);
    const one = await save(page, '[data-frame-save-document]', `${c.name}-edited.json`);
    await page.setInputFiles('[data-frame-file]', one.file); await page.waitForTimeout(1200);
    await page.click('[data-frame-select="document"]'); await settle(page);
    const two = await save(page, '[data-frame-save-document]', `${c.name}-edited-2.json`);
    const edited = JSON.parse(one.text), path = c.field.split('.');
    let v = edited; for (const k of path) v = v?.[k];
    const s1 = await save(page, '[data-frame-save]', `${c.name}-session.json`);
    await page.setInputFiles('[data-frame-session]', s1.file); await page.waitForTimeout(1500);
    const s2 = await save(page, '[data-frame-save]', `${c.name}-session-2.json`);
    const session = JSON.parse(s1.text);
    record(`F8 save/open ${c.name}`, sha(one.text) === sha(two.text) && String(v) === c.value && session.version === 1 &&
      session.application === 'frames' && sha(s1.text) === sha(s2.text),
      {document: sha(one.text), again: sha(two.text), edited: v, session: sha(s1.text), sessionAgain: sha(s2.text), runs: (session.runs || []).length});
  }
  await page.close();
}

async function keyboard(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await page.selectOption('[data-frame-example]', '0'); await page.waitForTimeout(800);
  await page.focus('[data-frame-select][tabindex="0"]');
  const focused = () => page.evaluate(() => document.activeElement?.dataset?.frameSelect ?? null);
  const steps = [];
  await page.keyboard.press('ArrowDown'); steps.push(await focused());
  await page.keyboard.press('End'); steps.push(await focused());
  await page.keyboard.press('Home'); steps.push(await focused());
  for (let i = 0; i < 3; i++) await page.keyboard.press('ArrowDown');
  await page.keyboard.press('Enter'); await page.waitForTimeout(400);
  steps.push(await page.evaluate(() => document.querySelector('[data-frame-select][aria-selected="true"]')?.dataset.frameSelect));
  const stops = await page.$$eval('[data-frame-select]', els => els.filter(e => e.tabIndex === 0).length);
  // Tab order from the selected tree row: into the settings, then on to the run button and the 3D view
  await page.focus('[data-frame-select][tabindex="0"]');
  const order = [];
  for (let i = 0; i < 400 && !(order.includes('run') && order.includes('canvas')); i++) {
    await page.keyboard.press('Tab');
    order.push(await page.evaluate(() => { const e = document.activeElement;
      return e?.matches('[data-frame-run]') ? 'run' : e?.matches('[data-frame-canvas]') ? 'canvas' : e?.closest('#inspector') ? 'settings' : e?.closest('#tree') ? 'tree' : e?.tagName ?? null; }));
  }
  const first = order.findIndex(x => x === 'settings'), run = order.indexOf('run'), canvas = order.indexOf('canvas');
  const ok = JSON.stringify(steps.slice(0, 3)) === JSON.stringify(['nodes', 'units', 'document']) && steps[3] === 'members' && stops === 1 &&
    first === 0 && run > first && canvas > run && !seen.console.length && !seen.pageErrors.length;
  record('F8 keyboard', ok, {steps, stops, order: order.slice(0, 60), first, run, canvas});
  // a refusal at its field: a negative section width
  await page.click('[data-frame-select="sections"]'); await settle(page);
  const form = '[data-frame-field="geometry.frame.sections.beam.width"]';
  await page.fill(`${form} [name="value"]`, '-200 mm'); await page.click(`${form} button[type="submit"]`); await page.waitForTimeout(1000);
  const at = await page.$eval('[data-frame-refused]', e => ({field: e.dataset.frameRefused, text: e.textContent})).catch(() => null);
  const marked = await page.$$eval('[data-frame-select]', els => els.filter(e => e.hasAttribute('data-frame-refused-row')).map(e => e.dataset.frameSelect));
  record('F8 refusal at its field', at?.field === 'geometry.frame.sections.beam.width' && /width must be > 0 m/.test(at?.text ?? '') &&
    JSON.stringify(marked) === JSON.stringify(['sections']), {at, marked});
  await page.screenshot({path: join(out, 'refusal-1440.png')});
  await page.close();
}

async function language(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await page.selectOption('[data-frame-example]', '0'); await page.waitForTimeout(800);
  await page.click('[data-frame-select="sections"]'); await settle(page);
  const field = name => `[data-frame-field="geometry.frame.sections.beam.${name}"]`;
  await page.fill(`${field('height')} [name="value"]`, '450 mm'); await page.click(`${field('height')} button[type="submit"]`); await page.waitForTimeout(800);
  await page.click('[data-frame-run]'); await page.waitForSelector('[data-frame-end-rows]', {timeout: 180000});
  await page.selectOption('[data-frame-show]', 'My'); await settle(page);
  await page.fill('[data-frame-scale-input]', '0.00002'); await page.press('[data-frame-scale-input]', 'Enter'); await settle(page);
  await page.focus('[data-frame-canvas]'); for (const k of ['ArrowLeft', 'ArrowLeft', '+']) await page.keyboard.press(k);
  await page.$eval('[data-frame-canvas]', cv => cv.scrollIntoView({block: 'center'})); await settle(page);
  const spot = await drawnSpot(page); if (spot) await page.mouse.move(spot.x, spot.y);
  await settle(page); await page.mouse.move(2, 2);
  const drawnWidth = await page.inputValue(`${field('width')} [name="value"]`);
  await page.fill(`${field('width')} [name="value"]`, '222 mm');              // typed, not applied
  const state = () => page.evaluate(() => { const at = s => document.querySelector(s);
    const typed = n => at(`[data-frame-field="geometry.frame.sections.beam.${n}"] [name="value"]`).value;
    return {show: at('[data-frame-show]').value, scale: at('[data-frame-scale-input]').value, width: typed('width'), height: typed('height'),
      row: at('[data-frame-select][aria-selected="true"]').dataset.frameSelect, drawing: at('[data-frame-canvas]').toDataURL(),
      numbers: [...document.querySelectorAll('[data-frame-end-rows] td, [data-frame-values] td, [data-frame-stress-rows] td')].map(e => e.textContent).filter(t => /\d/.test(t) && !/^(point|점) /.test(t)).join('|')}; });
  const words = () => page.evaluate(() => ['[data-frame-run]', '[data-frame-probe]', '#file-status', '#view-title'].map(s => document.querySelector(s).textContent));
  const files = async tag => { const session = await save(page, '[data-frame-save]', `language-${tag}-session.json`);
    await page.click('[data-frame-select="document"]'); const doc = await save(page, '[data-frame-save-document]', `language-${tag}.json`); return [sha(session.text), sha(doc.text)]; };
  const before = await state(), en = await words();
  await page.selectOption('#cad-language', 'ko'); await page.waitForTimeout(500);
  const after = await state(), ko = await words(), numbers = t => (t.match(/\d[\d.]*(?:e[+-]?\d+)?/g) || []).sort().join(' ');
  await page.screenshot({path: join(out, 'language-ko-1440.png')});
  await page.fill(`${field('width')} [name="value"]`, drawnWidth);              // a typed value that is not applied stops Save
  const koFiles = await files('ko');
  await page.selectOption('#cad-language', 'en'); await page.waitForTimeout(500);
  const enFiles = await files('en'), left = await page.evaluate(() => /[\uac00-\ud7a3]/.test(['#tree', '#inspector', '#canvas'].map(s => document.querySelector(s).textContent).join('')));
  const changed = Object.keys(before).filter(k => before[k] !== after[k]);
  record('F9 language', !changed.length && before.width === '222 mm' && ko.every((t, i) => /[\uac00-\ud7a3]/.test(t) && !/[\uac00-\ud7a3]/.test(en[i])) &&
    /station/.test(en[1]) && numbers(en[1]) === numbers(ko[1]) && JSON.stringify(koFiles) === JSON.stringify(enFiles) && !left && !seen.console.length && !seen.pageErrors.length,
    {changed, en, ko, koFiles, enFiles, left, console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}

async function opening(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900}), asked = [];
  let answer = false; page.on('dialog', d => { asked.push(d.message()); return answer ? d.accept() : d.dismiss(); });
  const example = async name => JSON.parse(await readFile(new URL(`../../examples/simcase/${name}.json`, import.meta.url), 'utf8'));
  const openFile = async (name, tree) => { await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(tree))}); await page.waitForTimeout(1500); };
  const at = () => page.evaluate(() => ({frame: !!document.querySelector('[data-frame-page]'), title: document.querySelector('#view-title').textContent, said: document.querySelector('#file-status').textContent,
    tab: document.querySelector('.page-tabs [aria-selected="true"]')?.dataset.page, state: document.querySelector('#autosave-status').textContent, rows: document.querySelectorAll('[data-frame-select]').length}));
  await page.selectOption('#cad-language', 'ko'); await page.waitForTimeout(500);
  const steps = {}; steps.first = await at();
  const [saved] = await Promise.all([page.waitForEvent('download'), page.keyboard.press('Control+s')]); steps.saved = saved.suggestedFilename();
  await page.click('[data-frame-select="sections"]'); await settle(page);
  await page.click('[data-frame-run]'); await page.waitForSelector('[data-frame-end-rows]', {timeout: 180000}); steps.run = await at();
  const other = await example('frame_cantilever_tip_load');
  await openFile('kept.json', other); steps.kept = await at();
  answer = true; await openFile('taken.json', other); steps.taken = await at(); steps.asked = asked.slice();
  await page.click('.page-tabs [data-page="Applications"]'); await settle(page); await page.click('[data-template="frames"]'); await page.waitForTimeout(800); steps.card = await at();
  const noBlock = {...other, geometry: {}}; await openFile('no-block.json', noBlock); steps.noBlock = await at();
  await page.click('.page-tabs [data-page="Applications"]'); await settle(page); await page.click('[data-template="frames"]'); await page.waitForTimeout(800); steps.back = await at();
  const flow = await example('flow_channel_post'); await openFile('two.json', {...flow, physics: {...flow.physics, second: {type: 'thermal.steady2d'}}}); steps.two = await at();
  const ko = /[\uac00-\ud7a3]/, onFrame = s => s.frame && s.rows > 0, off = s => !s.frame && s.rows === 0;
  record('F10 opening', onFrame(steps.first) && steps.first.tab === 'Model' && ko.test(steps.first.state) && /\.json$/.test(steps.saved) && /1/.test(steps.run.state) &&
    onFrame(steps.kept) && steps.kept.state === steps.run.state && asked.length === 2 && asked.every(t => ko.test(t)) && onFrame(steps.taken) && steps.taken.state !== steps.run.state &&
    onFrame(steps.card) && off(steps.noBlock) && onFrame(steps.back) && off(steps.two) && !seen.pageErrors.length, {...steps, console: seen.console, pageErrors: seen.pageErrors});
  await page.screenshot({path: join(out, 'opening-1440.png')});
  await page.close();
}

async function member(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900}), steps = {};
  const text = async tag => { await page.click('[data-frame-select="document"]'); return (await save(page, '[data-frame-save-document]', `member-${tag}.json`)).text; };
  const can = () => page.evaluate(() => [!document.querySelector('#undo-edit').disabled, !document.querySelector('#redo-edit').disabled]);
  await page.click('[data-frame-select="loads"]'); await settle(page);
  const form = '[data-frame-op="add_member_load"]'; steps.keys = await page.$$eval(`${form} [name="key"] option`, o => o.map(x => x.textContent));
  await page.selectOption(`${form} [name="member"]`, 'left'); await page.selectOption(`${form} [name="key"]`, 'temperature_change'); await page.fill(`${form} [name="value"]`, '20 K');
  await page.click(`${form} button[type="submit"]`); await page.waitForTimeout(800);
  const before = await text('before'); steps.before = await can();
  await page.click('[data-frame-select="members"]'); await settle(page); steps.help = await page.textContent('[data-frame-remove-help]');
  await page.click('[data-frame-remove="member"][data-name="left"]'); await page.waitForTimeout(800);
  steps.said = await page.textContent('#file-status'); steps.beside = await page.textContent('[data-frame-status]'); steps.refused = await page.$$eval('[data-frame-refused],[data-frame-refused-elsewhere]', e => e.map(x => x.textContent));
  await page.screenshot({path: join(out, 'member-removed-1440.png')});
  const removed = JSON.parse(await text('removed')); steps.after = await can();
  await page.focus('#tree [tabindex="0"]'); await page.keyboard.press('Control+z'); await page.waitForTimeout(800);
  const undone = await text('undone'); steps.undone = await can();
  await page.click('#redo-edit'); await page.waitForTimeout(800); const redone = await text('redone');
  const was = JSON.parse(before), entry = Object.values(removed.physics)[0], old = Object.values(was.physics)[0];
  record('F11 member', !('left' in removed.geometry.frame.members) && old.member_loads.length === 1 && !('member_loads' in entry) && JSON.stringify(entry.held) === JSON.stringify(old.held) &&
    JSON.stringify(entry.nodal_loads) === JSON.stringify(old.nodal_loads) && undone === before && redone === JSON.stringify(removed, null, 2) + '\n' && /1 member load/.test(steps.said) && /holds A now/.test(steps.said) && steps.beside === steps.said &&
    JSON.stringify([steps.before, steps.after, steps.undone]) === '[[true,false],[true,false],[true,true]]' && !seen.console.length && !seen.pageErrors.length, {...steps, console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}

const undoOff = page => page.$eval('#undo-edit', b => b.disabled);
async function pressUndo(page) { await page.evaluate(() => document.activeElement?.blur()); await page.keyboard.press('Control+z'); await page.waitForTimeout(300); }
async function library(page, card) {
  await page.click('.page-tabs [data-page="Applications"]'); await page.waitForTimeout(300);
  if (card) { await page.click(`[data-template="${card}"]`); await page.waitForTimeout(900); }
}

async function undo(browser) {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true}), errors = [], steps = {};
  page.on('pageerror', e => errors.push(String(e)));
  await page.addInitScript(() => { window.showSaveFilePicker = undefined; });
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="optical"]'); await page.click('[data-template="optical"]'); await page.waitForTimeout(600);
  const width = () => page.$eval('#shape-w', e => e.value);
  steps.before = await width(); await page.fill('#shape-w', '640'); await page.press('#shape-w', 'Tab'); await page.waitForTimeout(400);
  steps.edited = await width(); steps.on = !(await undoOff(page));
  const pages = ['plates-shells', 'transient-magnetics', 'physics2d', 'tracing'];
  for (const card of pages) {
    await library(page, card); steps[card] = [await undoOff(page)]; await pressUndo(page);
    await library(page, 'optical'); steps[card].push(await width());
  }
  steps.back = !(await undoOff(page));
  await library(page); steps.optical = [await undoOff(page)]; await pressUndo(page); await library(page, 'optical'); steps.optical.push(await width());
  await pressUndo(page); steps.optical.push(await width()); await page.click('#redo-edit'); await page.waitForTimeout(300); steps.optical.push(await width());
  await library(page, 'frames'); steps.frame = await undoOff(page);
  await page.click('[data-frame-select="members"]'); await page.waitForTimeout(300);
  await page.click('[data-frame-remove="member"][data-name="left"]'); await page.waitForTimeout(700); steps.frameEdited = !(await undoOff(page));
  await library(page); steps.covered = await undoOff(page); await pressUndo(page);
  await page.click('[data-template="frames"]'); await page.waitForTimeout(700); await page.click('[data-frame-select="members"]'); await page.waitForTimeout(300);
  steps.stillRemoved = (await page.$$('[data-frame-remove="member"][data-name="left"]')).length === 0;
  const own = page.waitForEvent('download'); await page.evaluate(() => document.querySelector('#menu-save').click());      // the frame shown is saved itself
  steps.own = (await own).suggestedFilename(); await library(page, 'optical');                 // from another page the project is, without it
  await page.evaluate(() => document.querySelector('#menu-save').click()); await page.waitForTimeout(500);
  steps.left = await page.$eval('#save-name-left', e => (e.hidden ? '' : e.textContent)); await page.click('#save-name-cancel');
  record('F12 undo', steps.edited === '640' && steps.before !== '640' && steps.on && pages.every(c => steps[c][0] === true && steps[c][1] === '640') &&
    steps.back && JSON.stringify(steps.optical) === '[true,"640","500","640"]' && steps.frame && steps.frameEdited && steps.covered && steps.stillRemoved && steps.own.endsWith('.json') && /not in this file/.test(steps.left) && !errors.length, {...steps, errors});
  await page.close();
}

async function late(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900}), asked = [], steps = {};
  let answer = true; page.on('dialog', d => { asked.push(d.message()); return answer ? d.accept() : d.dismiss(); });
  let release = null; await page.route('**/api/form/convert', async route => { await new Promise(r => { release = r; }); await route.continue(); });
  const text = async tag => { await page.click('[data-frame-select="document"]'); return (await save(page, '[data-frame-save-document]', `late-${tag}.json`)).text; };
  const switchUnit = async () => {
    await page.click('[data-frame-select="units"]'); await settle(page);
    const at = await page.$$eval('[data-frame-unit]', s => s.findIndex(x => /height|width/.test(x.dataset.frameUnit) && [...x.options].some(o => o.value === 'cm')));
    steps.menus = await page.$$eval('[data-frame-unit]', s => s.map(x => x.dataset.frameUnit)); steps.at = at;
    const menus = await page.$$('[data-frame-unit]'); await menus[Math.max(at, 0)].selectOption('cm'); await page.waitForTimeout(300); };
  const field = '[data-frame-field="geometry.frame.sections.column.height"]';
  const height = async value => { await page.click('[data-frame-select="sections"]'); await settle(page); await page.fill(`${field} [name="value"]`, value);
    await page.click(`${field} button[type="submit"]`); await page.waitForTimeout(600); };
  await switchUnit(); await height('500 mm'); release(); await page.waitForTimeout(600); steps.said = await page.textContent('#file-status');
  steps.height = JSON.parse(await text('edited')).geometry.frame.sections.column.height;
  await height('510 mm'); steps.state = await page.textContent('#autosave-status');
  answer = false; await page.selectOption('[data-frame-example]', '1'); await page.waitForTimeout(600); steps.kept = (await page.$$(field)).length === 1;
  await switchUnit(); answer = true; await page.selectOption('[data-frame-example]', '1'); await page.waitForTimeout(600); release(); await page.waitForTimeout(600);
  steps.sections = Object.keys(JSON.parse(await text('other')).geometry.frame.sections);
  await page.selectOption('[data-frame-example]', '2'); await page.waitForTimeout(600);
  record('F13 late', /none was written/.test(steps.said) && steps.height === '500 mm' && /edits that no file holds/.test(steps.state) && steps.kept && asked.length === 2 &&
    asked.every(t => /has edits/.test(t)) && JSON.stringify(steps.sections) === '["bar"]' && !seen.pageErrors.length, {...steps, asked, pageErrors: seen.pageErrors, console: seen.console});
  await page.close();
}

const browser = await chromium.launch();
report.versions = {chromium: browser.version(), node: process.version};
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}])
    for (const c of CASES) await runCase(browser, viewport, c);
  await keyboard(browser);
  await language(browser);
  await opening(browser);
  await member(browser);
  await undo(browser);
  await late(browser);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
