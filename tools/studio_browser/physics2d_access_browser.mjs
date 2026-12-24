// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page for keyboard and screen-reader readers, in Chromium against a running Studio:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_access_browser.mjs http://127.0.0.1:8765 out-dir
// The porous electrode stepped in time (electrochemistry), at 1440 and 390 pixels:
//  A1 a refused edit by the keyboard: the collector potential's Value typed as "abc" and applied with Enter. The field
//     keeps "abc", has aria-invalid="true" and aria-describedby naming the refusal, which is role=alert just after the
//     field; focus stays on the field. Then "-40 mV" with Enter: accepted, the field is valid and the refusal gone.
//  A2 the lists only choose: with the keyboard on Open example, ArrowDown steps to the porous electrode one option at a
//     time and opens nothing (the page heading's detail is unchanged, focus stays on the list); Tab reaches its Open
//     button, and Enter opens the example, keeps focus on Open and the list shows the open example. ArrowDown on
//     Problem types opens nothing either. After a run, ArrowDown on Colour by and on Colour range redraws the map and
//     keeps focus on the list.
//  A3 text at phone width: at 390 pixels every visible note is at least 12px, and the page heading's detail is at least
//     12px and wraps (not cut: its text fits its box, no ellipsis); at both widths the detail and the notes read at
//     4.5:1 or more, and the page does not scroll sideways.
//  A4 after the run: each warning's row link is at least 24px high; the boundary table's scroller is a region named
//     "Boundaries" with one tab stop; the values table is named by its heading and its row headers have scope="row".
//  A5 targets: the time slider, the two file inputs and the footer's two summaries are at least 24px high.
//  A6 the colour bar: each label is on one line and inside the map's stage.
//  A7 the map's name: the field and its range with the unit once, the colour range choice in words; at t = 0 it names
//     the grey solver's start, for φ₁ the grey outside the porous electrodes.
//  A8 the view help says what Enter does on this page (a value, no streamline seed: the record has no vector field).
//  A9 live regions: a slider step keeps the page's live regions (the same nodes; the step is heard from the slider's
//     own value text, the time beside it is aria-hidden); Enter on the map writes the reading into the same probe line.
//  A10 the cost confirmation is modal: a <dialog> shown with showModal, named, its question as its description; focus
//     starts on Not now; Tab and Shift+Tab never reach a control outside it; Escape (also with focus on the page)
//     declines with "Not run." and focus back on Run; its Run starts the run with focus on Cancel.
//  A11 a valid Apply is announced: "Applied: <the form's legend>." in the inspector's status line and the page's
//     message line (both role=status), focus still on the field.
//  A12 the Over time history's text alternative names the dashed mark's instant and each boundary's value there; its
//     legend and axis title are at least 11.5px.
//  A13 the inspector's fields are named once: no aria-label beside the wrapping label; the name is the visible name
//     (aria-labelledby), and a long unit list (Element size) is the field's description, not its name.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
const require = createRequire(import.meta.url);
const {chromium} = require('playwright');

const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-access-browser';
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const EXAMPLE = /^Tertiary in time: a porous electrode/;
const report = {base, checks: []};
let failed = false;
const record = (name, ok, detail) => { report.checks.push({name, ok, ...detail}); if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 300) => page.waitForTimeout(ms);
// the focused control's name: its aria-label, else the text aria-labelledby names, else its tag
const focusedName = page => page.evaluate(() => { const e = document.activeElement; if (!e || e === document.body) return 'body';
  const by = (e.getAttribute('aria-labelledby') ?? '').split(/\s+/).map(id => document.getElementById(id)?.textContent ?? '').join(' ').trim();
  return e.getAttribute('aria-label') || by || e.tagName; });

const detail = page => page.textContent('#view-detail');
const shown = (page, sel) => page.$eval(sel, s => s.options[s.selectedIndex]?.textContent ?? '');

async function openByKeys(page, pattern, v, seen) {
  const index = await page.waitForFunction(p => [...document.querySelectorAll('[data-p2d-example] option')]
    .findIndex(o => new RegExp(p).test(o.textContent)), pattern.source, {timeout: 30000}).then(h => h.jsonValue());
  const d = {start: await detail(page), steps: []};
  await page.focus('[data-p2d-example]');
  const from = await page.$eval('[data-p2d-example]', s => s.selectedIndex);
  for (let i = from; i < index; i++) {
    await page.keyboard.press('ArrowDown'); await settle(page, 60);
    if (i === from || i === index - 1) d.steps.push({detail: await detail(page), focus: await focusedName(page), choice: await shown(page, '[data-p2d-example]')});
  }
  await page.keyboard.press('Tab'); d.tabbed = await focusedName(page);
  await page.keyboard.press('Enter'); await settle(page, 1500);
  d.opened = {detail: await detail(page), focus: await focusedName(page), choice: await shown(page, '[data-p2d-example]')};
  await page.focus('[data-p2d-type]'); const type = await shown(page, '[data-p2d-type]');
  await page.keyboard.press('ArrowDown'); await settle(page, 400);
  d.typeStep = {detail: await detail(page), focus: await focusedName(page), from: type, choice: await shown(page, '[data-p2d-type]')};
  await page.keyboard.press('ArrowUp'); await settle(page, 200);   // back to the open type
  const ok = d.steps.length === 2 && d.steps.every(x => x.detail === d.start && x.focus === 'SELECT') && EXAMPLE.test(d.steps.at(-1).choice) &&
    d.tabbed === 'Open the chosen example' && /porous electrode/.test(d.opened.detail) && d.opened.focus === 'Open the chosen example' &&
    EXAMPLE.test(d.opened.choice) && d.typeStep.detail === d.opened.detail && d.typeStep.focus === 'SELECT' && d.typeStep.choice !== d.typeStep.from &&
    !seen.pageErrors.length;
  record(`A2 lists only choose ${v.name}`, ok, d);
}
async function viewLists(page, v, seen) {
  await page.focus('[data-p2d-run]'); await page.keyboard.press('Enter');
  await page.waitForSelector('[data-p2d-range]', {timeout: 120000}); await settle(page, 800);
  const d = {};
  for (const sel of ['[data-p2d-field]', '[data-p2d-range]']) {
    await page.focus(sel); const from = await shown(page, sel);
    await page.keyboard.press('ArrowDown'); await settle(page, 400);
    d[sel] = {from, to: await shown(page, sel), focus: await page.evaluate(s => document.activeElement?.matches(s) ?? false, sel)};
  }
  const ok = Object.values(d).every(x => x.focus && x.from !== x.to) && !seen.pageErrors.length;
  record(`A2 view lists keep focus ${v.name}`, ok, d);
}

async function refusedEdit(page, v, seen) {
  const field = '#inspector form [name="Value"]';
  await page.click('[data-p2d-select="collector.right"]'); await page.waitForSelector(field); await settle(page, 400);   // the row takes focus in a frame
  await page.focus(field); await page.keyboard.press('Control+A'); await page.keyboard.type('abc'); await page.keyboard.press('Enter');
  await settle(page, 800);
  const state = () => page.evaluate(sel => {
    const i = document.querySelector(sel), by = i.getAttribute('aria-describedby') ?? '', words = by.split(/\s+/).map(id => document.getElementById(id)).filter(Boolean);
    const label = i.closest('label');
    return {value: i.value, invalid: i.getAttribute('aria-invalid'), describedby: by, words: words.map(w => ({text: w.textContent, role: w.getAttribute('role')})),
      nextToField: !!label && label.nextElementSibling?.id === 'p2d-edit-refusal', refusals: document.querySelectorAll('#inspector [data-p2d-edit-refused]').length,
      statusLines: [...document.querySelectorAll('#inspector p[role="status"][data-p2d-status]')].map(p => p.textContent)};
  }, field);
  const d = {refused: await state(), focusRefused: await focusedName(page)};
  await page.keyboard.press('Control+A'); await page.keyboard.type('-40 mV'); await page.keyboard.press('Enter'); await settle(page, 1200);
  d.accepted = await state(); d.focusAccepted = await focusedName(page);
  const applied = {lines: d.accepted.statusLines, message: await page.textContent('#file-status'), role: await page.getAttribute('#file-status', 'role'),
    legend: await page.$eval('#inspector form legend', l => l.textContent.trim())};
  record(`A11 apply announced ${v.name}`, applied.lines.length === 1 && applied.lines[0] === `Applied: ${applied.legend}.` && applied.message === applied.lines[0] &&
    applied.role === 'status' && /^Value/.test(d.focusAccepted) && !seen.pageErrors.length, applied);
  const r = d.refused, a = d.accepted;
  const ok = r.value === 'abc' && r.invalid === 'true' && /p2d-edit-refusal/.test(r.describedby) &&
    r.words.some(w => /number and a unit/.test(w.text) && w.role === 'alert') && r.nextToField && r.refusals === 1 && !r.statusLines.length &&
    /^Value/.test(d.focusRefused) && a.value === '-40 mV' && a.invalid === null && !/p2d-edit-refusal/.test(a.describedby) && a.refusals === 0 &&
    /^Value/.test(d.focusAccepted) && !seen.pageErrors.length;
  record(`A1 refused edit ${v.name}`, ok, d);
}

async function text(page, v, seen) {
  const d = await page.evaluate(() => {
    const parse = c => c.match(/[\d.]+/g).map(Number);
    const lum = ([r, g, b]) => { const f = x => { x /= 255; return x <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4; }; return 0.2126 * f(r) + 0.7152 * f(g) + 0.0722 * f(b); };
    const bg = e => { for (; e; e = e.parentElement) { const p = parse(getComputedStyle(e).backgroundColor); if (p.length < 4 || p[3] > 0) return p.slice(0, 3); } return [255, 255, 255]; };
    const ratio = e => { const a = lum(parse(getComputedStyle(e).color).slice(0, 3)), b = lum(bg(e)); return +((Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05)).toFixed(2); };
    const size = e => parseFloat(getComputedStyle(e).fontSize);
    const notes = [...document.querySelectorAll('#canvas .note, #inspector .note, .workspace > .note')].filter(e => e.textContent.trim() && e.getClientRects().length);
    const detail = document.getElementById('view-detail'), cs = getComputedStyle(detail);
    return {notes: notes.length, noteSizes: [...new Set(notes.map(size))], noteRatio: Math.min(...notes.map(ratio)),
      detail: {size: size(detail), ratio: ratio(detail), cut: detail.scrollWidth > detail.clientWidth + 1, ellipsis: cs.textOverflow === 'ellipsis' && cs.whiteSpace === 'nowrap',
        text: detail.textContent}, sideways: document.scrollingElement.scrollWidth > innerWidth + 1};
  });
  const phone = v.viewport.width < 600;
  const ok = d.notes > 3 && d.noteRatio >= 4.5 && d.detail.ratio >= 4.5 && !d.detail.cut && !d.sideways && /porous electrode/.test(d.detail.text) &&
    (!phone || (d.noteSizes.every(x => x >= 12) && d.detail.size >= 12 && !d.detail.ellipsis)) && !seen.pageErrors.length;
  record(`A3 text ${v.name}`, ok, d);
}

async function results(page, v, seen) {
  const d = await page.evaluate(() => {
    const scroller = document.querySelector('[data-p2d-boundaries-scroll]'), values = document.querySelector('[data-p2d-values]');
    const named = values?.getAttribute('aria-labelledby'), heads = [...(values?.querySelectorAll('th') ?? [])];
    return {links: [...document.querySelectorAll('[data-p2d-warning-row]')].map(b => Math.round(b.getBoundingClientRect().height)),
      scroller: scroller && {role: scroller.getAttribute('role'), label: scroller.getAttribute('aria-label'), tabindex: scroller.getAttribute('tabindex')},
      valuesName: named ? document.getElementById(named)?.textContent : null, rowHeads: heads.length, scoped: heads.filter(h => h.getAttribute('scope') === 'row').length};
  });
  const ok = d.links.length > 0 && d.links.every(h => h >= 24) && d.scroller?.role === 'region' && d.scroller.label === 'Boundaries' &&
    d.scroller.tabindex === '0' && d.valuesName === 'Values' && d.rowHeads > 3 && d.scoped === d.rowHeads && !seen.pageErrors.length;
  record(`A4 results ${v.name}`, ok, d);
}

async function minors(page, v, seen) {
  // A5 targets
  const t = await page.evaluate(() => { const h = s => [...document.querySelectorAll(s)].filter(e => e.getClientRects().length).map(e => Math.round(e.getBoundingClientRect().height));
    return {slider: h('[data-p2d-time]'), files: h('[data-p2d-file], [data-p2d-session]'), summaries: h('#workspace-tools > summary, #installed-physics > summary')}; });
  record(`A5 targets ${v.name}`, t.slider.length === 1 && t.files.length === 2 && t.summaries.length === 2 && [...t.slider, ...t.files, ...t.summaries].every(x => x >= 24), t);
  // A6 the colour bar
  const bar = () => page.evaluate(() => { const st = document.querySelector('.p2d-stage').getBoundingClientRect();
    return [...document.querySelectorAll('[data-p2d-bar-max], [data-p2d-bar-min]')].map(e => { const r = e.getBoundingClientRect(), lh = parseFloat(getComputedStyle(e).lineHeight);
      return {text: e.textContent, lines: Math.round(r.height / lh), inside: r.left >= st.left - 0.5 && r.right <= st.right + 0.5}; }); });
  const b = await bar();
  record(`A6 colour bar ${v.name}`, b.length === 2 && b.every(x => x.lines === 1 && x.inside) && /^-0\.\d+ V$/.test(b[1].text), {labels: b});
  // A7 the map's name, A9 live regions across a slider step
  const label = () => page.getAttribute('[data-p2d-canvas]', 'aria-label');
  await page.selectOption('[data-p2d-field]', 'electric_potential'); await page.selectOption('[data-p2d-range]', 'all'); await settle(page, 500);   // A2 stepped both
  const m = {last: await label()};
  await page.focus('[data-p2d-time]');
  await page.evaluate(() => { window.__live = [...document.querySelectorAll('#canvas [role=status], #canvas [aria-live]')]; });
  await page.keyboard.press('Home'); await settle(page, 500);
  const live = await page.evaluate(() => ({kept: window.__live.filter(e => e.isConnected).length, of: window.__live.length,
    now: document.querySelectorAll('#canvas [role=status], #canvas [aria-live]').length, valuetext: document.querySelector('[data-p2d-time]').getAttribute('aria-valuetext'),
    timeHidden: document.querySelector('[data-p2d-time-label]')?.getAttribute('aria-hidden'), focus: document.activeElement?.matches('[data-p2d-time]') ?? false}));
  m.first = await label();
  await page.keyboard.press('End'); await settle(page, 400);
  await page.selectOption('[data-p2d-field]', 'electrode_potential'); await settle(page, 500); m.solid = await label();
  await page.selectOption('[data-p2d-field]', 'electric_potential'); await settle(page, 400);
  await page.selectOption('[data-p2d-range]', 'instant'); await settle(page, 400); m.instant = await label();
  await page.selectOption('[data-p2d-range]', 'all'); await settle(page, 400);
  const range = /^φ map: Colour range over all 5 instants: -0\.\d+ to 0 V$/;
  record(`A7 map name ${v.name}`, range.test(m.last) && !/\(V\)/.test(m.last) && m.first.startsWith(`${m.last}; `) && /solver's start, not a solution \(grey\)$/.test(m.first) &&
    /^φ₁ map: Colour range over all 5 instants: .* V; outside the porous electrodes: no solid phase \(grey\)$/.test(m.solid) &&
    /^φ map: Colour range at this instant: -0\.\d+ to 0 V$/.test(m.instant), m);
  // A8 the view help
  const help = {help: await page.textContent('#p2d-view-help'), described: await page.getAttribute('[data-p2d-canvas]', 'aria-describedby'), probe: await page.textContent('[data-p2d-probe]')};
  record(`A8 view help ${v.name}`, help.described === 'p2d-view-help' && /Enter reads a value at the cross/.test(help.help) && !/streamline/.test(help.help) && /Enter/.test(help.probe), help);
  await page.focus('[data-p2d-canvas]'); await page.evaluate(() => { window.__probe = document.querySelector('[data-p2d-probe]'); });
  await page.keyboard.press('Enter'); await settle(page, 400);
  const probe = await page.evaluate(() => ({same: window.__probe.isConnected && window.__probe === document.querySelector('[data-p2d-probe]'), text: window.__probe.textContent,
    live: window.__probe.getAttribute('aria-live'), focus: document.activeElement?.matches('[data-p2d-canvas]') ?? false}));
  record(`A9 live regions ${v.name}`, live.of >= 3 && live.kept === live.of && live.now === live.of && /^t = 0 s \(instant 1 of 5\)$/.test(live.valuetext ?? '') &&
    live.timeHidden === 'true' && live.focus && probe.same && /^φ = /.test(probe.text) && probe.live === 'polite' && probe.focus && !seen.pageErrors.length, {live, probe});
  // A12 the history
  const h = await page.$eval('svg.p2d-history', s => { const scale = s.getBoundingClientRect().width / s.viewBox.baseVal.width, texts = [...s.querySelectorAll('text')];
    return {label: s.getAttribute('aria-label'), axis: +(Number(texts.at(-3)?.getAttribute('font-size')) * scale).toFixed(2), legend: +(Number(texts.at(-1).getAttribute('font-size')) * scale).toFixed(2)}; });
  record(`A12 history ${v.name}`, /: right from .* A\/m, -?[\d.e-]+ A\/m at the mark; left from .* at the mark; the dashed line marks t = 1 s$/.test(h.label) && h.axis >= 11.5 && h.legend >= 11.5, h);
  // A13 fields named once
  await page.click('[data-p2d-select="mesh"]'); await page.waitForSelector('#inspector form input[name]'); await settle(page, 400);
  const f = await page.evaluate(() => { const c = [...document.querySelectorAll('#inspector form input[name], #inspector form select[name]')].filter(e => e.type !== 'hidden');
    const text = ids => (ids ?? '').split(/\s+/).map(id => document.getElementById(id)?.textContent ?? '').join(' ').trim();
    return c.map(e => ({name: text(e.getAttribute('aria-labelledby')), description: text(e.getAttribute('aria-describedby')), ariaLabel: e.getAttribute('aria-label'), wrapped: !!e.closest('label')})); });
  const size = f.find(x => /^Element size/.test(x.name));
  record(`A13 fields named once ${v.name}`, f.length > 0 && f.every(x => x.ariaLabel === null && x.name && x.wrapped) && size?.name === 'Element size' && /pm, nm, .*mil/.test(size.description), {fields: f});
}
async function confirm(page, v, seen) {
  const doc = JSON.parse(await readFile(new URL('../../examples/simcase/electrochemistry_porous_transient.json', import.meta.url), 'utf8'));
  doc.study.time.values = Array.from({length: 401}, (_, k) => k * 0.01); doc.mesh.element_size = '0.015 mm';
  const file = join(out, `a10-${v.name}.json`); await writeFile(file, JSON.stringify(doc));
  await page.setInputFiles('[data-p2d-file]', file); await settle(page, 1500);
  const now = () => page.evaluate(() => { const e = document.activeElement; return !e || e === document.body ? 'body' : [...e.attributes].find(a => a.name.startsWith('data-'))?.name ?? e.tagName; });
  await page.focus('[data-p2d-run]'); await page.keyboard.press('Enter'); await settle(page, 400);
  const d = {dialog: await page.$eval('[data-p2d-confirm]', e => ({tag: e.tagName, modal: e.matches(':modal'), role: e.getAttribute('role'), name: e.getAttribute('aria-label'),
    description: document.getElementById(e.getAttribute('aria-describedby'))?.textContent})).catch(() => null), initial: await now(), tabbed: []};
  for (const key of ['Tab', 'Tab', 'Tab', 'Tab', 'Shift+Tab', 'Shift+Tab', 'Shift+Tab']) { await page.keyboard.press(key); d.tabbed.push(await now()); }
  await page.keyboard.press('Escape'); await settle(page, 400);
  d.escape = {gone: await page.$('[data-p2d-confirm]') === null, focus: await now(), status: await page.textContent('#inspector [data-p2d-status]').catch(() => null), running: await page.$('[data-p2d-running]') !== null};
  await page.keyboard.press('Enter'); await settle(page, 400);   // Run again: the dialog, then Escape with focus on the page
  await page.evaluate(() => document.activeElement?.blur()); await page.keyboard.press('Escape'); await settle(page, 400);
  d.escapeFromPage = {gone: await page.$('[data-p2d-confirm]') === null, focus: await now()};
  await page.keyboard.press('Enter'); await settle(page, 400); await page.focus('[data-p2d-confirm-run]'); await page.keyboard.press('Enter');
  d.started = await page.waitForSelector('[data-p2d-running]', {timeout: 10000}).then(() => true, () => false); await settle(page, 300);
  d.runFocus = await now();
  await page.click('[data-p2d-cancel]'); await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 30000});
  const inside = ['data-p2d-confirm-run', 'data-p2d-confirm-no', 'body'];
  const ok = d.dialog?.tag === 'DIALOG' && d.dialog.modal && d.dialog.role === 'alertdialog' && d.dialog.name === 'Confirm the run' && /^This run takes about \d+ s/.test(d.dialog.description ?? '') &&
    d.initial === 'data-p2d-confirm-no' && d.tabbed.every(x => inside.includes(x)) && d.tabbed.includes('data-p2d-confirm-run') &&
    d.escape.gone && d.escape.focus === 'data-p2d-run' && d.escape.status === 'Not run.' && !d.escape.running && d.escapeFromPage.gone && d.escapeFromPage.focus === 'data-p2d-run' &&
    d.started && d.runFocus === 'data-p2d-cancel' && !seen.pageErrors.length;
  record(`A10 confirmation is modal ${v.name}`, ok, d);
}

async function check(browser, v) {
  const page = await browser.newPage({viewport: v.viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 60000});
  await openByKeys(page, EXAMPLE, v, seen);
  await refusedEdit(page, v, seen);
  await viewLists(page, v, seen);
  await text(page, v, seen);
  await results(page, v, seen);
  await minors(page, v, seen);
  await confirm(page, v, seen);
  await page.close();
}

await mkdir(out, {recursive: true});
const browser = await chromium.launch(process.getuid?.() === 0 ? {args: ['--no-sandbox']} : {});
try {
  for (const v of VIEWPORTS) await check(browser, v);
} catch (e) {
  failed = true; report.error = String(e?.stack ?? e); console.log('FAIL error', e);
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
