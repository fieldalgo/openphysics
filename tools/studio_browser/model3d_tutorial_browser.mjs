// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Keeps docs/packages/simcase/studio_3d_tutorial.md true: it performs the page's steps 1–7 in a real browser and
// asserts that every *italic* span of each numbered section (a quote of the running Studio, by the page's rule) is
// shown by Studio during that step, and that the Korean page quotes the same spans in the same order. Numbers that
// depend on the mesher (class B: Tmax, heat rates, tetrahedron and node counts, the cut's range) are also compared
// with the server's own replies (/record, /cut) at the page's digits; a drift names the sentence and both values.
//   node tools/studio_browser/model3d_tutorial_browser.mjs http://127.0.0.1:8765 out-dir
//   node tools/studio_browser/model3d_tutorial_browser.mjs --python <python> --output <dir> [--simcase tree|installed]   (starts its own Studio)
//   ... --dump: write each step's snapshots to out-dir/snapshots.json and assert nothing (for writing the page)
// The values the steps type or pick (a temperature, t_ox, an element size, cx, and the face numbers) are the
// script's own, and each is asserted against the page's instruction (EN and KO): a page that tells the reader a
// value the steps do not perform fails, even where no quote depends on it.
// It writes report.json to the output directory and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {spawn} from 'node:child_process';
import {createServer} from 'node:net';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {requireOrigin} from './served_origin.mjs';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const STATIC = join(ROOT, 'packages/simcase/src/simcase/studio/static');
const PAGE_EN = join(ROOT, 'docs/packages/simcase/studio_3d_tutorial.md');
const PAGE_KO = join(ROOT, 'docs/locales/ko/pages/packages/simcase/studio_3d_tutorial.md');
const argv = process.argv.slice(2), flag = name => { const i = argv.indexOf(name); return i >= 0 ? argv[i + 1] : null; };
const dump = argv.includes('--dump');
const positional = argv.filter((a, i) => !a.startsWith('--') && !['--python', '--output', '--simcase'].includes(argv[i - 1]));
const out = flag('--output') || positional[1] || 'model3d-tutorial-browser';
await mkdir(out, {recursive: true});
const M = await import(pathToFileURL(join(STATIC, 'workspace-model3d.mjs')).href);

// ---- the Studio server: the one given, or one started here with --python ----------------------------
let server = null, base = positional[0] || 'http://127.0.0.1:8765';
if (flag('--python')) {
  const port = await new Promise(r => { const s = createServer(); s.listen(0, '127.0.0.1', () => { const p = s.address().port; s.close(() => r(p)); }); });
  requireOrigin(flag('--python'), flag('--simcase') ?? 'tree', {isolated: false, cwd: out});
  server = spawn(flag('--python'), ['-m', 'simcase.studio', '--port', String(port), '--no-browser'], {stdio: ['ignore', 'pipe', 'pipe'], cwd: out});
  let stderr = ''; server.stderr.on('data', d => { stderr += d; });
  base = `http://127.0.0.1:${port}`;
  let up = false;
  for (let i = 0; i < 120 && !up && server.exitCode === null; i++) {
    try { up = (await fetch(base + '/workspace')).ok; } catch {}
    if (!up) await new Promise(r => setTimeout(r, 500));
  }
  if (!up) { console.log(`FAIL server: ${flag('--python')} -m simcase.studio did not serve ${base}/workspace\n${stderr.trim()}`); server.kill(); process.exit(1); }
}
const origin = new URL(base).origin;
const report = {base, dump, sections: {}, classB: [], failures: []};
const fail = (where, text, detail = {}) => { report.failures.push({where, text, ...detail}); console.log(`FAIL ${where}: ${text}`); };

// ---- the page's quotes: each numbered section's *italic* spans, EN and KO -------------------------------
// the page's text outside HTML comments, line by line: a scan that keeps whether it is inside a comment across
// lines. A comment still open at the end (an opener without its "-->") would hide every later line, so it is
// thrown, with the line it opened on, and fails the script.
function uncommented(markdown, name = 'the page') {
  const out = [];
  let inside = false, opened = 0;
  markdown.split('\n').forEach((line, i) => {
    let kept = '', at = 0;
    while (at < line.length) {
      if (inside) { const end = line.indexOf('-->', at); if (end < 0) { at = line.length; break; } inside = false; at = end + 3; }
      else { const start = line.indexOf('<!--', at); if (start < 0) { kept += line.slice(at); break; }
        kept += line.slice(at, start); inside = true; opened = i + 1; at = start + 4; }
    }
    out.push(kept);
  });
  if (inside) throw new Error(`${name}: the HTML comment opened on line ${opened} is not closed`);
  return out;
}
//: the quotes each section holds: a stray opener or a broken span that drops quotes fails, not passes
const QUOTE_COUNTS = {1: 13, 2: 19, 3: 11, 4: 10, 5: 6, 6: 19, 7: 7};
function quotes(markdown, name) {
  const sections = {};
  let current = null;
  for (const line of uncommented(markdown, name)) {
    const h = /^## (\d+)\. /.exec(line);
    if (h) { current = +h[1]; sections[current] = []; continue; }
    if (/^## /.test(line)) { current = null; continue; }
    if (current === null || current < 1 || current > 7) continue;
    // an italic span: *text* not part of **bold**; code spans removed first
    const plain = line.replace(/`[^`]*`/g, '').replace(/\*\*[^*]+\*\*/g, '');
    for (const m of plain.matchAll(/(?<![*\w])\*([^*\n]+?)\*(?![*\w])/g)) sections[current].push(m[1].trim());
  }
  return sections;
}
let EN = null, KO = null;
// ---- the inputs the steps type or pick: the script's own, each asserted against the page's instruction -----
// (a page that tells the reader another value than the one performed fails here, even where no quote depends
// on it); the face numbers are asserted against the server's face ids once the card is open
const SPEC = {temperature: '330', t_ox: '5 um', element_size: '2 um', cx: '0.8'};
const INSTRUCTIONS = [  // [what, English sentence, Korean sentence]: each found exactly once in its page
  ['face_via', /\*\*Faces\*\* list \(face (\d+)\)/, /\*\*Faces\*\* 목록\(face (\d+)\)/],
  ['face_top', /\(face (\d+), \*Face \d+ · z = /, /\(face (\d+), \*Face \d+ · z = /],
  ['temperature', /Type (\d+) in \*\*Temperature \(K\)\*\*/, /\*\*Temperature \(K\)\*\*에 (\d+)을/],
  ['t_ox', /set \*\*t_ox\*\* to (\d+(?:\.\d+)? um)/, /\*\*t_ox\*\*를 (\d+(?:\.\d+)? um)으로/],
  ['element_size', /set \*\*Element size\*\* to (\d+(?:\.\d+)? um)/, /\*\*Element size\*\*를 (\d+(?:\.\d+)? um)으로/],
  ['cx', /set \*\*cx\*\* to (\d+(?:\.\d+)?)/, /\*\*cx\*\*를 (\d+(?:\.\d+)?)로/],
];
const told = {};
if (!dump) {
  const pages = {EN: await readFile(PAGE_EN, 'utf8'), KO: await readFile(PAGE_KO, 'utf8')};
  try { EN = quotes(pages.EN, 'studio_3d_tutorial.md (EN)'); KO = quotes(pages.KO, 'studio_3d_tutorial.md (KO)'); }
  catch (e) { fail('page', e.message); EN = EN || {}; KO = KO || {}; }
  for (const [n, count] of Object.entries(QUOTE_COUNTS)) if ((EN[n] || []).length !== count)
    fail(`studio_3d_tutorial.md §${n}`, `the section holds ${(EN[n] || []).length} quotes; the script expects ${count}`);
  for (const n of Object.keys(EN)) if (JSON.stringify(EN[n]) !== JSON.stringify(KO[n] || []))
    fail(`studio_3d_tutorial.md §${n}`, 'the Korean page does not quote the same spans in the same order', {en: EN[n], ko: KO[n] || []});
  for (const [what, ...patterns] of INSTRUCTIONS) ['EN', 'KO'].forEach((lang, i) => {
    let text = ''; try { text = uncommented(pages[lang]).join('\n'); } catch { return; }      // failed above
    const found = [...text.matchAll(new RegExp(patterns[i].source, 'g'))].map(m => m[1]);
    if (found.length !== 1) { fail(`studio_3d_tutorial.md (${lang})`, `the instruction for ${what} is found ${found.length} times, not once`); return; }
    (told[what] ||= {})[lang] = found[0];
    if (what in SPEC && found[0] !== SPEC[what])
      fail(`studio_3d_tutorial.md (${lang})`, `the page tells the reader ${what} ${found[0]}; the steps perform ${SPEC[what]}`);
  });
}
// a page whose text fails these checks is not walked: the browser steps would only repeat the failure
if (!dump && report.failures.length) {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
  console.log(`page checks: failures ${report.failures.length}; the steps were not performed`);
  if (server) server.kill();
  process.exit(1);
}
const toldFace = (what, id) => ['EN', 'KO'].forEach(lang => { if (told[what] && told[what][lang] !== String(id))
  fail(`studio_3d_tutorial.md (${lang})`, `the page names face ${told[what][lang]} for ${what}; the server's face is ${id}`); });

// ---- the browser and the steps ----------------------------------------------------------------------
const browser = await chromium.launch();
const ctx = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
const errors = [];
const watch = page => { page.on('pageerror', e => errors.push(String(e))); page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) errors.push('foreign ' + r.url()); }); };
const page = await ctx.newPage(); watch(page);
await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker; });
// what the page shows: its text, the text inside closed Details, the values of inputs and the selected options
const shown = p => p.evaluate(() => [document.body.innerText,
  ...[...document.querySelectorAll('details:not([open])')].map(d => [...d.childNodes].filter(c => c.nodeName !== 'SUMMARY').map(c => c.textContent).join(' ')),
  ...[...document.querySelectorAll('input')].map(i => i.value), ...[...document.querySelectorAll('select')].map(s => s.selectedOptions[0]?.textContent || ''),
  ...[...document.querySelectorAll('[aria-label]')].map(e => e.getAttribute('aria-label'))].join('\n'));
const snaps = {}; let step = 0;
const snap = async (p = page) => { (snaps[step] ||= []).push(await shown(p)); };
const begin = n => { step = n; snaps[n] = []; };
const checked = (p = page) => p.waitForFunction(() => { const b = document.getElementById('mp-messages');
  return b && !b.hidden && b.dataset.m3State === 'checked'; }, null, {timeout: 60000}).then(() => p.waitForTimeout(250));
const record = id => page.evaluate(async id => (await fetch(`/api/model3d/runs/${id}/record?maps=kept`)).json(), id);
const ran = async n => {
  const id = page.waitForResponse(r => r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST').then(r => r.json()).then(j => j.run);
  await page.click('#m3-run');
  await page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`) && document.getElementById('m3-result-canvas'), n, {timeout: 300000});
  await page.waitForTimeout(1500);
  return id;
};
const sig6 = x => String(Number(Number(x).toPrecision(6)));
const live = {};
try {
  await page.goto(base + '/workspace');
  // 1. Open the layer-stack card and find a face
  begin(1);
  await page.waitForSelector('[data-model3d-card="layer-stack-3d"]'); await snap();
  await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(); await page.waitForSelector('#m3-faces li'); await snap();
  await page.click('#tree [data-m3-node="form"]'); await page.waitForTimeout(200); await snap();
  const display = await page.evaluate(async () => (await fetch('/api/model3d/display')).json());
  const z1 = display.faces.find(f => f.alone.includes('via.z1')).id;
  toldFace('face_via', z1);
  await page.click(`#m3-faces li[data-face="${z1}"]`); await page.waitForTimeout(200); await snap();
  // 2. Fix a temperature on a picked face and run
  begin(2);
  const top = display.faces.find(f => f.alone.includes('stack.top.top')).id;
  toldFace('face_top', top);
  await page.click(`#m3-faces li[data-face="${top}"]`); await page.selectOption('#m3-use', 'fixed'); await page.waitForTimeout(150); await snap();
  await page.fill('#m3-use-temp', SPEC.temperature); await page.click('#m3-use-go');
  await page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(`Fixed temperature ${t} K on `), SPEC.temperature, {timeout: 30000}); await checked(); await snap();
  await page.click('#tree [data-m3-node="study"]'); await page.waitForTimeout(200); await snap();
  live.run1 = await ran(1); await snap();
  await page.click('#tree [data-m3-node="run:1"]'); await page.waitForTimeout(400); await snap();
  live.record1 = await record(await live.run1);
  // 3. Change t_ox, run again and compare
  begin(3);
  await page.click('#tree [data-m3-node="parameters"]'); await page.fill('[data-m3-param="t_ox"]', SPEC.t_ox); await page.press('[data-m3-param="t_ox"]', 'Enter');
  await page.waitForTimeout(300); await checked(); await snap();
  live.run2 = await ran(2); await snap();
  live.record2 = await record(await live.run2);
  await page.click('[data-page="Compare"]'); await page.waitForSelector('#m3-compare-values'); await page.waitForTimeout(300); await snap();
  await page.click('[data-page="Model"]'); await page.waitForTimeout(300);
  // 4. Cut through the middle of a layer and export the cut
  begin(4);
  await page.click('#tree [data-m3-node="run:2"]'); await page.waitForTimeout(300);
  await page.click('[data-m3-pane="result"]').catch(() => {}); await page.waitForTimeout(300); await snap();
  const oxide = await page.evaluate(() => [...document.querySelectorAll('#m3-section-layer option')].find(o => o.textContent.startsWith('oxide (stack)'))?.value);
  await page.selectOption('#m3-section-layer', oxide); await page.waitForSelector('#m3-cut-span', {timeout: 60000}); await page.waitForTimeout(500); await snap();
  live.cut = await page.evaluate(async ([id, at]) => (await fetch(`/api/model3d/runs/${id}/cut`, {method: 'POST', headers: {'Content-Type': 'application/json'},
    body: JSON.stringify({axis: 'z', at: Number(at)})})).json(), [await live.run2, oxide]);
  const download = page.waitForEvent('download', {timeout: 30000});
  await page.click('#m3-section-csv'); const file = await download;
  const csv = (await readFile(await file.path(), 'utf8')).split('\n');
  live.csvHead = [csv[0], csv.find(l => !l.startsWith('#'))];
  await page.waitForTimeout(300); await snap(); (snaps[4]).push(...live.csvHead);
  // 5. When the mesh is too fine
  begin(5);
  await page.click('#tree [data-m3-node="mesh"]'); await page.fill('[data-m3-field="mesh.element_size"]', SPEC.element_size); await page.press('[data-m3-field="mesh.element_size"]', 'Enter');
  await page.waitForSelector('[data-m3-mesh-refusal]', {timeout: 60000}); await checked(); await snap();
  await page.click('#undo-edit'); await checked(); await snap();
  // 6. Move the cylinder across a side (copper via card)
  begin(6);
  await page.click('[data-page="Applications"]'); await page.waitForSelector('[data-model3d-card="via-slab-3d"]'); await page.click('[data-model3d-card="via-slab-3d"]');
  await page.waitForSelector('#m3-replace-dialog[open]', {timeout: 30000}); await snap();
  const opened = ctx.waitForEvent('page', {timeout: 30000});
  await page.click('#m3-replace-dialog [data-m3-act="tab"], #m3-replace-dialog button:has-text("Open in a new tab")');
  const tab = await opened; watch(tab); await tab.waitForLoadState();
  await tab.waitForSelector('#m3-faces li', {timeout: 60000}); await checked(tab); await snap(tab);
  await tab.click('#tree [data-m3-node="feature:0"]'); await tab.fill('[data-m3-field="features[0].cx"]', SPEC.cx); await tab.press('[data-m3-field="features[0].cx"]', 'Enter');
  await tab.waitForSelector('[data-m3-refusal]', {timeout: 60000}); await checked(tab);
  await tab.waitForSelector('[data-m3-advice-use]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(500);
  await tab.evaluate(() => document.querySelectorAll('[data-m3-refusal] > details').forEach(d => { d.open = true; })); await snap(tab);
  await tab.click('[data-m3-advice-use="cx:0.6"]'); await checked(tab); await snap(tab);
  await tab.close();
  // 7. Save the project, and what the file holds
  begin(7);
  await page.bringToFront();
  const saved = page.waitForEvent('download', {timeout: 30000});
  await page.click('#file-menu-button'); await page.click('#menu-save');
  if (await page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => true, () => false)) { await snap(); await page.click('#save-name-download'); }
  const project = await saved; live.project = JSON.parse(await readFile(await project.path(), 'utf8')); live.projectName = project.suggestedFilename();
  await page.waitForTimeout(500); await snap();
  // the file's own keys and values, as JSON writes them
  const m = live.project.models?.find(x => x.kind === 'model3d'), pair = (k, v) => `${JSON.stringify(k)}: ${JSON.stringify(v)}`;
  live.projectKeys = {top: Object.keys(live.project), model: m ? Object.keys(m) : [], session: m?.session ? Object.keys(m.session) : []};
  (snaps[7]).push(pair('format', live.project.format), pair('version', live.project.version), pair('kind', m?.kind), pair('application', m?.session?.application),
    `${m?.session?.runs?.length} runs`, live.projectName);
} catch (e) { fail(`step ${step}`, `the step did not complete: ${e.message.split('\n')[0]}`); }

// ---- the checks -------------------------------------------------------------------------------------
if (dump) {
  await writeFile(join(out, 'snapshots.json'), JSON.stringify({snaps, live: {...live, project: live.projectKeys, record1: live.record1?.values, record2: live.record2?.values}}, null, 1));
} else {
  let asserted = 0;
  for (const [n, list] of Object.entries(EN)) {
    const text = (snaps[n] || []).join('\n'), found = list.map(q => ({q, ok: text.includes(q)}));
    for (const {q, ok} of found) { asserted++; if (!ok) {
      const head = q.split(/\d/)[0].trim(), near = head.length >= 6 ? text.split('\n').find(l => l.includes(head)) : null;
      fail(`studio_3d_tutorial.md §${n}`, `'${q}' not shown`, {near: near || null}); } }
    report.sections[n] = {quotes: list.length, shown: found.filter(f => f.ok).length};
  }
  // class B: the page's mesher-dependent numbers against the server's replies, at the page's digits
  const all = Object.values(EN).flat();
  const compare = (what, quote, pageValue, serverValue) => {
    const ok = pageValue === serverValue; report.classB.push({what, quote, page: pageValue, server: serverValue, ok});
    if (!ok) fail('class B', `${what}: the page says ${pageValue}, the server ${serverValue}`, {quote}); };
  const tmax = (n, rec) => { const q = all.find(s => s.startsWith(`Run ${n} complete: maximum `));
    if (q && rec) compare(`Run ${n} Tmax`, q, /maximum ([\d.]+) K/.exec(q)?.[1], sig6(rec.values.temperature_max.value)); };
  tmax(1, live.record1); tmax(2, live.record2);
  const n = x => Number(x).toLocaleString('en-US');
  for (const [i, rec] of [[1, live.record1], [2, live.record2]]) {
    const q = all.find(s => /^Mesh: [\d,]+ nodes, [\d,]+ tetrahedra/.test(s) && EN[i === 1 ? 2 : 3]?.includes(s));
    if (q && rec) { const [, nodes, tets] = /^Mesh: ([\d,]+) nodes, ([\d,]+) tetrahedra/.exec(q);
      compare(`Run ${i} nodes`, q, nodes, n(rec.values.mesh.nodes)); compare(`Run ${i} tetrahedra`, q, tets, n(rec.values.mesh.tetrahedra)); }
  }
  const other = all.find(s => /^Run 1 has a different mesh: /.test(s));
  if (other && live.record1 && live.record2) { const [, a, b] = /mesh: ([\d,]+) tetrahedra \(this run ([\d,]+)\)/.exec(other) || [];
    compare('Run 1 tetrahedra (Run 2 page)', other, a, n(live.record1.values.mesh.tetrahedra)); compare('Run 2 tetrahedra (Run 2 page)', other, b, n(live.record2.values.mesh.tetrahedra)); }
  const cutQ = all.find(s => s.startsWith("Colours use this cut's range, "));
  if (cutQ && live.cut) compare('cut range', cutQ, /range, ([\d.]+–[\d.]+) K/.exec(cutQ)?.[1], `${sig6(live.cut.temperature_min.value)}–${sig6(live.cut.temperature_max.value)}`);
  // each plain watt value in §2 is Run 1's heat rate through the name quoted just before it
  const s2 = EN[2] || [], rates = live.record1?.values?.heat_rate_by_selection || {};
  s2.forEach((q, i) => { if (!/^-?\d[\d.]* W$/.test(q)) return; const name = s2[i - 1];
    if (!rates[name]) { fail('studio_3d_tutorial.md §2', `'${q}' follows '${name}', which has no heat rate in Run 1's record`, {names: Object.keys(rates)}); return; }
    compare(`Run 1 heat rate through ${name}`, q, q.replace(' W', ''), sig6(rates[name].value)); });
  const b = report.classB;
  report.summary = `sections ${Object.keys(EN).length}, quotes asserted ${asserted}, class B values compared ${b.length}, failures ${report.failures.length}`;
  console.log(report.summary);
}
if (errors.length) fail('page', 'page errors or foreign requests', {errors});
await browser.close();
if (server) server.kill();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(report.failures.length ? 1 : 0);
