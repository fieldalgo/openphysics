// Real-browser check that the optical, heat plate and Joule workspace keeps what a model file says: every field of every
// panel is entered again as it stands, and every number is changed once.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository root,
// with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   node tools/studio_browser/workspace_inputs_browser.mjs http://127.0.0.1:8769
//  same     a field entered again as it stands leaves the inputs as they are, with all their digits;
//  changed  a changed number changes that input alone (a rectangle's width also moves its left edge, to keep
//           the centre), or is refused with its reason beside the field;
//  search   the index searched near is saved with its model, is not there for the next one opened, and is part of Undo.
// Each list of conditions is left as it is: choosing the condition already chosen is nothing a browser reports.
// It exits non-zero if a check fails. It takes about a minute.
import {readFile} from 'node:fs/promises';
import {createRequire} from 'node:module';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8769', RECORD = 'openphysics.studio.recovery.v2', FIELDS = '#inspector input, #inspector textarea';
const {validateProject} = await import(new URL('../../packages/simcase/src/simcase/studio/static/workspace-project.mjs', import.meta.url));
const browser = await chromium.launch(), page = await browser.newPage({viewport: {width: 1440, height: 1000}});
let errors = [], failed = 0, opened = 0;
page.on('pageerror', e => errors.push(String(e)));
const record = (name, ok, detail) => { if (!ok) failed++; if (!ok || !/^(same|changed)/.test(name)) console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail).slice(0, 500)}`); };
const inputs = () => page.evaluate(k => { const r = localStorage.getItem(k); return r ? JSON.parse(r).input : null; }, RECORD);
const said = () => page.textContent('#file-status');
const leaves = (node, at = []) => node && typeof node === 'object' ? Object.entries(node).flatMap(([k, v]) => leaves(v, [...at, k])) : [[at.join('.'), node]];
const differences = (a, b) => { const x = new Map(leaves(a)), y = new Map(leaves(b)); return [...new Set([...x.keys(), ...y.keys()])].filter(k => x.get(k) !== y.get(k)); };
const node = async (name, shape = 0) => { await page.evaluate(([n, i]) => { document.querySelector(`#tree [data-node="${n}"]`)?.click(); if (n === 'Geometry') document.querySelector(`#inspector [data-shape="${i}"]`)?.click(); }, [name, shape]); await page.waitForTimeout(60); };
async function open(doc) {
  const name = `inputs-${++opened}.json`;
  await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
  await page.waitForFunction(n => {
    for (const id of ['leave-go', 'confirm-load']) { const b = document.getElementById(id); if (b?.offsetParent) { b.click(); return false; } }
    return document.querySelector('#file-status').textContent.includes(n);
  }, name, {timeout: 20000});
  if (/failed/.test(await said())) throw new Error(await said());
}
async function card(name) {
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template]'); await page.evaluate(() => localStorage.clear()); await page.reload();
  await page.waitForSelector(`[data-template="${name}"]`); await page.click(`[data-template="${name}"]`); await page.waitForFunction(k => localStorage.getItem(k), RECORD);
  return inputs();
}
/** The inputs with every number it can hold given more digits than a page shows. */
function long(doc) {
  let out = doc;
  for (const [path, value] of leaves(doc)) {
    if (typeof value !== 'number' || value === 0 || path === 'version') continue;
    const trial = structuredClone(out), keys = path.split('.'); let at = trial;
    for (const k of keys.slice(0, -1)) at = at[k];
    at[keys.at(-1)] = value * 1.0012345678901;
    try { out = validateProject(trial); } catch { /* that input stays a round or a whole number */ }
  }
  return out;
}
async function walk(name, doc, shape = 0) {
  let same = 0, changed = 0; await open(doc);
  for (const place of await page.$$eval('#tree [data-node]', rows => rows.map(r => r.dataset.node))) {
    await node(place, shape);
    const fields = await page.$$eval(FIELDS, all => all.map((e, i) => ({i, id: e.id || e.getAttribute('aria-label') || e.closest('label')?.textContent.trim(), type: e.type, value: e.value, off: e.disabled || e.readOnly})));
    for (const f of fields.filter(f => !f.off && f.id !== 'snap-step' && !['file', 'checkbox', 'radio'].includes(f.type))) for (const mode of ['same', 'changed']) {
      if (mode === 'changed' && f.type !== 'number') continue;
      const value = mode === 'same' ? f.value : /^-?\d+$/.test(f.value) ? String(Number(f.value) + 2) : String(Number((f.value * 1.01).toPrecision(12)));
      await page.evaluate(k => localStorage.removeItem(k), RECORD); errors = [];
      if (!await page.evaluate(([s, i, v, was]) => { const e = document.querySelectorAll(s)[i]; if (e?.value !== was) return false;
        e.focus(); e.value = v; e.dispatchEvent(new Event('input', {bubbles: true})); e.dispatchEvent(new Event('change', {bubbles: true})); e.blur(); return true; }, [FIELDS, f.i, value, f.value])) {
        record(`${mode} ${name} ${place} ${f.id}`, false, 'the field is gone'); continue;
      }
      await page.waitForTimeout(90);
      const now = await inputs(), moved = now ? differences(doc, now).filter(k => k !== 'version') : [];
      const refused = await page.evaluate(() => !!document.querySelector('#inspector [aria-invalid="true"]'));
      // typing an index is choosing Nearest to n_eff, even the index that stands there
      const chosen = f.id === 'closed-target-number' && doc.model.searchTarget === undefined && moved.join() === 'model.searchTarget';
      const wanted = f.id === 'shape-w' ? moved.length === 2 && moved.some(k => k.endsWith('.w')) && moved.some(k => k.endsWith('.x')) : moved.length === 1 || !moved.length && refused;
      if (mode === 'same') same++; else changed++;
      record(`${mode} ${name} ${place} ${f.id}`, !errors.length && (mode === 'same' ? chosen || !moved.length && !refused : wanted), {from: f.value, to: value, moved, errors, said: (await said()).slice(0, 160)});
      if (now || refused) { await open(doc); await node(place, shape); }
    }
  }
  record(`fields of ${name}`, same > 0 && changed > 0, {same, changed});
}

for (const name of ['heat', 'joule']) { const doc = await card(name); await walk(name, doc); await walk(`${name}, long numbers`, long(doc)); }
const optical = await card('optical'), more = structuredClone(optical);
more.model.shapes.push({name: 'Rod', type: 'circle', material: 'Silica', cx: 600.5, cy: -300.25, r: 120},
  {name: 'Wedge', type: 'polygon', material: 'Silicon nitride', points: [[-900.123456789, 300.5], [-600.25, 300.123456], [-700.987654321, 520.75]]},
  {name: 'Strip', type: 'rect', material: 'Silicon nitride', x: -1000.123456789, y: -800.5, w: 777.77777777, h: 111.123456789});
const shapes = long(validateProject(more));
for (let i = 0; i < shapes.model.shapes.length; i++) await walk(`optical, shape ${i + 1}`, shapes, i);
await walk('optical, open boundary', validateProject({...structuredClone(shapes), version: 9, model: {...shapes.model, modeCount: 3, groupIndex: true, openBoundary: {edges: {left: 'open', right: 'closed', bottom: 'open', top: 'open'}, target: 2.345}}}));

await walk('optical, search near an index', validateProject({...structuredClone(shapes), version: 10, model: {...shapes.model, searchTarget: 2.345}}));

await open(optical); await node('Optical modes'); await page.fill('#closed-target-number', '2.6'); await page.press('#closed-target-number', 'Enter'); await page.waitForTimeout(200);
const panel = async () => { await node('Optical modes'); return [await page.isChecked('#closed-search-nearest'), await page.inputValue('#closed-target-number')].join(' '); };
const near = await panel(), saved = await inputs();
await page.click('#undo-edit'); const undone = await panel(); await page.click('#redo-edit'); const redone = await panel();
record('Undo and Redo cover the index searched near', near === 'true 2.600' && undone.startsWith('false') && redone === near, {near, undone, redone});
await open(shapes); const other = await panel();
record('the index searched near ends with its model', other === 'false 2.460', {other});
const waiting = page.waitForEvent('download', {timeout: 5000}).catch(() => null);
await open(saved); const back = await panel(); await page.evaluate(() => document.getElementById('save-project').click());
const file = await waiting, text = file && await readFile(await file.path(), 'utf8');
record('and comes back with its file', saved?.version === 10 && saved.model.searchTarget === 2.6 && back === near && JSON.stringify(JSON.parse(text)) === JSON.stringify(saved), {version: saved?.version, back});
await browser.close();
console.log(failed ? `${failed} failed` : 'all checks passed');
process.exit(failed ? 1 : 0);
