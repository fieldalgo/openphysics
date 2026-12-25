// Real-browser check that a page keeps what a document says: every settings form of every kind of document is applied
// unchanged, and every number is changed once in the unit it is shown in.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository
// root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   python tools/studio_browser/apply_documents.py --write docs-dir
//   node tools/studio_browser/apply_browser.mjs http://127.0.0.1:8769 docs-dir report.jsonl [part parts]
//   python tools/studio_browser/apply_documents.py --judge docs-dir report.jsonl
// The report has one line per press: the document the page then sends to its check (null when it sends none), what the
// page newly refused, and page errors. The judge (apply_documents.py) says what did not hold and exits non-zero.
// With `part parts` it takes every parts-th document, to run several at once. Forms that add something are not pressed.
import {createRequire} from 'node:module';
import {appendFile, readFile, readdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const [, , base = 'http://127.0.0.1:8769', folder, out, part = '0', parts = '1'] = process.argv;
if (!folder || !out) throw new Error('usage: apply_browser.mjs <url> <documents> <report> [part parts]');
const PAGES = {'data-m3-node': '3D model', 'data-p2d-select': '2D physics', 'data-shell-select': 'plates and shells',
  'data-mag-select': '2D magnetics', 'data-trace-select': 'particles and rays', 'data-frame-select': '3D frames', 'data-mp-node': 'multiphysics'};
const NUMBER = /^\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?/i;
// what adds, removes, turns or asks, and what opens another document
const LEAVE = /^(add|turn|remove|validate|probe|keep|go)\b/i, OTHER = /data-(p2d|mag|shell)-(type|example|file|session)|data-m3-probe|data-m3-turn/;
// a changed length of the geometry asks the server for another mesh estimate, and is a bare number in the model's unit
const GEOMETRY = /data-m3-field=(domain|features)|"geometry"/;
await writeFile(out, '');
const browser = await chromium.launch();
let page = null, posts = [], errors = [], opened = 0;

async function start() {
  await page?.close();
  page = await browser.newPage({viewport: {width: 1440, height: 1000}});
  page.on('pageerror', e => errors.push(String(e)));
  page.on('dialog', d => d.accept());                      // the pages of their own ask before another document replaces edits
  page.on('request', r => {
    if (r.method() !== 'POST') return;
    try { const body = JSON.parse(r.postData()), doc = body.doc ?? body.document; if (doc?.physics) posts.push(doc); } catch { /* not a document */ }
  });
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="physics2d"]');
}
async function open(doc) {
  const name = `document-${++opened}.json`; posts = []; errors = [];
  await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
  await page.waitForFunction(n => {
    for (const id of ['leave-go', 'confirm-load']) { const b = document.getElementById(id); if (b?.offsetParent) { b.click(); return false; } }
    const said = document.querySelector('#file-status').textContent; return said.includes(n) || /failed: /.test(said);
  }, name, {timeout: 20000});
  await page.waitForTimeout(200);
  const said = await page.textContent('#file-status'); if (/failed: /.test(said)) throw new Error(said.trim().slice(0, 300));
}
const attributes = `x => x.getAttributeNames().filter(n => n.startsWith('data-')).map(n => n + '=' + x.getAttribute(n)).join(' ')`;
/** The controls of the settings: forms, Apply buttons of their own, and fields that a change commits. */
const controls = () => page.evaluate(attrs => {
  const of = eval(attrs), host = document.querySelector('#inspector'), own = x => x.getAttributeNames().some(n => n.startsWith('data-') && n !== 'data-sc-concentration');   // that one shows the other unit as it is typed; its form applies it
  const button = f => f.querySelector('button[type=submit],button:not([type])')?.textContent.trim() ?? '';
  const forms = [...host.querySelectorAll('form')].map((f, i) => ({kind: 'form', i, control: of(f), label: button(f)})).filter(f => f.label);
  const buttons = [...host.querySelectorAll('button')].map((b, i) => ({kind: 'button', i, control: of(b), label: b.textContent.trim(), alone: !b.form && !b.disabled})).filter(b => b.alone && /^apply\b/i.test(b.label));
  const fields = [...host.querySelectorAll('input')].map((x, i) => {
    if (x.disabled || x.readOnly || ['file', 'checkbox', 'radio'].includes(x.type)) return null;
    const ply = x.closest('[data-shell-ply]');
    return {kind: 'field', i, control: [x.form ? of(x.form) : ply ? of(ply) : '', of(x), x.name].filter(Boolean).join(' '), label: x.form && !own(x) ? button(x.form) : '', value: x.value,
      commit: ply && !x.form ? 'ply' : x.form && !own(x) ? 'form' : 'change'};
  }).filter(Boolean);
  return {pressed: [...forms, ...buttons], fields};
}, attributes);
const refusals = () => page.evaluate(() => [...document.querySelectorAll('#inspector [role=alert],#inspector [role=status],#inspector .m3-refused,#inspector .m3-si,#mp-messages li,#mp-messages p')].map(e => e.textContent.trim()).filter(Boolean));
/** Does it, waits for the page's check, and gives what the page sent and newly said. */
async function act(tree, act, argument) {
  const before = new Set(await refusals()); posts = []; errors = [];
  if (!await page.evaluate(act, argument)) return null;
  await page.waitForTimeout(60);
  if (tree === 'data-mp-node') for (let k = 0; k < 10 && !posts.length; k++) await page.waitForTimeout(50);      // it waits 0.25 s for more edits
  return {doc: posts.at(-1) ?? null, refused: (await refusals()).filter(t => !before.has(t)).join(' | ').slice(0, 300), errors: errors.slice()};
}
const select = (tree, row) => page.evaluate(([a, r]) => { const e = [...document.querySelectorAll(`#tree [${a}]`)].find(x => x.getAttribute(a) === r); e?.click(); return !!e; }, [tree, row]);
const press = ([kind, i]) => {
  const x = document.querySelector('#inspector').querySelectorAll(kind)[i]; if (!x) return false;
  if (kind === 'form') x.requestSubmit(); else x.click(); return true;
};
const change = ([i, value, commit, was]) => {
  const x = document.querySelector('#inspector').querySelectorAll('input')[i]; if (!x || x.value !== was) return false;
  x.value = value; x.dispatchEvent(new Event('input', {bubbles: true}));
  if (commit === 'ply') x.closest('[data-shell-ply]').querySelector('[data-shell-ply-apply]').click();
  else if (commit === 'form') x.form.requestSubmit(); else x.dispatchEvent(new Event('change', {bubbles: true}));
  return true;
};

const files = (await readdir(folder)).filter(f => f.endsWith('.json')).sort().filter((_, i) => i % Number(parts) === Number(part));
let presses = 0;
for (const file of files) {
  const {doc} = JSON.parse(await readFile(join(folder, file), 'utf8')), lines = [];
  const say = line => { lines.push(JSON.stringify({file, ...line})); presses++; };
  try {
    if (!page || opened > 40) { await start(); opened = 0; }
    await open(doc);
    const tree = await page.evaluate(names => names.find(a => document.querySelector(`#tree [${a}]`)), Object.keys(PAGES));
    if (!tree) throw new Error('no page shows the document');
    const held = posts.at(-1) ?? doc, same = d => d === null || JSON.stringify(d) === JSON.stringify(held);
    say({what: 'opened', page: PAGES[tree], held});
    for (const row of new Set(await page.$$eval(`#tree [${tree}]`, (rows, a) => rows.map(r => r.getAttribute(a)), tree))) {
      if (/^run:|^results/.test(row) || !await select(tree, row)) continue;
      await page.waitForTimeout(50);
      const {pressed, fields} = await controls(), again = async () => { await open(doc); await select(tree, row); await page.waitForTimeout(50); };
      for (const c of pressed) {
        if (LEAVE.test(c.label) || OTHER.test(c.control)) continue;
        const got = await act(tree, press, [c.kind, c.i]); if (!got) continue;
        say({what: 'applied', page: PAGES[tree], row, control: c.control, ...got});
        if (!same(got.doc)) await again(); else if (got.refused) await select(tree, row);
      }
      for (const c of fields) {
        if (LEAVE.test(c.label) || OTHER.test(c.control) || GEOMETRY.test(c.control) || !NUMBER.test(c.value)) continue;
        const old = parseFloat(c.value), whole = /^\s*\d+\s*$/.test(c.value);
        const value = c.value.replace(NUMBER, String(whole ? old + 1 : old === 0 ? 0.5 : Number((old * 1.25).toPrecision(12))));
        const got = await act(tree, change, [c.i, value, c.commit, c.value]); if (!got) continue;
        say({what: 'changed', page: PAGES[tree], row, control: c.control, shown: [c.value, value], ...got});
        await again();
      }
    }
  } catch (e) { say({what: 'failed', error: String(e).slice(0, 300)}); await start(); }
  await appendFile(out, lines.join('\n') + '\n');
}
await browser.close();
console.log(`${files.length} documents, ${presses} presses, written to ${out}`);
