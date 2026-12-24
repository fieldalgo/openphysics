// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

// The classic editor at "/" opens every shipped example: it edits the optical and 2D heat documents, and offers the
// workspace for every other one. The page's own script runs with a stand-in for the browser; nothing is solved.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const { test } = require('node:test');
const STATIC = path.join(__dirname, '../../packages/simcase/src/simcase/studio/static');
const EXAMPLES = path.join(__dirname, '../../examples/simcase');
const html = fs.readFileSync(path.join(STATIC, 'index.html'), 'utf8'), start = html.indexOf('<script>') + '<script>'.length;
const script = html.slice(start, html.indexOf('</script>', start));

function page() {
  const elements = new Map(), kept = new Map(), asked = [];
  const canvas = new Proxy({}, { get: (target, key) => target[key] || (() => {}), set: (target, key, value) => { target[key] = value; return true; } });
  const make = () => ({ innerHTML: '', textContent: '', value: '', hidden: false, disabled: false, width: 640, height: 400, dataset: {}, children: [],
    append(...nodes) { this.children.push(...nodes); }, appendChild(node) { this.children.push(node); }, querySelector: () => make(), querySelectorAll: () => [],
    getContext: () => canvas, getBoundingClientRect: () => ({ width: 640, height: 400 }) });
  const element = id => { if (!elements.has(id)) elements.set(id, make()); return elements.get(id); };
  const location = { href: '/' };
  const ctx = vm.createContext({ document: { getElementById: element, querySelectorAll: () => [], createElement: make }, location,
    sessionStorage: { setItem: (key, value) => kept.set(key, value) }, window: { addEventListener() {}, devicePixelRatio: 1 }, setTimeout: callback => callback(),
    fetch: async url => { asked.push(url); return { ok: true, json: async () => ({ ok: true, doc: ctx.sent, summary: 'checked', examples: [], materials: [] }) }; } });
  vm.runInContext(script + `;
    globalThis.logged = []; log = text => logged.push(String(text)); drawMesh = drawField = drawSweep = renderProps = () => {};
    globalThis.state = () => ({ doc, away: openedElsewhere() });`, ctx);
  return { element, kept, location, asked, ctx, state: () => ctx.state(), logged: ctx.logged,
    async open(name, text) { ctx.sent = JSON.parse(text); asked.length = 0; ctx.logged.length = 0; await element('fileInput').onchange({ target: { files: [{ name, text: async () => text }] } }); } };
}

test('every shipped example is edited here or offered to the workspace, and none is an error', async () => {
  const p = page(), here = [], away = [];
  await new Promise(resolve => setImmediate(resolve));
  for (const name of fs.readdirSync(EXAMPLES).filter(n => n.endsWith('.json')).sort()) {
    const text = fs.readFileSync(path.join(EXAMPLES, name), 'utf8');
    await p.open(name, text);
    assert(!p.logged.some(line => /could not open|undefined|failed/.test(line)), `${name}: ${p.logged.join(' | ')}`);
    assert.equal(p.state().doc.name, JSON.parse(text).name, `${name}: the opened document takes the place of the one before`);
    const types = Object.values(JSON.parse(text).physics ?? {}).map(entry => entry.type);
    if (!p.state().away) { here.push(name); assert(['em.modes2d', 'em.cavity3d', 'thermal.steady2d', 'thermal.transient2d'].includes(types[0]) && types.length === 1, name); continue; }
    away.push(name);
    assert.equal(p.asked.length, 0, `${name}: nothing is asked of the server`);
    assert.equal(p.element('runBtn').disabled && p.element('meshBtn').disabled, true, name);
    for (const type of types) assert(p.element('props').innerHTML.includes(type), `${name}: ${type} is named`);
    p.element('openInWorkspace').onclick();
    assert.equal(p.location.href, '/workspace'); p.location.href = '/';
    assert.deepEqual(JSON.parse(p.kept.get('openphysics.studio.handed-file.v1')), { name, text }, `${name}: the file's own text is handed over`);
  }
  assert(here.length >= 20 && away.length >= 130, `${here.length} here, ${away.length} in the workspace`);
});

test('a JSON file that holds no model is refused by name and leaves the open model alone', async () => {
  const p = page(); await new Promise(resolve => setImmediate(resolve));
  await p.open('slab.json', fs.readFileSync(path.join(EXAMPLES, 'slab_te_check.json'), 'utf8'));
  const before = JSON.stringify(p.state().doc);
  await p.open('other.json', '{"a": 1}');
  assert.match(p.logged.join(' '), /holds no OpenPhysics model/); assert.equal(JSON.stringify(p.state().doc), before);
});

test('storage that refuses the file keeps the page and says how to open it', async () => {
  const p = page(); await new Promise(resolve => setImmediate(resolve));
  await p.open('flow.json', fs.readFileSync(path.join(EXAMPLES, 'flow_channel_post.json'), 'utf8'));
  p.ctx.sessionStorage.setItem = () => { throw new Error('full'); };
  p.element('openInWorkspace').onclick();
  assert.equal(p.location.href, '/'); assert.match(p.logged.join(' '), /could not hand the file over \(full\)/);
});

test('the workspace takes the handed file once, under the same key', async () => {
  const { HANDOFF_KEY, takeHandedFile } = await import(path.join(STATIC, 'workspace-handed-file.mjs'));
  const kept = new Map([[HANDOFF_KEY, JSON.stringify({ name: 'a.json', text: '{"openphysics": "0.3"}' })]]);
  const storage = { getItem: key => kept.get(key) ?? null, removeItem: key => kept.delete(key) };
  assert(script.includes(`'${HANDOFF_KEY}'`));
  const file = takeHandedFile(storage);
  assert.equal(file.name, 'a.json'); assert.equal(await file.text(), '{"openphysics": "0.3"}'); assert.equal(takeHandedFile(storage), null);
  kept.set(HANDOFF_KEY, 'not JSON'); assert.equal(takeHandedFile(storage), null); assert.equal(kept.size, 0);
});
