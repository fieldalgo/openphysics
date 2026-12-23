// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The frames page's view (workspace-frame-view.mjs) driven with a fake context whose server answers arrive in an
// order the test chooses, for test_studio_frame_view_order.py. three.js is replaced by an empty module: these
// scenarios draw nothing (the fake context's render does nothing). Argument: the static folder as a file URL ending
// in /. Writes one JSON answer per scenario on stdout.
import {register} from 'node:module';
import {readFileSync} from 'node:fs';

register('data:text/javascript,' + encodeURIComponent(
  "export async function resolve(s,c,n){if(s.startsWith('/vendor/three'))return {url:'data:text/javascript,export%20default%20{}',shortCircuit:true};return n(s,c);}"));
const [root] = process.argv.slice(2);
const {createFrameView} = await import(new URL('workspace-frame-view.mjs', root).href);

/** a fake context: each request waits until the test answers it */
function fakeContext() {
  const pending = [];
  const ask = (method, path, body) => new Promise((ok, fail) => pending.push({method, path, body, ok, fail}));
  return {pending, ctx: {$: () => null, ui: {}, render() {}, notice() {}, get: p => ask('GET', p), request: (p, b) => ask('POST', p, b)}};
}
const settle = () => new Promise(r => setTimeout(r, 0));
async function answer(pending, match, value, optional = false) {
  for (let k = 0; k < 50; k++) {
    await settle();
    const i = pending.findIndex(match);
    if (i >= 0) { const [p] = pending.splice(i, 1); p.ok(typeof value === 'function' ? value(p) : value); await settle(); return p; }
  }
  if (!optional) throw new Error('no request matched');
}
const form = {fields: []};
const isCheck = parts => p => p.path === '/api/frame/check' && p.body.doc.geometry.frame.subdivision_count === parts;
const checked = (parts, runnable) => ({ok: true, kind: 'mechanics.frame3d', members: 3, galerkin_members: 3 * parts, run_bound: 21000,
  runnable, run_refusal: runnable ? null : {detail: `${3 * parts} galerkin members: Studio runs at most 21000`, path: 'geometry.frame.subdivision_count'}});
const request = JSON.parse(readFileSync(0, 'utf8'));
const out = {};

// A2: the check of an older document answers after the check of the newer one
{
  const {pending, ctx} = fakeContext(), view = createFrameView(ctx);
  const doc = n => { const d = JSON.parse(JSON.stringify(request.doc)); d.geometry.frame.subdivision_count = n; return d; };
  view.open(doc(24000));
  await answer(pending, p => p.path.startsWith('/api/form/'), form);
  view.open(doc(4));                                   // the form is already read: no second form request
  await answer(pending, isCheck(4), checked(4, true));
  await answer(pending, isCheck(24000), checked(24000, false));
  out.late_check = {shown_parts: view.document().geometry.frame.subdivision_count, checked_members: view.checked()?.galerkin_members ?? null,
    refusal: view.refusal()};
}
// A3: document A's run ends while document B is open
for (const ending of ['done', 'refused', 'stopped']) {
  const {pending, ctx} = fakeContext(), view = createFrameView(ctx);
  const a = JSON.parse(JSON.stringify(request.doc)), b = JSON.parse(JSON.stringify(request.doc));
  a.name = 'document_a'; b.name = 'document_b'; a.geometry.frame.subdivision_count = 2; b.geometry.frame.subdivision_count = 3;
  view.open(a, {asTitle: 'A'});
  await answer(pending, p => p.path.startsWith('/api/form/'), form);
  await answer(pending, isCheck(2), checked(2, true));
  const running = view.run();
  await answer(pending, p => p.path === '/api/frame/run', {run: 'frame-a'});
  view.open(b, {asTitle: 'B'});
  await answer(pending, isCheck(3), checked(3, true));
  if (ending === 'done') {
    await answer(pending, p => p.path === '/api/frame/runs/frame-a', {status: 'done', seconds: 0.5});
    // a page that keeps the run with its own document need not ask for the record at all
    await answer(pending, p => p.path === '/api/frame/runs/frame-a/record', {result: 'studio-frame-run-v1', kind: 'mechanics.frame3d', model: {galerkin_members: 6}, document: a}, true);
  } else if (ending === 'stopped') {
    // a load path that stopped keeps its states: the page asks for its record, which belongs to A alone
    const err = {detail: 'physics.frame.path.load_factors: the path stopped', path: 'physics.frame.path.load_factors', code: 'E-PATH-STOPPED'};
    await answer(pending, p => p.path === '/api/frame/runs/frame-a', {status: 'stopped', seconds: 0.5, error: err});
    await answer(pending, p => p.path === '/api/frame/runs/frame-a/record', {...request.path, document: a, status: 'stopped', error: err}, true);
  } else {
    await answer(pending, p => p.path === '/api/frame/runs/frame-a', {status: 'failed', error: {detail: 'A is a mechanism', path: 'physics.frame.held', code: 'E-CONTRACT'}});
  }
  await running;
  out[`run_${ending}`] = {document: view.document().name, records: view.records().length, refusal: view.refusal()};
}
// P9: a state chosen on a load path whose redraw is still pending when another document opens: the redraw is dropped
{
  const {pending, ctx} = fakeContext(), view = createFrameView(ctx);
  const rec = request.path, other = JSON.parse(JSON.stringify(request.path));
  other.run = 'frame-other';
  view.open(rec.document, {asTitle: 'A', runs: [rec]});
  view.chooseState(2);
  await settle(); await settle();
  out.state_drawn = view.shownState();                     // the control: the redraw happens when nothing intervenes
  view.chooseState(1);
  view.open(other.document, {asTitle: 'B', runs: [other]});  // B opens before A's redraw runs
  await settle(); await settle();
  out.state_late = view.shownState();
  view.chooseState(3);
  view.chooseState(4);                                     // two choices: only the last one is drawn
  await settle(); await settle();
  out.state_last = view.shownState();
  void pending;
}
console.log(JSON.stringify(out));
