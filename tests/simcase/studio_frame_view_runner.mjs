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
async function answer(pending, match, value) {
  for (let k = 0; k < 50; k++) {
    await settle();
    const i = pending.findIndex(match);
    if (i >= 0) { const [p] = pending.splice(i, 1); p.ok(typeof value === 'function' ? value(p) : value); await settle(); return p; }
  }
  throw new Error('no request matched');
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
console.log(JSON.stringify(out));
