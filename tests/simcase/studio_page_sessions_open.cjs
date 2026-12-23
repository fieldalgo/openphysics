// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Open of a page's own session file (review A6): a session saved by Transient magnetics, Plates and shells,
// 2D physics or 3D frames is read by its page's reader (parseSession, the reader of File › Open) and opens on that
// page, not refused as "saved before the units and naming batch" (the optical and multiphysics versions 1 to 5).
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const EXAMPLES=path.join(__dirname,'../../examples/simcase');
const load=name=>JSON.parse(fs.readFileSync(path.join(EXAMPLES,name),'utf8'));
let N,G,writers;
test.before(async()=>{
 await import(root+'workspace-physics2d-view.mjs');            // registers the 2D physics adapters, as the app does
 N=await import(root+'workspace-notebook.mjs');G=await import(root+'workspace-page-sessions.mjs');
 writers={
  magnetics2d:[(await import(root+'workspace-magnetics2d-session.mjs')).writeMagnetics2dSession,'transient_eddy_busbar_pair.json','transient-magnetics'],
  'plates-shells':[(await import(root+'workspace-shell-session.mjs')).writeShellSession,'plate_angle_ply_clamped.json','plates-shells'],
  physics2d:[(await import(root+'workspace-physics2d-session.mjs')).writePhysics2dSession,'flow_channel_post.json','physics2d'],
  frames:[(await import(root+'workspace-frame-session.mjs')).writeFrameSession,'frame_cantilever_tip_load.json','frames'],
 };
});

test('A6: each page\'s saved session is read by File › Open\'s reader as that page\'s session', ()=>{
 for(const [application,[write,example,card]] of Object.entries(writers)){
  const doc=load(example),text=write(doc,[]);
  const session=N.parseSession(text);
  assert.equal(session.application,application,example);
  assert.deepEqual(session.document,doc,example);
  assert.deepEqual(session.runs,[],example);
  assert.equal(G.PAGE_SESSIONS[application].card,card);
 }
 assert.deepEqual(Object.keys(G.PAGE_SESSIONS).sort(),Object.keys(writers).sort());
});

test('A6: the table\'s applications are the session modules\' own', async()=>{
 const own=[(await import(root+'workspace-magnetics2d-session.mjs')).MAGNETICS2D_APPLICATION,(await import(root+'workspace-shell-session.mjs')).SHELL_APPLICATION,
  (await import(root+'workspace-physics2d-session.mjs')).PHYSICS2D_APPLICATION,(await import(root+'workspace-frame-session.mjs')).FRAME_APPLICATION];
 assert.deepEqual(Object.keys(G.PAGE_SESSIONS).sort(),own.sort());
});

test('A6: the optical sessions of versions 1 to 5 keep their refusal', ()=>{
 for(const version of [1,2,3,4,5])
  assert.throws(()=>N.parseSession(JSON.stringify({format:'openphysics-studio-session',version,application:'optical'})),/saved before the units and naming batch/);
});

test('A6: a page\'s session the page refuses is refused in the page\'s words', ()=>{
 const text=JSON.stringify({format:'openphysics-studio-session',version:99,application:'physics2d',document:load('flow_channel_post.json'),runs:[]});
 assert.throws(()=>N.parseSession(text),/2D physics session is version 99/);
});
