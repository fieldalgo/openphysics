// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
test('CAD session stores driving dimensions, ordered operations and stable entity references',async()=>{
 const {rectangleDocument,editCad,cadDimensions}=await import(root+'workspace-cad-document.mjs');
 const {readModel3dSession,writeModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const base=rectangleDocument(),changed=editCad(base,[['width',25]],8);
 const again=editCad(changed,[['width',20]],5);
 const file=JSON.parse(writeModel3dSession(again));
 assert.deepEqual(readModel3dSession(file).document,again);
 assert.equal(cadDimensions(again).get('width'),20);assert.equal(cadDimensions(changed).get('width'),25);
 assert.deepEqual(again.commands[0],base.commands[0]);assert.deepEqual(again.commands[1],base.commands[1]);
 assert.equal(again.commands.filter(c=>c.op==='set_dimension').length,1);
 assert.throws(()=>readModel3dSession({...file,document:{...again,version:2}}),/unsupported CAD/);
 assert.throws(()=>writeModel3dSession(again,null,[{}]),/cannot contain/);
});

test('native replay of a saved session preserves the measured B-rep and refuses broken commands',
 {skip:!process.env.OPENPHYSICS_CAD_WORKER},async()=>{
 const {spawnSync}=require('node:child_process');
 const {rectangleDocument,editCad}=await import(root+'workspace-cad-document.mjs');
 const {readModel3dSession,writeModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 function replay(doc){
  const result=spawnSync(process.env.OPENPHYSICS_CAD_WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
  assert.equal(result.status,0,result.stderr);
  return JSON.parse(result.stdout);
 }
 const baseline=rectangleDocument(),before=replay(baseline);
 assert.equal(before.ok,true);assert.equal(before.degrees_of_freedom,0);
 assert.equal(before.measure.faces,6);assert.equal(before.measure.volume,1000);
 const restored=readModel3dSession(JSON.parse(writeModel3dSession(baseline))).document;
 assert.deepEqual(replay(restored),before);
 assert.equal(replay(editCad(restored,[['width',25]],8)).measure.volume,2000);
 const bad=structuredClone(restored);bad.commands[0].lines.pop();
 assert.equal(replay(bad).ok,false);
 const missing=structuredClone(restored);missing.commands[1].sketch='missing';
 assert.equal(replay(missing).ok,false);
 const wrong=structuredClone(restored);wrong.commands[0].constraints.push({id:'another',kind:'length',line:'bottom',value:25});
 assert.equal(replay(wrong).ok,false);
});
