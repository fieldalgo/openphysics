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

test('blank, drawn, extruded and resized documents have separate history entries',async()=>{
 const {blankCadDocument,drawCadRectangle,extrudeCad,editCad}=await import(root+'workspace-cad-document.mjs');
 const {Model3dHistory}=await import(root+'workspace-model3d.mjs');
 const {writeModel3dSession,readModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const blank=blankCadDocument(),history=new Model3dHistory(blank);
 assert.throws(()=>drawCadRectangle(blank,[2,3],[2,8]));
 const drawn=drawCadRectangle(blank,[3,4],[-17,-6]),solid=extrudeCad(drawn,5);
 assert.equal(drawn.commands[0].constraints[0].kind,'fixed');
 const changed=editCad(solid,[['width',25]],5);
 for(const doc of [blank,drawn,solid,changed])assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(doc))).document,doc);
 for(const doc of [drawn,solid,changed])assert.ok(history.record(doc));
 for(const doc of [solid,drawn,blank])assert.deepEqual(history.undo(),doc);
 for(const doc of [drawn,solid,changed])assert.deepEqual(history.redo(),doc);
});

test('native replay keeps the picked corner and drawing direction across sketch edits',
 {skip:!process.env.OPENPHYSICS_CAD_WORKER},async()=>{
 const {spawnSync}=require('node:child_process');
 const {blankCadDocument,drawCadRectangle,extrudeCad,editCad}=await import(root+'workspace-cad-document.mjs');
 function replay(doc){
  const job=spawnSync(process.env.OPENPHYSICS_CAD_WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
  assert.equal(job.status,0,job.stderr);const result=JSON.parse(job.stdout);
  assert.ok(result.ok,result.refused);return result;
 }
 const blank={...blankCadDocument(),unit:'m'};assert.equal(replay(blank).stage,'empty');
 const drawn=drawCadRectangle(blank,[.003,.004],[-.017,-.006]);
 const sketch=replay(editCad(drawn,[['width',.025]]));
 assert.equal(sketch.stage,'sketch');assert.equal(sketch.closed_profiles,1);
 assert.equal(sketch.degrees_of_freedom,0);assert.equal(sketch.area_mm2,250);
 assert.deepEqual(sketch.lines_mm[0],[[3,4],[-22,4]]);
 const solid=replay(extrudeCad(editCad(drawn,[['width',.025]]),.005));
 assert.deepEqual(solid.measure.bbox,{min:[-22,-6,0],max:[3,4,5]});
 assert.equal(solid.measure.faces,6);assert.equal(solid.measure.volume,1250);
 const origin=drawCadRectangle(blank,[0,0],[.020,-.010]);
 assert.equal(origin.commands[0].constraints[0].kind,'origin');
 assert.equal(replay(extrudeCad(origin,.005)).measure.volume,1000);
});
