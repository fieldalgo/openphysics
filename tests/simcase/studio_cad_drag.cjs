// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const prefix='body1/extrude1/sketch1/',side=id=>prefix+'side/'+id;
// The version 3 view of version 4 conditions: one item per face, without condition IDs.
let items;
const fixedOf=doc=>items(doc).fixed.map(({face,kelvin})=>({face,kelvin}));
const pendingOf=doc=>items(doc).pending.map(({id,...item})=>item);
test.before(async()=>{({conditionItems:items}=await import(base+'workspace-cad-schema.mjs'));});
test('split and merge preserve the sketch constraints and require explicit temperature choices',async()=>{
 const {rectangleDocument,setCadTemperature}=await import(base+'workspace-cad-document.mjs');
 const {partitionSide}=await import(base+'workspace-cad-topology.mjs');
 const {resolveItem}=await import(base+'workspace-cad-selection.mjs');
 // the unresolved item of the 300 K condition, onto the chosen face; an overlap throws
 const reselectTemperature=(doc,_,face)=>resolveItem(doc,doc.conditions.find(c=>c.unresolved.length).id,0,[face]);
 const {writeModel3dSession,readModel3dSession}=await import(base+'workspace-model3d-session.mjs');
 const old=setCadTemperature(setCadTemperature(rectangleDocument(),side('bottom'),300),side('top'),320);
 const split=partitionSide(old,side('bottom')),children=split.commands.at(-1).children.map(side);
 assert.deepEqual(split.commands.slice(0,-1),old.commands);
 assert.deepEqual(fixedOf(split),[{face:side('top'),kelvin:320}]);
 assert.deepEqual(pendingOf(split),[{face:side('bottom'),kelvin:300,reason:'split',candidates:children}]);
 assert.throws(()=>reselectTemperature(split,0,side('top')),e=>e.code==='CAD_CONDITION_OVERLAP');
 assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(split))).document,split);
 const restored=reselectTemperature(split,0,children[1]);assert.equal(restored.version,16);
 const merge=partitionSide(restored,children[0]);
 assert.equal(pendingOf(merge)[0].reason,'merge');assert.deepEqual(pendingOf(merge)[0].candidates,[side('bottom')]);
 const done=reselectTemperature(merge,0,side('bottom'));assert.equal(done.version,16);assert.deepEqual(pendingOf(done),[]);assert.deepEqual(done.commands,old.commands);
 assert.deepEqual(new Map(fixedOf(done).map(x=>[x.face,x.kelvin])),new Map(fixedOf(old).map(x=>[x.face,x.kelvin])));
});
test('synthetic face history: identity, unique rename, split with retained name, merge and deletion',async()=>{
 const {applyChangeRecord}=await import(base+'workspace-cad-selection.mjs');
 const transferTemperatures=(before,after,changes)=>applyChangeRecord(before,after,changes);
 const {rectangleDocument,setCadTemperature}=await import(base+'workspace-cad-document.mjs');
 const f=side('right'),before=setCadTemperature(rectangleDocument(),f,320);
 const remap=(...changes)=>transferTemperatures(before,before,changes);
 assert.deepEqual(remap(),before);
 assert.deepEqual(fixedOf(remap({from:[f],to:['new']})),[{face:'new',kelvin:320}]);
 for(const [reason,changes] of [['deleted',[{from:[f],to:[]}]],['split',[{from:[f],to:[f]},{from:[f],to:['b']}]],
    ['merge',[{from:[f],to:[f]},{from:['other'],to:[f]}]]]){
  const changed=remap(...changes);assert.deepEqual(fixedOf(changed),[]);
  assert.equal(pendingOf(changed)[0].reason,reason);
 }
 const split=remap({from:[f],to:['a','b']});
 assert.deepEqual(pendingOf(transferTemperatures(split,split,[{from:['a','b'],to:['one']}]))[0].candidates,['one']);
});
test('drag uses solved geometry and the correct driving constraint in reversed metre-unit rectangles',async()=>{
 const {blankCadDocument,drawCadRectangle,extrudeCad,cadDimensions}=await import(base+'workspace-cad-document.mjs');
 const {cadPull}=await import(base+'workspace-cad-drag.mjs');
 const doc=extrudeCad(drawCadRectangle({...blankCadDocument(),unit:'m'},[.003,.004],[-.017,-.006]),.005);
 const ex=doc.commands[1],pre=[ex.body,ex.id,ex.sketch,''].join('/'),at=id=>pre+'side/'+id;
 const reply={bodies:[{id:ex.body,face_table:[{reference:at('right'),centroid_mm:[-17,-1,2.5]},{reference:at('bottom')},{reference:pre+'end'}],
  measure:{bbox:{min:[-17,-6,0],max:[3,4,5]}}}],points_mm:Object.fromEntries(doc.commands[0].lines.map((l,i)=>[l.start,[[3,4],[-17,4],[-17,-6],[3,-6]][i]]))};
 const context={document:doc,reply,word:en=>en};
 const drag=cadPull(context,{id:0});assert.deepEqual(drag.normal,[-1,0,0]);
 const edit=drag.update(5);assert.equal(cadDimensions(edit.value).get('width'),.025);assert.equal(edit.value.commands[1].depth,.005);
 assert.deepEqual(edit.preview.profile.points,[[3,4],[-22,4],[-22,-6],[3,-6]]);
 assert.throws(()=>cadPull(context,{id:1}),/anchor/);
 assert.equal(cadPull(context,{id:2}).update(3).value.commands[1].depth,.008);
 assert.throws(()=>cadPull(context,{id:2}).update(-5),/outside/);
 assert.equal(cadPull(context,{id:2}).update(.01).value,null);
});
