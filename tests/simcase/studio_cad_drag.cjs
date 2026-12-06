// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const prefix='body1/extrude1/sketch1/',side=id=>prefix+'side/'+id;
test('split and merge preserve the sketch constraints and require explicit temperature choices',async()=>{
 const {rectangleDocument,setCadTemperature}=await import(base+'workspace-cad-document.mjs');
 const {partitionSide,reselectTemperature}=await import(base+'workspace-cad-topology.mjs');
 const {writeModel3dSession,readModel3dSession}=await import(base+'workspace-model3d-session.mjs');
 const old=setCadTemperature(setCadTemperature(rectangleDocument(),side('bottom'),300),side('top'),320);
 const split=partitionSide(old,side('bottom')),children=split.commands.at(-1).children.map(side);
 assert.deepEqual(split.commands.slice(0,-1),old.commands);
 assert.deepEqual(split.fixed_temperatures,[{face:side('top'),kelvin:320}]);
 assert.deepEqual(split.pending_temperatures,[{face:side('bottom'),kelvin:300,reason:'split',candidates:children}]);
 assert.equal(reselectTemperature(split,0,side('top')),null);
 assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(split))).document,split);
 const restored=reselectTemperature(split,0,children[1]);assert.equal(restored.version,3);
 const merge=partitionSide(restored,children[0]);
 assert.equal(merge.pending_temperatures[0].reason,'merge');assert.deepEqual(merge.pending_temperatures[0].candidates,[side('bottom')]);
 const done=reselectTemperature(merge,0,side('bottom'));assert.equal(done.version,2);assert.deepEqual(done.commands,old.commands);
 assert.deepEqual(new Map(done.fixed_temperatures.map(x=>[x.face,x.kelvin])),new Map(old.fixed_temperatures.map(x=>[x.face,x.kelvin])));
});
test('synthetic face history: identity, unique rename, split with retained name, merge and deletion',async()=>{
 const {transferTemperatures}=await import(base+'workspace-cad-topology.mjs');
 const {rectangleDocument,setCadTemperature}=await import(base+'workspace-cad-document.mjs');
 const f=side('right'),before=setCadTemperature(rectangleDocument(),f,320);
 const remap=(...changes)=>transferTemperatures(before,before,changes);
 assert.deepEqual(remap(),before);
 assert.deepEqual(remap({from:[f],to:['new']}).fixed_temperatures,[{face:'new',kelvin:320}]);
 for(const [reason,changes] of [['deleted',[{from:[f],to:[]}]],['split',[{from:[f],to:[f]},{from:[f],to:['b']}]],
    ['merge',[{from:[f],to:[f]},{from:['other'],to:[f]}]]]){
  const changed=remap(...changes);assert.equal(changed.fixed_temperatures,undefined);
  assert.equal(changed.pending_temperatures[0].reason,reason);
 }
 const split=remap({from:[f],to:['a','b']});
 assert.deepEqual(transferTemperatures(split,split,[{from:['a','b'],to:['one']}]).pending_temperatures[0].candidates,['one']);
});
test('drag uses solved geometry and the correct driving constraint in reversed metre-unit rectangles',async()=>{
 const {blankCadDocument,drawCadRectangle,extrudeCad,cadDimensions}=await import(base+'workspace-cad-document.mjs');
 const {cadPull}=await import(base+'workspace-cad-drag.mjs');
 const doc=extrudeCad(drawCadRectangle({...blankCadDocument(),unit:'m'},[.003,.004],[-.017,-.006]),.005);
 const reply={face_table:[{reference:side('right'),centroid_mm:[-17,-1,2.5]},{reference:side('bottom')},{reference:prefix+'end'}],
  depth_mm:5,outline_mm:[[3,4],[-17,4],[-17,-6],[3,-6]],measure:{bbox:{min:[-17,-6,0],max:[3,4,5]}}};
 const context={document:doc,reply,word:en=>en};
 const drag=cadPull(context,{id:0});assert.deepEqual(drag.normal,[-1,0,0]);
 const edit=drag.update(5);assert.equal(cadDimensions(edit.value).get('width'),.025);assert.equal(edit.value.commands[1].depth,.005);
 assert.deepEqual(edit.preview.profile.points,[[3,4],[-22,4],[-22,-6],[3,-6]]);
 assert.throws(()=>cadPull(context,{id:1}),/anchor/);
 assert.equal(cadPull(context,{id:2}).update(3).value.commands[1].depth,.008);
 assert.throws(()=>cadPull(context,{id:2}).update(-5),/outside/);
 assert.equal(cadPull(context,{id:2}).update(.01).value,null);
});
