// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a physics panels in Studio (cad_document_v10.md sections 4 and 6): a potential is an
// electric condition beside a thermal and a mesh size one on the same face, its value and labels read
// in both languages, and only a version 10 model offers it.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(base+'workspace-cad-materials.mjs');});

const face='body3/extrude2/sketch1/end';
const doc=version=>({format:'openphysics-cad',version,name:'Bar',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Copper',thermal_conductivity:390}],bodies:[],interfaces:[],
 conditions:[{id:'bc5',kind:'convection',coefficient:10,ambient_kelvin:300,faces:[face],unresolved:[]},
  {id:'bc6',kind:'potential',volts:-12.5,faces:[face],unresolved:[]},
  {id:'bc7',kind:'mesh_size',size:0.5,faces:[face],unresolved:[]}],studies:[]});

test('a face holds one condition of each category; a potential is electric',()=>{
 const d=doc(10),held=M.faceConditions(d,face);
 assert.deepEqual([held.thermal.id,held.electric.id,held.mesh_size.id],['bc5','bc6','bc7']);
 assert.equal(M.categoryOf('potential'),'electric');
 assert.deepEqual(Object.keys(M.faceConditions({...d,version:9},face)),['thermal','mesh_size'],'before version 10 a face has no electric slot');
 assert.equal(M.conditionValue(d.conditions[1]),'−12.5 V');
 assert.deepEqual(M.applyPlan(d,null,[face],'potential'),{others:[],covered:[],unknown:[]},'a thermal condition is no other kind for a potential');
});

test('labels of potential edits and electric removals, in both languages',()=>{
 assert.deepEqual(M.PHYSICS_LABELS.condition('potential',2,false),{en:'Apply potential on 2 faces',ko:'면 2개에 전위 적용'});
 assert.deepEqual(M.PHYSICS_LABELS.removeFaces('electric',1),{en:'Remove 1 face from electric conditions',ko:'면 1개를 전기 조건에서 빼기'});
 assert.deepEqual(M.PHYSICS_LABELS.removeFaces('thermal',2),{en:'Remove 2 faces from thermal conditions',ko:'면 2개를 열 조건에서 빼기'},'as before');
 assert.deepEqual(M.PHYSICS_LABELS.properties('mat4'),{en:'Change properties of mat4',ko:'mat4 속성 변경'});
});

