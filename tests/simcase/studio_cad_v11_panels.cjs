// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6b physics panels in Studio (cad_document_v11.md sections 4 and 6): a structural condition
// is a fourth category beside thermal, electric and mesh size on the same face; its values and labels
// read in both languages; covered faces are refused for it as for a thermal kind; only a version 11
// model offers it.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(base+'workspace-cad-materials.mjs');});

const face='body3/extrude2/sketch1/end',side='body3/extrude2/sketch1/side/left';
const doc=(version,unit='mm')=>({format:'openphysics-cad',version,name:'Bar',unit,next_id:20,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Steel',thermal_conductivity:50,young_modulus:2e11,poisson_ratio:0.3}],bodies:[],interfaces:[],
 conditions:[{id:'bc5',kind:'convection',coefficient:10,ambient_kelvin:300,faces:[face],unresolved:[]},
  {id:'bc6',kind:'potential',volts:0,faces:[face],unresolved:[]},
  {id:'bc7',kind:'mesh_size',size:0.5,faces:[face],unresolved:[]},
  {id:'bc8',kind:'displacement',dx:0.25,dz:-1,faces:[face],unresolved:[]},
  {id:'bc9',kind:'force',fx:0,fy:-500,fz:12.5,faces:[side],unresolved:[]},
  {id:'bc10',kind:'pressure',pa:-2e5,faces:[],unresolved:[]},
  {id:'bc11',kind:'fixed',faces:[],unresolved:[]}],studies:[]});

test('a face holds one condition of each of four categories; the structural kinds',()=>{
 const d=doc(11),held=M.faceConditions(d,face);
 assert.deepEqual([held.thermal.id,held.electric.id,held.mesh_size.id,held.structural.id],['bc5','bc6','bc7','bc8']);
 for(const k of ['fixed','displacement','symmetry','pressure','force'])assert.equal(M.categoryOf(k),'structural',k);
 assert.deepEqual(Object.keys(M.faceConditions({...d,version:10},face)),['thermal','mesh_size','electric'],'before version 11 a face has no structural slot');
 assert.deepEqual(M.KINDS.displacement,{fields:[],optional:['dx','dy','dz'],category:'structural'});
 assert.deepEqual(M.KINDS.force.fields,['fx','fy','fz']);
});

test('structural values: the components a displacement gives, a pressure, a force vector',()=>{
 const d=doc(11);
 assert.equal(M.conditionValue(d.conditions[3]),'x 0.25 mm, z −1 mm','the free component is not listed');
 assert.equal(M.conditionValue(d.conditions[3],'in'),'x 0.25 in, z −1 in','in the document unit');
 assert.equal(M.conditionValue(d.conditions[4]),'(0, −500, 12.5) N');
 assert.equal(M.conditionValue(d.conditions[5]),'−200000 Pa');
 assert.equal(M.conditionValue(d.conditions[6]),'');
});

test('a structural kind meets other structural kinds only, and covered faces are refused for it',()=>{
 const d=doc(11);
 assert.deepEqual(M.applyPlan(d,null,[face],'fixed'),{others:[{face,condition:'bc8',kind:'displacement'}],covered:[],unknown:[]});
 assert.deepEqual(M.applyPlan(d,null,[face],'fixed_temperature').others,[{face,condition:'bc5',kind:'convection'}],'thermal as before');
 const reply={bodies:[{face_table:[{reference:side,area_mm2:50,exposed_area_mm2:0},{reference:face,area_mm2:50}]}],contacts:[]};
 assert.deepEqual(M.applyPlan(d,reply,[side,face],'force').covered,[side]);
 assert.deepEqual(M.applyPlan(d,reply,[side],'potential').covered,[],'electric conditions are not checked here, as in version 10');
});

test('labels of structural edits and removals, in both languages',()=>{
 assert.deepEqual(M.PHYSICS_LABELS.condition('displacement',1,false),{en:'Apply prescribed displacement on 1 face',ko:'면 1개에 변위 지정 적용'});
 assert.deepEqual(M.PHYSICS_LABELS.condition('symmetry',2,true),{en:'Replace with symmetry on 2 faces',ko:'면 2개에 대칭 바꿔 적용'});
 assert.deepEqual(M.PHYSICS_LABELS.removeFaces('structural',3),{en:'Remove 3 faces from structural conditions',ko:'면 3개를 구조 조건에서 빼기'});
});
