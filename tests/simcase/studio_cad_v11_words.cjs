// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6b Studio words (cad_document_v11.md sections 3, 5, 6, 9 and 11): every new refusal in
// English and Korean, built from code, params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});

const doc={format:'openphysics-cad',version:11,name:'Bracket',unit:'mm',next_id:14,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Aluminium',thermal_conductivity:167,young_modulus:6.9e10,poisson_ratio:0.33}],
 bodies:[{body:'body3',material:'mat4'}],interfaces:[],
 conditions:[{id:'bc5',kind:'fixed',faces:['body3/extrude2/sketch1/side/left'],unresolved:[]},
  {id:'bc6',kind:'force',fx:0,fy:-500,fz:0,faces:['body3/extrude2/sketch1/side/right'],unresolved:[]},
  {id:'bc7',kind:'displacement',dx:0.1,faces:['body3/extrude2/sketch1/side/bottom'],unresolved:[]},
  {id:'bc9',kind:'symmetry',faces:['body3/extrude2/sketch1/start'],unresolved:[]}],
 studies:[{id:'study10',name:'Tip load',kind:'structural'},
  {id:'study12',name:'Warm-up',kind:'transient_heat',initial_kelvin:293.15,time:{end_s:120,steps:60,save_every:10}},
  {id:'study13',name:'Stress after warm-up',kind:'thermo_structural',reference_kelvin:293.15,heat:'study12'}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('a structural group without a support, and one with a free rigid motion',()=>{
 const none=both(R('CAD_STRUCTURE_ANCHOR',{reason:'none',bodies:['body3']}),'none');
 assert.match(none.en,/^body3 has no support \(a fixed support, a prescribed displacement or a symmetry face\) on an exposed face, so it is free to move\./);
 assert.match(none.ko,/body3의 드러난 면에 지지 조건/);
 assert.match(both(R('CAD_STRUCTURE_ANCHOR',{reason:'none',bodies:['body3','body8']}),'two').en,/^body3, body8 have no support .+ so they are free to move/);
 const rigid=both(R('CAD_STRUCTURE_ANCHOR',{reason:'rigid',bodies:['body3'],free:[
  {kind:'translation',axis:'x'},{kind:'translation',axis:'y'},{kind:'rotation',axis:'z',point_mm:[50,10.00004,0]}]}),'rigid');
 assert.match(rigid.en,/^The supports of body3 still leave it free to move: moving along x; moving along y; turning about the z axis through \(50, 10, 0\) mm\. Add a support that holds these motions/);
 assert.match(rigid.ko,/x 방향 이동, y 방향 이동, \(50, 10, 0\) mm를 지나는 z축 둘레 회전/);
 // a rotation without a point, a combination, and a single motion
 const one=R('CAD_STRUCTURE_ANCHOR',{reason:'rigid',bodies:['body3'],free:[{kind:'rotation',axis:'x'}]});
 assert.match(one.en,/free to move: turning about the x axis\. Add a support that holds this motion/);
 assert.match(R('CAD_STRUCTURE_ANCHOR',{reason:'rigid',bodies:['body3'],free:[{kind:'other',rotation:[0.6,0.8,0],translation_mm:[0,0,1]}]}).en,/a combined turning and moving/);
});

test('the structural balance check and a failed solve',()=>{
 assert.match(both(R('CAD_STRUCTURE',{reason:'balance',error_rel:2e-8}),'balance').en,/^The structural solution failed its force balance or work check \(error 2\.0e-6 %\)\. Try a different curve tolerance or mesh size/);
 assert.match(both(R('CAD_STRUCTURE',{}),'other').en,/^The structural solve failed\./);
});

test('every symmetry reason has words',()=>{
 for(const reason of ['not_planar','not_axis_aligned']){
  const t=both(R('CAD_CONDITION_SYMMETRY',{face:'body3/extrude2/sketch1/start',reason}),reason);
  assert.match(t.en,/^Face body3\/extrude2\/sketch1\/start of a symmetry condition cannot be held as a symmetry plane: /);
 }
 assert.match(R('CAD_CONDITION_SYMMETRY',{face:'f',reason:'not_axis_aligned'}).en,/normal to the x, y or z axis/);
});

test('elastic properties, ranges and condition kinds',()=>{
 for(const [property,en,ko] of [['young_modulus',"Young's modulus",'영률이'],['poisson_ratio',"Poisson's ratio",'푸아송 비가'],['thermal_expansion','thermal expansion coefficient','열팽창 계수가']]){
  const t=both(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat4',property}),property);
  assert.ok(t.en.includes(`needs the ${en} of body3, and its material mat4 (Aluminium) has none`),t.en);
  assert.ok(t.ko.includes(`${ko} 필요한데`),t.ko);
 }
 const ranges={'/materials/0/young_modulus':'(0, 10¹³] Pa','/materials/0/poisson_ratio':'[0, 0.5)','/materials/0/thermal_expansion':'−10⁻⁴ to 10⁻³ 1/K',
  '/studies/2/reference_kelvin':'1–2,000 K','/conditions/2/dx':'at most 1,000,000 mm in size','/conditions/1/fy':'−10⁹ to 10⁹ N','/conditions/3/pa':'−10¹⁰ to 10¹⁰ Pa'};
 for(const [path,range] of Object.entries(ranges)){
  const t=both(R('CAD_RANGE',{},path),path);
  assert.ok(t.en.includes(`: ${range}.`),t.en);
 }
 assert.match(R('CAD_RANGE',{},'/studies/2/reference_kelvin').en,/^The stress-free temperature is outside its range \(study study13 \(Stress after warm-up\)\)/);
 const o=both(R('CAD_CONDITION_OVERLAP',{face:'body3/extrude2/sketch1/start',condition:'bc9',kind:'symmetry'}),'overlap');
 assert.match(o.en,/already has a symmetry condition, bc9/);
 assert.match(R('CAD_CONDITION_OVERLAP',{face:'f',condition:'bc7',kind:'displacement'}).ko,/변위 지정 조건 bc7/);
});

test('meeting supports, the heat study and a displacement without components',()=>{
 const c=both(R('CAD_CONDITION_CONFLICT',{faces:['body3/extrude2/sketch1/side/left','body3/extrude2/sketch1/side/bottom']}),'conflict');
 assert.match(c.en,/belong to supports that meet at an edge or a point and hold a displacement component at different values there/);
 // thermal conflicts keep their words
 assert.match(K.cadRefusal({code:'CAD_CONDITION_CONFLICT',params:{faces:['a','b']}},null).en,/different fixed temperatures/);
 const used=both(R('CAD_FEATURE_IN_USE',{study:'study12',dependents:['study13']},'/studies/1'),'in use');
 assert.match(used.en,/^Study study12 \(Warm-up\) is the heat solve of study13\. Choose another heat study for it first\./);
 assert.match(used.ko,/스터디 study12\(Warm-up\)은\(는\) study13의 열해석입니다/);
 assert.match(both(R('CAD_ID_UNKNOWN',{},'/studies/2/heat'),'unknown heat').en,/^The heat study of study study13 \(Stress after warm-up\) does not exist\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/2/heat'),'heat kind').en,/must be a transient heat or Joule study/);
 const bare={...doc,conditions:[{id:'bc7',kind:'displacement',faces:['f'],unresolved:[]}]};
 assert.match(K.cadRefusal({code:'CAD_SCHEMA',params:{},path:'/conditions/0'},bare).en,/^A prescribed displacement needs at least one of its x, y and z components \(condition bc7\)/);
});
