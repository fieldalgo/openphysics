// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a Studio words (cad_document_v10.md sections 3, 6, 9, 10 and 11): every new refusal and
// notice in English and Korean, built from code, params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});

const doc={format:'openphysics-cad',version:10,name:'Busbar',unit:'mm',next_id:13,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Copper',thermal_conductivity:390,density:8940,specific_heat:385,electrical_conductivity:5.8e7},{id:'mat11',name:'FR-4',thermal_conductivity:0.3}],
 bodies:[{body:'body3',material:'mat4'}],interfaces:[],
 conditions:[{id:'bc5',kind:'potential',volts:0,faces:['body3/extrude2/sketch1/start'],unresolved:[]},
  {id:'bc6',kind:'potential',volts:10,faces:['body3/extrude2/sketch1/end'],unresolved:[]},
  {id:'bc7',kind:'fixed_temperature',kelvin:300,faces:['body3/extrude2/sketch1/side/top'],unresolved:[]},
  {id:'bc12',kind:'fixed_temperature',kelvin:320,faces:['body3/extrude2/sketch1/side/left'],unresolved:[]}],
 studies:[{id:'study8',name:'Resistance',kind:'electric'},{id:'study9',name:'Warm-up',kind:'joule',initial_kelvin:293.15,time:{end_s:600,steps:120,save_every:10}}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('a missing material property names the body, the material and the property',()=>{
 for(const property of ['density','specific_heat','electrical_conductivity']){
  const t=both(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat11',property}),property);
  assert.match(t.en,/needs the .+ of body3, and its material mat11 \(FR-4\) has none\. Enter it under Materials\./);
 }
 assert.match(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat11',property:'specific_heat'}).ko,/비열/);
 // the subject particle follows the last syllable: 밀도가, 비열이, 전기 전도율이
 assert.match(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat11',property:'density'}).ko,/밀도가 필요한데/);
 assert.match(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat11',property:'specific_heat'}).ko,/비열이 필요한데/);
 assert.match(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat11',property:'electrical_conductivity'}).ko,/전기 전도율이 필요한데/);
});

test('every CAD_ELECTRIC reason has words',()=>{
 assert.match(both(R('CAD_ELECTRIC',{reason:'no_conductor'}),'no_conductor').en,/^This study cannot run: no body conducts/);
 assert.match(both(R('CAD_ELECTRIC',{reason:'insulator',face:'body9/extrude8/sketch7/end'}),'insulator').en,/face body9\/extrude8\/sketch7\/end has an electric condition but its body does not conduct/);
 assert.match(both(R('CAD_ELECTRIC',{reason:'anchor',bodies:['body3','body5']}),'anchor').en,/body3, body5 have no face with a fixed potential, so the potential is not determined; add a potential \(0 V for ground\)/);
 assert.match(both(R('CAD_ELECTRIC',{reason:'balance',error_rel:3e-9}),'balance').en,/current and power balance check \(error 3\.0e-7 %\)/);
});

test('result limits, cancelled and timed-out runs, a busy server',()=>{
 const record=both(R('CAD_RESULT_LIMIT',{reason:'record',values:7200000,limit:5000000}),'record');
 assert.match(record.en,/\(7,200,000 values, limit 5,000,000\)\. Save fewer times: raise "Save every"/);
 assert.match(both(R('CAD_RESULT_LIMIT',{reason:'solve',values:24000000,limit:20000000}),'solve').en,/history would be too large to solve .*Use fewer time steps/);
 assert.equal(R('CAD_RUN_CANCELLED').en,'The run was cancelled. Nothing was saved; the model is unchanged.');
 both(R('CAD_RUN_CANCELLED'),'cancelled');both(R('CAD_RUN_TIMEOUT'),'timeout');both(R('CAD_HEAT_BUSY'),'busy');
 for(const code of ['CAD_RUN_CANCELLED','CAD_RUN_TIMEOUT','CAD_RESULT_LIMIT'])assert.doesNotMatch(R(code,{reason:'record'}).en,/The last valid model is kept/,'a run refusal does not speak of an edit');
});

test('a transient heat balance names its time step; meeting electrodes are their own conflict',()=>{
 assert.match(both(R('CAD_HEAT',{reason:'balance',error_rel:2e-6,interval:14}),'transient balance').en,/failed its heat balance check in time step 14 \(error 2\.0e-4 %\)/);
 assert.doesNotMatch(R('CAD_HEAT',{reason:'balance',error_rel:2e-11}).en,/time step/,'a steady balance has no step');
 const electric=both(R('CAD_CONDITION_CONFLICT',{faces:['body3/extrude2/sketch1/start','body3/extrude2/sketch1/end']}),'electric');
 assert.match(electric.en,/belong to two electric conditions that meet/);
 assert.match(R('CAD_CONDITION_CONFLICT',{faces:['body3/extrude2/sketch1/side/top','body3/extrude2/sketch1/side/left']}).en,/different fixed temperatures/,'thermal stays as before');
 assert.match(both(R('CAD_CONDITION_OVERLAP',{face:'f',condition:'bc5',kind:'potential'}),'overlap').en,/already has a potential condition, bc5/);
});

test('version 10 paths and ranges are worded',()=>{
 const range=(path,re)=>assert.match(both(R('CAD_RANGE',{},path),path).en,re,path);
 range('/materials/1/density',/density is outside its range \(material mat11 \(FR-4\)\): \(0, 100,000\] kg\/m³/);
 range('/materials/0/electrical_conductivity',/electrical conductivity .*\(0, 10⁹\] S\/m/);
 range('/conditions/0/volts',/potential is outside its range \(condition bc5\)/);
 range('/studies/1/initial_kelvin',/initial temperature is outside its range \(study study9 \(Warm-up\)\): 1–2,000 K/);
 range('/studies/1/time/steps',/number of time steps .*1 to 10,000/);
 range('/studies/1/time/save_every',/saving interval .*saving at most 201 times/);
 assert.equal(R('CAD_ID_UNKNOWN',{},'/study').en,'The study of this run no longer exists in the model. Choose another study.');
 assert.deepEqual(K.ELECTRIC_KINDS,{potential:['potential','전위']},'the current electrode left version 10');assert.equal(K.CONDITION_KINDS.potential,undefined,'a version 6 model offers no electric kind');
 assert.match(R('CAD_HEAT',{reason:'balance',error_rel:2e-6,interval:4}).ko,/해가 4번째 시간 단계에서 열수지 검사를/);
});

test('the worker\'s CAD_UNRESOLVED sentence has its Korean line',()=>{
 assert.equal(K.korean('Reselect unresolved boundary conditions before meshing or solving'),'풀리지 않은 경계 조건을 메시를 만들거나 풀기 전에 다시 고르세요');
});
