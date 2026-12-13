// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a studies in Studio (cad_document_v10.md sections 5, 7 and 10): the uniform time grid and
// the times a run saves, a study's words, the size of a transient run against the limits before
// asking, Studio's own field checks in the reader's words, and the kind change that keeps dropped
// values for the session.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S;
test.before(async()=>{S=await import(base+'workspace-cad-studies.mjs');});

const warm={id:'study9',name:'Warm-up',kind:'joule',initial_kelvin:293.15,time:{end_s:600,steps:120,save_every:10}};
const cool={id:'study10',name:'Cool-down',kind:'transient_heat',initial_kelvin:350,time:{end_s:600,steps:60}};
const resistance={id:'study8',name:'Resistance',kind:'electric'};

test('the uniform grid and the saved times: t_0, every save_every-th step and t_end',()=>{
 const g=S.timeGrid({end_s:600,steps:120});
 assert.equal(g.length,121);assert.equal(g[0],0);assert.equal(g[1],5);assert.equal(g.at(-1),600);
 assert.deepEqual(S.savedIndices({steps:120,save_every:10}),[0,10,20,30,40,50,60,70,80,90,100,110,120]);
 assert.deepEqual(S.savedIndices({steps:7,save_every:3}),[0,3,6,7],'t_end is saved even off the stride');
 assert.equal(S.savedIndices({steps:60}).length,61,'save_every defaults to 1');
 assert.equal(S.timeGrid({end_s:1,steps:3}).at(-1),1,'the last time is end_s exactly');
});

test('a study\'s words; steady and transient Joule studies',()=>{
 assert.equal(S.studyText(warm).en,'Warm-up · Joule heating · from 293.15 K for 10 min in 120 steps, 13 saved times (every 10th step)');
 assert.match(S.studyText(warm).ko,/293\.15 K부터 10 min 동안 120단계, 저장 시각 13개\(10단계마다\)/);
 assert.equal(S.studyText(resistance).en,'Resistance · Electric conduction');
 assert.equal(S.studyText({id:'s',name:'Hot spot',kind:'joule'}).en,'Hot spot · Joule heating · steady');
 assert.equal(S.isTransientStudy(warm),true);assert.equal(S.isTransientStudy({kind:'joule'}),false);assert.equal(S.isTransientStudy(cool),true);
 assert.deepEqual([1,2,3,4,11,12,13,21,22,101].map(S.ordinal),['1st','2nd','3rd','4th','11th','12th','13th','21st','22nd','101st']);
 assert.equal(S.timeText(0.0025),'2.5 ms');assert.equal(S.timeText(7200),'2 h');assert.equal(S.timeText(45),'45 s');
});

test('a transient run\'s size against section 10\'s limits, with the save_every that fits',()=>{
 assert.equal(S.runSize(resistance,1e5),null,'a steady study has no history');
 assert.equal(S.runSize(warm,null),null,'no mesh yet');
 const fits=S.runSize(warm,1e5);
 assert.deepEqual([fits.solve,fits.record,fits.saved,fits.over],[121e5,13e5,13,null]);
 const many=S.runSize({...cool,time:{end_s:600,steps:1000,save_every:10}},1e5);
 assert.equal(many.over,'solve','1001 × 1e5 = 1.001e8 > 2e7');
 assert.equal(S.runSize({...cool,time:{end_s:600,steps:1000}},1e3).saveEvery,5,'1001 saved times are over 201: every 5th saves 201');
 const record=S.runSize({...cool,time:{end_s:600,steps:60}},1e5);
 assert.equal(record.over,'record','61 × 1e5 = 6.1e6 > 5e6');
 assert.equal(record.saveEvery,2,'every 2nd step: 31 × 1e5 = 3.1e6 fits');
 const t=S.runSizeText(record);assert.match(t.en,/\(6,100,000 values, limit 5,000,000\)\. Save fewer times.* Saving every 2nd step fits\./);assert.match(t.ko,/2단계마다 저장하면 들어갑니다/);
 assert.equal(S.runSizeText(fits),null);
});

test('Studio checks a study\'s fields as the reader words them',()=>{
 assert.equal(S.studyProblem(warm,1),null);assert.equal(S.studyProblem(resistance,0),null);
 const p=(d,path,code='CAD_RANGE')=>assert.deepEqual(S.studyProblem(d,1),{code,path,params:{}},path);
 p({...warm,name:' '},'/studies/1/name','CAD_SCHEMA');
 p({...warm,initial_kelvin:0.5},'/studies/1/initial_kelvin');
 p({...warm,time:{end_s:0,steps:10}},'/studies/1/time/end_s');
 assert.equal(S.studyProblem({...warm,time:{end_s:1,steps:200,save_every:1}},1),null,'200 steps saving every step is 201 times');
 p({...warm,time:{end_s:1,steps:10001,save_every:100}},'/studies/1/time/steps');
 p({...warm,time:{end_s:1,steps:300}},'/studies/1/time/save_every'); // 301 saved times are over 201
 p({...warm,time:{end_s:1,steps:12.5}},'/studies/1/time/steps','CAD_SCHEMA');
 p({...warm,time:{end_s:1,steps:12,save_every:13}},'/studies/1/time/save_every');
 assert.deepEqual(S.writtenTime({end_s:60,steps:60,save_every:1}),{end_s:60,steps:60},'the default is not written');
 assert.deepEqual(S.writtenTime({end_s:60,steps:60,save_every:5}),{end_s:60,steps:60,save_every:5});
});

test('a kind change keeps id and name, drops the other kind\'s fields and gives them back later',()=>{
 const toElectric=S.changeKind(warm,'electric');
 assert.deepEqual(toElectric.set,{kind:'electric',initial_kelvin:undefined,time:undefined});
 assert.deepEqual(toElectric.kept,{initial_kelvin:293.15,time:{end_s:600,steps:120,save_every:10}});
 const back=S.changeKind({...resistance},'transient_heat',toElectric.kept);
 assert.deepEqual(back.set,{kind:'transient_heat',initial_kelvin:293.15,time:{end_s:600,steps:120,save_every:10}},'the dropped values come back');
 assert.deepEqual(back.kept,{});
 const steady=S.changeKind(warm,'joule',{},{transient:false});
 assert.equal(steady.set.time,undefined);assert.equal(steady.kept.time.steps,120,'a steady Joule study keeps the grid aside');
 assert.deepEqual(S.changeKind(resistance,'transient_heat').set,{kind:'transient_heat',initial_kelvin:293.15,time:{end_s:60,steps:60}},'defaults');
});

test('studies, potentials and unused properties do not make a steady result history; a study result follows its own study',async()=>{
 const M=await import(base+'workspace-cad-materials.mjs');
 const doc={format:'openphysics-cad',version:10,name:'Bar',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],
  materials:[{id:'mat4',name:'Copper',thermal_conductivity:390}],bodies:[],interfaces:[],
  conditions:[{id:'bc5',kind:'fixed_temperature',kelvin:300,faces:['body3/extrude2/sketch1/start'],unresolved:[]}],studies:[]};
 const steady={result:'cad-steady-heat-v3',document:doc,settings:{h_mm:2}};
 const more=structuredClone(doc);
 more.studies=[cool];more.materials[0].density=8940;more.materials[0].electrical_conductivity=5.8e7;
 more.conditions.push({id:'bc6',kind:'potential',volts:0,faces:['body3/extrude2/sketch1/end'],unresolved:[]});
 assert.deepEqual(M.runStatus(steady,more,{h_mm:2}),{current:true,differs:[]});
 const run={result:'cad-transient-heat-v1',study:'study10',document:more,settings:{h_mm:2}};
 assert.equal(M.runStatus(run,more,{h_mm:2}).current,true);
 const other=structuredClone(more);other.studies.push(warm);other.conditions[1].volts=5;
 assert.equal(M.runStatus(run,other,{h_mm:2}).current,true,'another study and an electric condition are not read by a transient heat study');
 const longer=structuredClone(more);longer.studies[0].time={end_s:1200,steps:60};
 assert.deepEqual(M.runStatus(run,longer,{h_mm:2}),{current:false,differs:['study']});
 const capacity=structuredClone(more);capacity.materials[0].density=9000;
 assert.deepEqual(M.runStatus(run,capacity,{h_mm:2}),{current:false,differs:['physics']});
 assert.equal(M.runStatus(steady,capacity,{h_mm:2}).current,true,'steady heat uses no density');
});
