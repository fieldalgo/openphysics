// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6b studies in Studio (cad_document_v11.md sections 5, 7 and 10): the structural kinds are
// offered for version 11 only, a thermo-structural study reads its stress-free temperature and heat
// solve in both languages, a kind change keeps and gives back its fields, Studio checks the stress-free
// temperature as the reader does, and a structural run follows its structure phase.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,R,P;
test.before(async()=>{S=await import(base+'workspace-cad-studies.mjs');R=await import(base+'workspace-cad-run.mjs');P=await import(base+'workspace-cad-physics.mjs');});

const studies=[{id:'study10',name:'Tip load',kind:'structural'},
 {id:'study12',name:'Warm-up',kind:'transient_heat',initial_kelvin:293.15,time:{end_s:120,steps:60,save_every:10}},
 {id:'study13',name:'Hot wall',kind:'thermo_structural',reference_kelvin:293.15},
 {id:'study14',name:'After warm-up',kind:'thermo_structural',reference_kelvin:300,heat:'study12'}];

test('the structural kinds are offered from version 11, with their starting fields',()=>{
 assert.deepEqual(S.studyKinds(10).map(([k])=>k),['transient_heat','electric','joule']);
 assert.deepEqual(S.studyKinds(11).map(([k])=>k),['transient_heat','electric','joule','structural','thermo_structural']);
 assert.deepEqual(S.newStudyFields('thermo_structural'),{reference_kelvin:293.15});
 assert.deepEqual(S.newStudyFields('structural'),{});
 assert.deepEqual(S.HEAT_SOURCES,['transient_heat','joule']);
});

test('a study line names the stress-free temperature and the heat that loads it',()=>{
 assert.deepEqual(S.studyText(studies[0],studies),{en:'Tip load · Structural',ko:'Tip load · 구조'});
 assert.deepEqual(S.studyText(studies[2],studies),{en:'Hot wall · Thermo-structural · stress-free at 293.15 K, loaded by the steady heat',
  ko:'Hot wall · 열-구조 · 무응력 293.15 K, 하중: 정상 열'});
 assert.deepEqual(S.studyText(studies[3],studies),{en:'After warm-up · Thermo-structural · stress-free at 300 K, loaded by Warm-up at its end',
  ko:'After warm-up · 열-구조 · 무응력 300 K, 하중: Warm-up의 끝 시각 온도'});
 assert.match(S.studyText({...studies[3],heat:'study99'},studies).en,/loaded by study99 at its end/,'an unknown heat is named by its ID');
});

test('a kind change keeps the thermo-structural fields and gives them back',()=>{
 const away=S.changeKind(studies[3],'structural');
 assert.deepEqual(away.set,{kind:'structural',initial_kelvin:undefined,time:undefined,reference_kelvin:undefined,heat:undefined});
 assert.deepEqual(away.kept,{reference_kelvin:300,heat:'study12'});
 const back=S.changeKind(studies[0],'thermo_structural',away.kept);
 assert.deepEqual(back.set,{kind:'thermo_structural',initial_kelvin:undefined,time:undefined,reference_kelvin:300,heat:'study12'});
 assert.deepEqual(back.kept,{});
 assert.deepEqual(S.changeKind(studies[0],'thermo_structural').set,{kind:'thermo_structural',initial_kelvin:undefined,time:undefined,reference_kelvin:293.15},
  'without a kept heat the steady heat loads it');
 // the version 10 output is unchanged for a version 10 study
 assert.deepEqual(S.changeKind(studies[1],'electric').set,{kind:'electric',initial_kelvin:undefined,time:undefined});
});

test('the stress-free temperature is checked as the reader checks it',()=>{
 assert.equal(S.studyProblem(studies[2],2),null);
 for(const t of [0.5,2000.5,NaN])
  assert.deepEqual(S.studyProblem({...studies[2],reference_kelvin:t},2),{code:'CAD_RANGE',path:'/studies/2/reference_kelvin',params:{}},String(t));
 assert.equal(S.studyProblem(studies[0],0),null);
});

test('the panel edits go through the document operations as the reader takes them',()=>{
 const doc={format:'openphysics-cad',version:16,name:'B',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[],studies};
 const away=S.changeKind(studies[3],'structural');
 const d=P.editStudy(doc,'study14',away.set);
 assert.deepEqual(d.studies[3],{id:'study14',name:'After warm-up',kind:'structural'});
 const back=P.editStudy(d,'study14',S.changeKind(d.studies[3],'thermo_structural',away.kept).set);
 assert.deepEqual(back.studies[3],studies[3]);
 assert.deepEqual(P.editStudy(doc,'study14',{heat:null}).studies[3],{id:'study14',name:'After warm-up',kind:'thermo_structural',reference_kelvin:300});
 assert.throws(()=>P.deleteStudy(doc,'study12'),e=>e.code==='CAD_FEATURE_IN_USE'&&e.path==='/studies/1');
});

test('a structural run saves one record kind and follows its structure phase',()=>{
 // version 13 section 10: runs save cad-structural-v2; a record of the earlier name is read alike
 assert.equal(R.RESULT_KINDS.structural,'cad-structural-v2');
 assert.equal(R.RESULT_KINDS.thermo_structural,'cad-structural-v2');
 assert.equal(R.isStudyRecord({result:'cad-structural-v2'},studies[2]),true);
 assert.equal(R.isStudyRecord({result:'cad-structural-v1'},studies[2]),true);
 assert.equal(R.isStudyRecord({result:'cad-joule-v1'},studies[2]),false);
 assert.deepEqual(R.progressText({phase:'structure',elapsed_s:4}),{en:'Solving the structure · 4 s so far',ko:'구조 푸는 중 · 4초 지남'});
});
